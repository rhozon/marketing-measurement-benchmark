"""True response: exposures, memory kernels, per-person effect, brand queries and memory.

A person in a channel's audience has a lasting exposure rate lambda ~ Gamma(k, k)
(mean 1) and sees n_t ~ Poisson(lambda m_t) ads in week t, where m_t is the mean
exposure per audience member (Poisson-gamma exposures). Past exposures count
through a memory kernel w_l: gamma-shaped with shape 2 for tv (the effect peaks
after a delay and fades over weeks) and for social (short scale, most of the
effect in the first two weeks), a short exponential for search.
The person's extra purchase probability in week t is

    a (1 - exp(-b N_t)),   N_t = sum_l w_l n_{t-l},

so the third exposure adds less than the first. Averaging over people gives the
aggregate in closed form,

    a (1 - (1 + S_t / k)^(-k)),   S_t = sum_l m_{t-l} (1 - exp(-b w_l)),

which is neither geometric adstock nor Hill or logistic saturation.
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def kernel_weights(kernel: dict) -> np.ndarray:
    """Memory weights w_0..w_L, summing to 1."""
    lags = np.arange(kernel["max_lag"] + 1, dtype=float)
    if kernel["type"] == "gamma":
        x = lags + 0.5  # mid-week
        w = x ** (kernel["shape"] - 1) * np.exp(-x / kernel["scale_weeks"])
    elif kernel["type"] == "exponential":
        w = np.exp(-lags / kernel["tau_weeks"])
    else:
        raise ValueError(f"unknown kernel type {kernel['type']!r}")
    return w / w.sum()


def effective_exposure(m: np.ndarray, pad: np.ndarray, weights: np.ndarray, b: float) -> np.ndarray:
    """S_t = sum_l m_{t-l} (1 - exp(-b w_l)) for each UF (U, T).

    Weeks before the grid take the value `pad` (U,), the pressure before 2022.
    """
    c = 1.0 - np.exp(-b * weights)
    lag_max = len(weights) - 1
    full = np.concatenate([np.repeat(pad[:, None], lag_max, axis=1), m], axis=1)
    n_t = m.shape[1]
    return sum(c[l] * full[:, lag_max - l:lag_max - l + n_t] for l in range(lag_max + 1))


def response_share(s: np.ndarray, k: float) -> np.ndarray:
    """Average of 1 - exp(-b N) over Poisson-gamma people: 1 - (1 + S/k)^(-k)."""
    return 1.0 - (1.0 + s / k) ** (-k)


def reach(m: np.ndarray, k: float) -> np.ndarray:
    """Share of the audience with at least one exposure in the week."""
    return 1.0 - (1.0 + m / k) ** (-k)


def neighbor_matrix(ufs: pd.DataFrame) -> np.ndarray:
    """Row-normalised adjacency (U, U): row u averages the UFs bordering u."""
    pos = {uf: i for i, uf in enumerate(ufs.uf)}
    a = np.zeros((len(pos), len(pos)))
    for uf, nbs in zip(ufs.uf, ufs.neighbors):
        cols = [pos[n] for n in nbs if n in pos]
        if cols:
            a[pos[uf], cols] = 1.0 / len(cols)
    return a


def spill(grp: np.ndarray, neighbors: np.ndarray, share: float) -> np.ndarray:
    """Effective TV pressure: own GRP plus `share` x mean GRP of adjacent UFs."""
    return grp + share * (neighbors @ grp)


def brand_memory(drive: np.ndarray, init: np.ndarray, half_life_weeks: float) -> np.ndarray:
    """Brand memory (U, T): M_t = rho M_(t-1) + (1 - rho) drive_t, decaying over months.

    `drive` is the TV response share (0 to 1), so memory stays in [0, 1];
    `init` (U,) is the memory left by media before the grid.
    """
    rho = 0.5 ** (1.0 / half_life_weeks)
    out = np.empty_like(drive)
    prev = init
    for t in range(drive.shape[1]):
        prev = rho * prev + (1 - rho) * drive[:, t]
        out[:, t] = prev
    return out


def brand_queries_expected(base_orders: np.ndarray, promo_mult: np.ndarray, memory: np.ndarray,
                           driven: np.ndarray, p: dict) -> np.ndarray:
    """Expected searches for the brand name (U, T).

    In-market searches scale with base orders, the own promotion and brand memory
    (so they rise with seasonality); `driven` adds the searches media sparks
    directly (people reached by tv who look the brand up).
    """
    return p["per_base_order"] * base_orders * promo_mult * (1 + p["memory_lift"] * memory) + driven
