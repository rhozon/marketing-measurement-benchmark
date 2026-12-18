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

Scenario e's reach threshold raises the per-person term to a power p,
a (1 - exp(-b N))^p, whose average still has a closed form (binomial
expansion, `response_share_power`): one exposure does little until a person
has seen several.

People are also in market or not (`market_*`). A share q of the people is in
market in a week, staying with chance `persistence`; in-market people make
the base purchases, browse the site more, search the brand and use the
affiliate portals. Retargeting serves last week's browsers, generic search ads
reach in-market people more, and affiliate portal clicks come mostly from
in-market members: these three channels mostly reach people who would buy
anyway. Their memory lasts one week (no lags), so their average response over
the two states has a closed form too (`two_state_share`).
"""
from __future__ import annotations

from math import comb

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


def response_share_power(m: np.ndarray, pad: np.ndarray, weights: np.ndarray, b: float, k: float,
                         power: int) -> np.ndarray:
    """Average of (1 - exp(-b N))^power over Poisson-gamma people (U, T):
    sum_j C(p, j) (-1)^j (1 + S_j / k)^(-k), with S_j the effective exposure at
    rate j b (E exp(-j b N) = (1 + S_j / k)^(-k))."""
    out = np.zeros_like(m, dtype=float)
    for j in range(power + 1):
        term = 1.0 if j == 0 else (1.0 + effective_exposure(m, pad, weights, j * b) / k) ** (-k)
        out = out + comb(power, j) * (-1) ** j * term
    return out


def two_state_share(m_in: np.ndarray, m_out: np.ndarray, q: np.ndarray, b: float,
                    k: float) -> tuple[np.ndarray, np.ndarray]:
    """Average of 1 - exp(-b n) over people when in-market people (share q) get
    exposures at mean m_in and the others at m_out, Poisson-gamma, no lags.
    Returns (all people, in-market part): the share and q x the in-market share."""
    c = 1.0 - np.exp(-b)
    r_in = 1.0 - (1.0 + m_in * c / k) ** (-k)
    r_out = 1.0 - (1.0 + m_out * c / k) ** (-k)
    return q * r_in + (1.0 - q) * r_out, q * r_in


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

    `drive` is a weighted sum of response shares (tv, video), each in [0, 1], so
    memory stays between 0 and the sum of the weights; `init` (U,) is the memory
    left by media before the grid.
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
    directly (people reached by tv or video who look the brand up).
    """
    return p["per_base_order"] * base_orders * promo_mult * (1 + p["memory_lift"] * memory) + driven


def market_share(in_market_orders: np.ndarray, pop: np.ndarray, per_order: float) -> np.ndarray:
    """Share q (U, T) of the people in market: `per_order` in-market people per
    expected base order; an in-market person buys 1 / per_order orders a week."""
    q = per_order * in_market_orders / pop[:, None]
    if q.max() >= 1.0:
        raise ValueError(f"in-market share reaches {q.max():.3f}; lower market.in_market_per_base_order")
    return q


def market_transitions(q: np.ndarray, persistence: float) -> tuple[np.ndarray, np.ndarray]:
    """Weekly transitions (U, T) that keep the in-market share at q: stay with
    phi_t = min(persistence, q_t / q_(t-1)), enter with
    psi_t = (q_t - q_(t-1) phi_t) / (1 - q_(t-1)). Week 0 starts from q_0."""
    phi = np.full_like(q, persistence)
    psi = np.zeros_like(q)
    prev = q[:, :-1]
    phi[:, 1:] = np.minimum(persistence, q[:, 1:] / prev)
    psi[:, 1:] = (q[:, 1:] - prev * phi[:, 1:]) / (1.0 - prev)
    psi[:, 0] = q[:, 0]
    return phi, psi


def browse_rates(q: np.ndarray, per_base_order: float, in_market_rate: float, per_order: float,
                 noise: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Direct and organic visits per person-week (U, T) for in-market people and
    for the others, so that all people together make `per_base_order` visits
    per base order (x the UF-week noise), as the panel's visits do."""
    rest = per_base_order / per_order - in_market_rate
    if rest <= 0:
        raise ValueError("market.browse_visits_in_market leaves no visits for people out of market")
    return in_market_rate * noise, q * rest / (1.0 - q) * noise


def retarget_pool(q: np.ndarray, phi: np.ndarray, psi: np.ndarray, v_in: np.ndarray,
                  v_out: np.ndarray, pop: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """People eligible for retargeting (U, T), those with a browsing visit last
    week, and the in-market share among them this week. Week 0 uses its own
    visits for last week's."""
    seen_in, seen_out = 1.0 - np.exp(-v_in), 1.0 - np.exp(-v_out)
    q0, s_in, s_out = q.copy(), seen_in.copy(), seen_out.copy()
    q0[:, 1:], s_in[:, 1:], s_out[:, 1:] = q[:, :-1], seen_in[:, :-1], seen_out[:, :-1]
    share = q0 * s_in + (1.0 - q0) * s_out
    in_now = q0 * s_in * phi + (1.0 - q0) * s_out * psi
    in_now[:, 0] = share[:, 0] * q[:, 0]
    return share * pop[:, None], in_now / share


def market_state(p: dict, visits_per_base_order: float, in_market_orders: np.ndarray, pop: np.ndarray,
                 visits_noise: np.ndarray) -> dict:
    """In-market share, weekly transitions, browsing rates and the retargeting
    pool, all (U, T); `p` is the `market` block of the config."""
    rho = p["in_market_per_base_order"]
    q = market_share(in_market_orders, pop, rho)
    phi, psi = market_transitions(q, p["persistence"])
    v_in, v_out = browse_rates(q, visits_per_base_order, p["browse_visits_in_market"], rho, visits_noise)
    pool, pool_in = retarget_pool(q, phi, psi, v_in, v_out, pop)
    return {"rho": rho, "q": q, "phi": phi, "psi": psi, "v_in": v_in, "v_out": v_out,
            "pool": pool, "pool_in": pool_in}
