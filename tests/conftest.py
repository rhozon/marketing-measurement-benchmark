import numpy as np
import pandas as pd


def fake_sidra_with_gap(uf="AP", months=("2023-02-01", "2023-03-01")):
    """Small stand-in for the SIDRA extract that build_pmc reads.

    Columns: uf, month, idx_2759 (activity 2759 volume index, NaN where the UF has
    no series) and idx_total (total retail volume index). uf == "BR" is the country.
    The UF `uf` has no 2759 value in `months`; every other UF has a full series.
    """
    all_months = pd.date_range("2022-01-01", "2025-12-01", freq="MS")
    t = np.arange(len(all_months))
    season = 1 + 0.1 * np.sin(2 * np.pi * t / 12)
    rows = []
    for name, level in [("BR", 1.0), ("SP", 1.1), ("RS", 0.9), (uf, 0.8)]:
        for m, s in zip(all_months, season):
            rows.append(
                {
                    "uf": name,
                    "month": m,
                    "idx_2759": 100 * level * s,
                    "idx_total": 100 * level * (1 + 0.002 * (m.month - 1)),
                }
            )
    raw = pd.DataFrame(rows)
    gap = (raw.uf == uf) & raw.month.isin(pd.to_datetime(list(months)))
    raw.loc[gap, "idx_2759"] = np.nan
    return raw
