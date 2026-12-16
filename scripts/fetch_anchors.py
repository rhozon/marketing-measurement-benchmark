"""Fetch the IBGE SIDRA anchors and write public/{pop_uf,internet_uf,pmc_2759}.csv.

Raw API responses are saved under $MIX_DATA/sidra (never in the repo). Usage:
    python scripts/fetch_anchors.py
"""
from __future__ import annotations

import json
import urllib.request
from pathlib import Path

import pandas as pd

from mixsim import MIX_DATA
from mixsim.anchors import PUBLIC, build_pmc

BASE = "https://servicodados.ibge.gov.br/api/v3/agregados"
URLS = {
    "pop_6579": f"{BASE}/6579/periodos/2025/variaveis/9324?localidades=N3[all]",
    "int_7307": f"{BASE}/7307/periodos/2025/variaveis/162?localidades=N3[all]"
    "&classificacao=1[6795]|688[33298,48534]",
    "pmc2759_uf_8882": f"{BASE}/8882/periodos/202201-202512/variaveis/7169?localidades=N3[all]"
    "&classificacao=11046[56734]|85[2759]",
    "pmc2759_br_8882": f"{BASE}/8882/periodos/202201-202512/variaveis/7169?localidades=N1[all]"
    "&classificacao=11046[56734]|85[2759]",
    "pmctotal_uf_8880": f"{BASE}/8880/periodos/202201-202512/variaveis/7169?localidades=N3[all]"
    "&classificacao=11046[56734]",
    "pmctotal_br_8880": f"{BASE}/8880/periodos/202201-202512/variaveis/7169?localidades=N1[all]"
    "&classificacao=11046[56734]",
}
CODE = {11: "RO", 12: "AC", 13: "AM", 14: "RR", 15: "PA", 16: "AP", 17: "TO", 21: "MA", 22: "PI",
        23: "CE", 24: "RN", 25: "PB", 26: "PE", 27: "AL", 28: "SE", 29: "BA", 31: "MG", 32: "ES",
        33: "RJ", 35: "SP", 41: "PR", 42: "SC", 43: "RS", 50: "MS", 51: "MT", 52: "GO", 53: "DF"}
REGION = {**dict.fromkeys("AC AM AP PA RO RR TO".split(), "N"),
          **dict.fromkeys("AL BA CE MA PB PE PI RN SE".split(), "NE"),
          **dict.fromkeys("DF GO MS MT".split(), "CO"),
          **dict.fromkeys("ES MG RJ SP".split(), "SE"),
          **dict.fromkeys("PR RS SC".split(), "S")}


def fetch(name: str, raw_dir: Path) -> list:
    with urllib.request.urlopen(URLS[name], timeout=120) as r:
        data = r.read()
    (raw_dir / f"{name}.json").write_bytes(data)
    return json.loads(data)


def series(doc: list, var: str | None = None, cls: tuple[str, str] | None = None) -> dict:
    """{localidade id: {period: float|nan}} for one variable / classification category."""
    out = {}
    for v in doc:
        if var and v["id"] != var:
            continue
        for res in v["resultados"]:
            if cls and not any(cls[1] in c["categoria"] for c in res["classificacoes"] if c["id"] == cls[0]):
                continue
            for s in res["series"]:
                out[int(s["localidade"]["id"])] = {
                    p: (float(x) if x not in ("-", "...", "X", "..") else float("nan")) for p, x in s["serie"].items()
                }
    return out


def main() -> None:
    raw_dir = MIX_DATA / "sidra"
    raw_dir.mkdir(parents=True, exist_ok=True)
    docs = {k: fetch(k, raw_dir) for k in URLS}

    pop = series(docs["pop_6579"])
    pop_df = pd.DataFrame(
        [{"uf": CODE[c], "ibge_code": c, "region": REGION[CODE[c]], "year": 2025, "pop": int(v["2025"])}
         for c, v in pop.items()]
    ).sort_values("uf")
    pop_df.to_csv(PUBLIC / "pop_uf.csv", index=False)

    total = series(docs["int_7307"], "162", ("688", "33298"))
    with_net = series(docs["int_7307"], "162", ("688", "48534"))
    net_df = pd.DataFrame(
        [{"uf": CODE[c], "year": 2025, "households_k": total[c]["2025"], "with_internet_k": with_net[c]["2025"],
          "internet_share": round(with_net[c]["2025"] / total[c]["2025"], 4)} for c in total]
    ).sort_values("uf")
    net_df.to_csv(PUBLIC / "internet_uf.csv", index=False)

    s2759 = series(docs["pmc2759_uf_8882"])
    stot = series(docs["pmctotal_uf_8880"])
    br2759 = series(docs["pmc2759_br_8882"])[1]
    brtot = series(docs["pmctotal_br_8880"])[1]
    rows = []
    for p in br2759:
        m = pd.Timestamp(f"{p[:4]}-{p[4:]}-01")
        rows.append({"uf": "BR", "month": m, "idx_2759": br2759[p], "idx_total": brtot[p]})
        for c in CODE:
            rows.append({"uf": CODE[c], "month": m, "idx_2759": s2759.get(c, {}).get(p, float("nan")),
                         "idx_total": stot[c][p]})
    pmc = build_pmc(pd.DataFrame(rows))
    pmc["idx"] = pmc.idx.round(5)
    pmc.to_csv(PUBLIC / "pmc_2759.csv", index=False)
    fb = sorted(pmc[pmc.source == "fallback_total"].uf.unique())
    print("fallback UFs:", len(fb), fb)


if __name__ == "__main__":
    main()
