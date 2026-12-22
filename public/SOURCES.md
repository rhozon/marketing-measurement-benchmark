# Sources of the real anchors

All values fetched on 2026-12-16 with `scripts/fetch_anchors.py` (raw JSON saved under
`$MIX_DATA/sidra`, not in the repo). IBGE SIDRA API v3 (`servicodados.ibge.gov.br`).
The company, channels, spend and customers of the benchmark are simulated; only the
series below are real.

## IBGE SIDRA

| File | Table | Query |
|---|---|---|
| `pop_uf.csv` | 6579, estimated resident population, 2025 | `https://servicodados.ibge.gov.br/api/v3/agregados/6579/periodos/2025/variaveis/9324?localidades=N3[all]` |
| `internet_uf.csv` | 7307, households by internet use (PNAD Contínua TIC), 2025, thousand households; share = with internet / total | `https://servicodados.ibge.gov.br/api/v3/agregados/7307/periodos/2025/variaveis/162?localidades=N3[all]&classificacao=1[6795]\|688[33298,48534]` |
| `pmc_2759.csv` (activity 2759, UFs) | 8882, PMC volume index, no seasonal adjustment, 2022=100, activity 2759 (furniture and appliances) | `https://servicodados.ibge.gov.br/api/v3/agregados/8882/periodos/202201-202512/variaveis/7169?localidades=N3[all]&classificacao=11046[56734]\|85[2759]` |
| `pmc_2759.csv` (activity 2759, Brazil) | 8882, same, national | `https://servicodados.ibge.gov.br/api/v3/agregados/8882/periodos/202201-202512/variaveis/7169?localidades=N1[all]&classificacao=11046[56734]\|85[2759]` |
| `pmc_2759.csv` (fallback, UFs) | 8880, total retail volume index, no seasonal adjustment, 2022=100 | `https://servicodados.ibge.gov.br/api/v3/agregados/8880/periodos/202201-202512/variaveis/7169?localidades=N3[all]&classificacao=11046[56734]` |
| `pmc_2759.csv` (fallback, Brazil) | 8880, same, national | `https://servicodados.ibge.gov.br/api/v3/agregados/8880/periodos/202201-202512/variaveis/7169?localidades=N1[all]&classificacao=11046[56734]` |

Table 6579 has no 2022 or 2023 estimate (Census years), so 2025 is used as fixed weights.
Table 8880 is not in the original list of three; it is needed only for the fallback below.

## PMC fallback (UFs without a 2759 series)

The PMC publishes activity 2759 for only 12 UFs: BA, CE, DF, ES, GO, MG, PE, PR, RJ, RS, SC, SP.
The other 15 UFs have no 2759 value in any of the 48 months and use the fallback
`idx = total_uf / total_BR * idx_2759_BR`, flagged `fallback_total` in `pmc_2759.csv`:

AC, AL, AM, AP, MA, MS, MT, PA, PB, PI, RN, RO, RR, SE, TO (all 48 months each, 720 rows).

No UF-month is NaN. Weekly values come from monotone cubic interpolation at mid-month.

## Real RS flood shock

RS activity 2759 index: April 2024 = 91.454, June 2024 = 125.116, ratio 1.368. This is
above the 1.30 threshold of `test_rs_flood_shock_present`, so the data are untouched and
the threshold stays at 1.30 (had the ratio been lower, the threshold would have moved down to it, never the data).

## UF adjacency

`uf_adjacency.csv`: IBGE state borders typed by hand, symmetric (checked in
`tests/test_anchors.py`). DF borders GO and MG; RS borders only SC; AP only PA.

## Calendar

`configs/calendar.yaml`: public holiday dates 2022 to 2025 (federal holidays, Lei 14.759/2023
for 20 November from 2024, Easter-based dates). Black Friday is the Friday after the fourth
Thursday of November; Mother's Day the second Sunday of May.

## Criteo Attribution Modeling for Bidding dataset

- Page: https://ailab.criteo.com/criteo-attribution-modeling-bidding-dataset/ (Criteo AI Lab).
- Link on that page: `http://go.criteo.net/criteo-research-attribution-dataset.zip`. It redirects to
  `criteostorage.blob.core.windows.net`, whose host name no longer resolves (checked 2026-12-16), so
  the zip could not be downloaded from there.
- Used instead: the copy published by the `criteo` organisation on Hugging Face,
  `https://huggingface.co/datasets/criteo/criteo-attribution-dataset`, revision
  `904188a63cbad78bee43cd26ff5ee4ac77903986`. It has the same three files named on the Criteo page.
- Licence: CC BY-NC-SA 4.0 (non-commercial, share-alike). The data are never copied into the repo;
  only derived summaries may be published, with attribution and the same licence terms.
- Citation: Diemert, Meynet, Galland, Lefortier (2017), "Attribution Modeling Increases Efficiency of
  Bidding in Display Advertising", AdKDD and TargetAd, KDD 2017 (arXiv 1707.06409).
- Stored in `$MIX_DATA/criteo/` (default `~/data/marketing-measurement/criteo/`).

| File | Bytes | sha256 |
|---|---|---|
| `README.md` | 4,555 | `da91c2e54d0b5d89548298c54888eecd0a5d04db8f23454282cca58347067549` |
| `Experiments.ipynb` (not executed) | 24,090 | `fb79348ecc8524d9b71ddbfe0511f987ad061bf162134dc19a6ca69a8df202d2` |
| `criteo_attribution_dataset.tsv.gz` | 653,015,824 | `94ac7a465564349bc7ba008602211d5990a3c53cc133abc0aadef61ea2391a98` |
| `criteo_attribution_dataset.tsv` (unpacked) | 2,589,891,984 | `0cd0c6ee363f9d6a47d9b6c6735159d22ffa4301f3b136b0c34bb00a68315be3` |

README key figures: 16.5M impressions, 45K conversions, 700 campaigns, 30 days.
Fields: timestamp, uid, campaign, conversion, conversion_timestamp, conversion_id, attribution,
click, click_pos, click_nb, cost, cpo, time_since_last_click, cat1 to cat9.

## Models and tools (installed, not committed)

- `intfloat/multilingual-e5-small` (Hugging Face, MIT).
- No generative model: the case uses no generative AI (decision of 2026-12-16). Embeddings only.
