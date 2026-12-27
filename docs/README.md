# Documentation

| Path | What it is |
|---|---|
| `benchmarks/scmultiomegrn.md` | scMultiomeGRN benchmark (fetal lung, hematopoiesis): rebuild from raw data, official-code reproduction, MeVD-GRN head-to-head, statistical baselines, ablations, degree-matched and held-out-TF evaluations. Sections 11 onward are current |
| `benchmarks/bear_grn.md` | BEAR-GRN benchmark (ChIP / knockout ground truths): protocol, verified scoring port, pre-registration, results |
| `benchmarks/pbmc10k_linger.md` | PBMC10k Multiome with LINGER-style Cistrome ChIP labels: protocol, pre-registration, results |
| `report/` | M26 honors project report (CNS Honors Project 3, Monsoon 2026): `m26_honors_project_report.pdf`, LaTeX source, figures from `make_figures.py` |
| `meetings/` | Current advisor deck (`presentation_15th_nov_4th_dec.md`, built by `build_deck_12_04.py`) with its explainer and metric-source screenshots; the 14 Nov deck and its builder stay because the current builder imports it; `brief_metrics_and_baselines.md` defines every deck term |
| `plans/` | Open plans: advisor feedback of 19 Nov, ATAC utilisation, cell-type-specific ATAC, the DOMINO architecture draft |
| `results/` | Compiled tables the benchmark docs, decks and report quote: `scmgrn/` (scMultiomeGRN; current numbers in `final/`), `bear/` (BEAR-GRN matched tests, bootstraps, LINGER re-run), `pbmc/` (PBMC10k) |
| `sc_mo_grn_db_pipeline.md` | The original MeVD-GRN pipeline on SC-MO-GRN-DB (K562, ESC, macrophage, MCF7): data, environment, how to run |
| `reference/` | Ada cluster notes, dataset notes, literature surveys and reviews, citations for each design choice |
| `figures/` | Current architecture and comparison diagrams with the scripts that draw them |

Superseded material (weekly updates, meeting decks, old plans and results, the self-supervision plan, earlier
experiment logs) is under `../archive/`, unchanged. Numbers there may predate the September 2026 leak fixes.
