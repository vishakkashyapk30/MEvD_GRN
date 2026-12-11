# Stale scMultiomeGRN baseline tables (October 2026)

These `vs_mevd_*` tables compare the statistical baselines against MeVD-GRN on the scMultiomeGRN benchmark. Their
MeVD-GRN degree-matched columns (0.8783 AUPR / 0.8566 AUROC) come from the evaluation bug fixed on 13 Nov 2026
(commit e4b36e5): script 17 scored MeVD-GRN on u<v-only fold rows while the matched tests counted degree from column 0.
The corrected values are 0.779 / 0.708. Use `docs/results/scmgrn/final/official_vs_scmultiomegrn.md` instead.

The `vs_smg_*` tables (baselines against scMultiomeGRN) are unaffected and stay in `docs/results/scmgrn/baselines/`,
where `docs/meetings/build_deck_12_04.py` reads them.
