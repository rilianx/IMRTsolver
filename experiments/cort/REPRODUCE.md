# Reproducing the CORT instance

The instance (data/CORT, 224 MB) is not in git; it is rebuilt deterministically from public data:

1. Source: matRad's `PROSTATE.mat` (CORT prostate case, Craft et al. 2014),
   sha256 `00713103179b0e4f00f4a96ba39035a0fb5011ee7f3243dd166ec5351aff606f`.
2. Environment: Python venv with pyRadPlan 0.10.2, numpy 2.5.3, scipy 1.18.1, SimpleITK 2.5.8, pymatreader 1.3.2.
3. `<venv>/bin/python experiments/cort/build_cort.py PROSTATE.mat data/CORT`
4. Check: `cd data/CORT && sha256sum -c ../../experiments/cort/CORT.sha256`
   (the `.bin` caches are written by the solver on first load and are not checked).
5. Runs: `experiments/run_cort.sh` (GS v1) and `experiments/run_cort2.sh` (GS v2); table:
   `experiments/cort/cort_table.py`.
