# Changelog

All notable changes. Format: [Keep a Changelog](https://keepachangelog.com); versions: [SemVer](https://semver.org).
Detailed rationale for every item: [DEVELOPMENT_LOG.md](DEVELOPMENT_LOG.md).

## [2.0.0] — 2026-12-14

A ground-up rewrite of the 2024 course project as a reproducible pipeline and an interactive atlas.
Four full pipeline runs; this release is run 4. Live dashboard: <https://lusc-atlas.streamlit.app/>.

### Added
- Importable package `lusc_atlas`, Snakemake workflow and `scripts/run_all.py` sharing one step registry.
- pixi environments (`default`, `c2l`, `workflow`, `dashboard`) with lockfile; per-step provenance records.
- LuCA atlas alongside HLCA; cross-atlas deduplication, gene-space and label harmonisation. Cohort after QC:
  200,848 cells from 121 people in 15 studies (81 healthy donors, 40 LUSC patients, 15 with paired tumour and
  adjacent normal tissue).
- Integration benchmark of 7 methods (PCA, Harmony, scVI, scANVI, sysVI, scArches, Geneformer) with
  scib-metrics on held-out labels and an over-correction guard.
- Malignant-cell calling (infercnvpy) per patient × tissue with a same-sample held-out null and a pre-registered
  false-positive check.
- Paired pseudobulk DE (PyDESeq2) within patients: thresholded test, per-study model, leave-one-study-out, and a
  contamination (ambient RNA) flag; decoupler 2 pathway and TF activity (PROGENy, CollecTRI, Hallmark).
- Paired composition tests (NB GLM, propeller, CLR) and paired Milo; Palantir + CellRank 2 trajectories with an
  scVI sensitivity check; cell2location deconvolution; CellCharter niches; LIANA+ per-sample, differential,
  Tensor-cell2cell and spatial communication.
- Checks of the paired test: a label-swap (sign-flip) null and a cross-study null between sets of healthy studies.
- Results dashboard (Streamlit): one page per stage, split into **Evidence** (same-patient comparisons) and
  **Context** (descriptive); a Start here page, glossary, explorer and provenance page. All wording in
  `docs/dashboard_content.yaml`; all numbers from a DuckDB snapshot built by the `export` step.
- Free hosting: app on Streamlit Community Cloud, snapshot as a public Hugging Face Dataset pinned by sha256
  (`scripts/publish_dataset.sh`, `scripts/cloud_dry_run.sh`).
- Unit tests, dashboard page tests, CI, pre-commit (nbstripout, ruff, large-file guard), CITATION.cff.

### Changed
- "SCLC" → **LUSC** throughout (SCLC denotes small-cell lung cancer).
- Visium input is downloaded from 10x's public release (Space Ranger 2.0.0) and checksum-verified, and must pass a
  squamous identity gate (KRT5, TP63, SOX2). Runs 1–2 used a 2.0.1 lung cancer section that turned out to be
  neuroendocrine; run 3 switched to the squamous section v1 used (§3.12).
- QC is per sample (MAD) and applied identically to every sample; doublets called with Scrublet (scVI-SOLO was
  tested and switched off: miscalibrated on atlas data, DEVELOPMENT_LOG §3.12).
- Inferences are drawn only within patients (tumour vs adjacent normal); every comparison with healthy donors is
  descriptive, because no study contains both healthy donors and LUSC patients (§3.12–§3.13).
- Healthy reference restricted to lung tissue from people without cancer (run 4, §3.13).
- Composition: scCODA on all samples replaced by paired tests within the immune compartment (§3.12).

### Fixed
- v1 notebooks did not chain (doublet removal never reached downstream analysis).
- Control cells were filtered with the tumour QC threshold.
- Cell-level tests and phenotype-permutation GSEA treated cells as independent replicates.
- Run 1 issues found in review: Milo contrast, tumour cells hidden in `Unknown` (now their own CNV-low group),
  scCODA reference, rare-cell references in cell2location (§3.11).

### Known limitations
- Malignant-cell calls failed the pre-registered false-positive check (7.9 % of adjacent normal epithelium called,
  limit 5 %); malignant-cell results are provisional.
- The paired design covers immune cells only and rests on 4 studies; the spatial data are one patient.

### Removed
- Committed data, Space Ranger CSVs, `.DS_Store`, notebook outputs (all preserved in tag `v1.0.0`).

## [1.0.0] — 2024-05-29
Original BENG207 course project notebooks (tagged retrospectively on 2026-11-09).
