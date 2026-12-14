# lusc-atlas — which cells change when lung tissue becomes squamous cell carcinoma, and where they sit in the tumour

A reproducible single-cell + spatial study of **lung squamous cell carcinoma (LUSC)**. It merges two large public
single-cell atlases of the lung, one healthy (**HLCA**) and one of lung tumours (**LuCA**), with a **10x Visium**
tissue section of LUSC. From these it works out which cells are malignant, how the immune and structural cells
around the tumour change, and how all of them are arranged in real tissue.

<p align="center">
  <a href="https://lusc-atlas.streamlit.app/"><b>▶ Explore the results: lusc-atlas.streamlit.app</b></a>
  &nbsp;·&nbsp; free, no login &nbsp;·&nbsp; decision log: <a href="DEVELOPMENT_LOG.md">DEVELOPMENT_LOG.md</a>
</p>

<p align="center">
  <a href="https://lusc-atlas.streamlit.app/"><img src="docs/images/dashboard_start.png" width="900"
     alt="The Start here page of the results dashboard"></a>
</p>

> **v2.0.0** is a ground-up rewrite of the 2024 course project (tag [`v1.0.0`](../../tree/v1.0.0)).
> Every change, and the reason for it, is recorded in **[DEVELOPMENT_LOG.md](DEVELOPMENT_LOG.md)**.

## Why this project

LUSC is one of the two main types of non-small-cell lung cancer and is closely linked to smoking. Unlike lung
adenocarcinoma, it rarely carries the driver mutations that targeted drugs exist for, so treatment relies mostly on
chemotherapy and immunotherapy. Those treatments act on the tumour **and on the immune and structural cells around
it**, so it matters what all of those cells are doing.

The project asks one question: **what changes in each type of cell when lung tissue becomes LUSC, and where are
those cells in the tissue?** It answers it by re-analysing public data. Nothing new was sequenced.

- **Single-cell RNA-seq** measures every cell separately, so a change in a few immune cells is not averaged away
  as it would be in bulk sequencing.
- **Spatial transcriptomics** (Visium) measures gene expression on a tissue slide, so it shows which cells sit
  next to the tumour and which stay away. Single-cell data loses that.

## What you can see

The dashboard has one page per stage of the pipeline. Each page says what the stage does, why it is needed and how
it is done; shows the results, computed from the data each time the page loads; and lists its caveats. A *Start
here* page and a glossary explain how to read it without a single-cell background.

<table>
  <tr>
    <td width="50%" valign="top"><img src="docs/images/atlas_umap.png" alt="UMAP of the merged atlas coloured by compartment"><br>
      <b>One atlas from two.</b> Healthy lung and LUSC cells on a shared map, coloured by compartment; malignant
      cells are called from inferred copy-number changes.</td>
    <td width="50%" valign="top"><img src="docs/images/spatial_niches.jpg" alt="Visium section coloured by CellCharter niche"><br>
      <b>Where cells sit.</b> The Visium section split into 8 tissue niches, each a recurring mix of cell types
      (estimated per spot with cell2location).</td>
  </tr>
  <tr>
    <td valign="top"><img src="docs/images/de_volcano.png" alt="Volcano plot, monocyte-derived macrophages, tumour vs adjacent normal"><br>
      <b>What changes in each cell type.</b> Monocyte-derived macrophages, tumour vs adjacent normal tissue of
      the same patients. Filled dots are the robust changes (e.g. <i>MMP12</i>, <i>SPP1</i> up in tumour).</td>
    <td valign="top"><img src="docs/images/composition_forest.png" alt="Forest plot of immune composition change"><br>
      <b>Which cells become more or less common.</b> Change in each type's share of immune cells, tumour vs
      adjacent: more regulatory T, B and plasma cells, fewer alveolar macrophages.</td>
  </tr>
</table>

## How it works

```mermaid
flowchart LR
  subgraph IN["Public data (pinned, checksum-verified)"]
    H["HLCA<br/>healthy lung"]
    L["LuCA<br/>LUSC patients"]
    V["Visium section<br/>1 LUSC patient"]
  end
  subgraph P["Pipeline · one step registry (steps.py)"]
    M["merge + QC<br/>+ integration"] --> C["malignant cells<br/>(copy number)"]
    M --> D["DE, pathways,<br/>composition"]
    C --> T["trajectory,<br/>cell–cell communication"]
    S["spatial QC<br/>+ deconvolution<br/>+ niches"]
  end
  H & L --> M
  V --> S
  M --> S
  P --> R["results/<br/>tables, figures,<br/>provenance"]
  R --> X["export →<br/>DuckDB snapshot"]
  X --> HF["Hugging Face<br/>Dataset"]
  HF --> APP["Streamlit<br/>dashboard"]
```

In words:

1. **Merge the two atlases.** HLCA and LuCA overlap (some studies are in both), name cell types differently and
   use different gene sets. The pipeline removes duplicate patients, puts both on one gene space and one set of
   labels, and applies the same quality control to every sample.
2. **Put every cell on one map.** Seven integration methods are benchmarked on held-out labels and the best one
   (scANVI) is chosen, with a check that it has not erased real biology.
3. **Find the cancer cells.** Malignant cells carry large copy-number changes (in LUSC, typically a 3q gain and a
   3p loss); these are inferred from expression, patient by patient.
4. **Compare tumour with normal tissue, cell type by cell type** — gene expression, pathways and transcription
   factors, and how common each cell type is.
5. **Describe the rest:** how far malignant cells have moved from healthy basal cells (trajectory), which cells
   signal to which (cell–cell communication), and where each cell type sits in the Visium section.
6. **Publish.** An `export` step turns the outputs into a single DuckDB file, which the dashboard reads.

<p align="center"><img src="docs/images/integration_benchmark.png" width="520"
   alt="Integration benchmark: scIB total score per method"><br>
<sub>Integration benchmark (step 2): scANVI scores best on held-out labels.</sub></p>

## Why it is built this way

**The comparison that counts is within the same patient.** Every healthy donor comes from one atlas (HLCA) and
almost every tumour from the other (LuCA), and no study contains both. A healthy-vs-tumour difference is therefore
also a difference of atlas, study, chemistry and tissue handling. Some LUSC patients, though, gave both tumour
and **adjacent normal** tissue; compared within each such patient, those differences cancel. So the pipeline pools
both atlases for *representation* (the map, the labels, the references) but draws *inferences* only within
patients, replicated across studies ([DEVELOPMENT_LOG §3.12 A](DEVELOPMENT_LOG.md)). The dashboard is split the
same way:

| | What it contains | How to read it |
|---|---|---|
| **Evidence** | Tumour vs adjacent normal tissue of the same patients: *DE & pathways*, *Composition* (15 patients, 4 studies) | the claims of the project come from here |
| **Context** | Malignant cells, trajectory, spatial, cell–cell communication, and every comparison with healthy donors | descriptive, for orientation and hypotheses |

**Patients, not cells, are the unit.** Cells from one person are not independent replicates; treating them as such
makes almost any difference look significant. Cells of one type from one sample are summed into one profile
(*pseudobulk*), and patients are compared. A change counts as robust only if it is large enough (> 1.5-fold), no
study contradicts it, and it survives leaving each study out in turn.

**Checks are decided before the results are seen.** The malignant-cell calls had a pre-registered false-positive
limit (≤ 5 % of adjacent-normal epithelium called malignant). They failed it, and the dashboard says so rather than
loosening the threshold ([DEVELOPMENT_LOG §3.12](DEVELOPMENT_LOG.md)).

**Reproducible by construction.**
- Every parameter, path, version and checksum lives in one file, [`config/config.yaml`](config/config.yaml).
- All inputs are downloaded from pinned public releases and checksum-verified; environments are locked with
  [pixi](https://pixi.sh).
- Steps are declared once in `src/lusc_atlas/steps.py`; both runners (Snakemake and a plain-Python
  `run_all.py`) are generated from that list, so they cannot drift apart.
- Each step writes a provenance record: package versions, a hash of the config it ran with, and its runtime.

**The dashboard holds no numbers of its own.** Its wording lives in
[`docs/dashboard_content.yaml`](docs/dashboard_content.yaml); every number is read from the DuckDB snapshot that
the pipeline exports, so a rerun updates the site without editing it.

**Free to host, free to run.** The app runs on Streamlit Community Cloud and the snapshot is a public Hugging Face
Dataset, pinned by sha256 when the app starts. No paid service or API key is needed
([cost breakdown](docs/design/C_dashboard_hosting.md)).

### Methods at a glance

| Question | Method (v2, run 4) | Replaces (v1) |
|---|---|---|
| Which cells are malignant? | infercnvpy per patient × tissue, same-sample held-out null, two axes (signal + correlation), pre-registered acceptance check | — (not done) |
| What changes in each cell type? | Pseudobulk PyDESeq2 on patient × tissue units, paired tumour vs adjacent-normal; thresholded test, per-study model, leave-one-study-out | cell-level Wilcoxon (pseudoreplication) |
| Which pathways / TFs? | decoupler 2 — PROGENy, CollecTRI, Hallmark | GSEA with cells as samples |
| Composition shifts? | paired NB GLM within the immune compartment + propeller + CLR; Milo (paired) | — |
| Basal → malignant axis? | Palantir + CellRank 2 (CytoTRACE + pseudotime kernels); scVI sensitivity | PAGA graphs |
| Where are cells in tissue? | cell2location deconvolution, CellCharter niches | Scanorama + cosine label per spot |
| Who talks to whom, and what changes? | LIANA+ per sample, differential CCC, Tensor-cell2cell on paired slices, spatial bivariate | LIANA on tumour cells only |

## Quick start

All environments are pinned in `pixi.lock` ([pixi](https://pixi.sh)).

```bash
pixi install --all                    # default (analysis), c2l (cell2location), workflow (Snakemake)
pixi run test                         # fast unit tests

# Option A — Snakemake (incremental, resumable, cluster-ready)
pixi run -e workflow smk-dry          # show the plan
pixi run -e workflow smk              # run everything

# Option B — plain Python (same steps, same outputs)
pixi run python scripts/run_all.py --dry-run
pixi run run-all
pixi run python scripts/run_all.py --only qc integrate --force
```

Both runners are generated from the same step declarations (`src/lusc_atlas/steps.py`), so they cannot
diverge. Each step can also be run directly: `pixi run lusc-atlas <step>` (`pixi run lusc-atlas list`).

**Resources:** CPU-only is fine (developed on 16 cores / 125 GB RAM, no GPU). Raw data ≈ 40 GB.
**Outputs:** `results/tables/*.csv`, `results/figures/*.png`, `results/reports/summary.md`,
`data/processed/*.h5ad`, `data/processed/visium.spatialdata.zarr`, per-step provenance in
`results/reports/provenance/`.

### Results dashboard locally

The live site is [lusc-atlas.streamlit.app](https://lusc-atlas.streamlit.app/). To build and run it yourself:

```bash
pixi run -e dashboard export          # pipeline outputs → results/dashboard/lusc_atlas.duckdb (~1 min)
pixi run -e dashboard app             # http://localhost:8501
pixi run -e dashboard cloud-dry-run   # rehearse the free deploy (clean clone, fresh venv, all pages)
pixi run -e dashboard publish-dataset # publish the snapshot to Hugging Face (prints the Streamlit secrets)
```

Hosting is free-only: the app on **Streamlit Community Cloud** (deployed from this public repo, entrypoint
`app/streamlit_app.py`, deps `app/requirements.txt`) and the DuckDB as a **public Hugging Face Dataset**
(`scripts/publish_dataset.sh`, sha256-pinned at app start). Every service used, its free tier and what would
trigger a cost: `docs/design/C_dashboard_hosting.md` → *Cost: $0*.

## Data

All inputs are downloaded by the pipeline from pinned, public sources and checksum-verified.

| Data | Source | Version |
|---|---|---|
| Human Lung Cell Atlas, core + extended (Sikkema et al. 2023, *Nat Med*) | CELLxGENE Census | `2025-11-08` |
| Single-cell Lung Cancer Atlas, extended (Salcher et al. 2022, *Cancer Cell*) | CELLxGENE Census | `2025-11-08` |
| Visium CytAssist FFPE human lung squamous cell carcinoma (`CytAssist_FFPE_Human_Lung_Squamous_Cell_Carcinoma`) | 10x Genomics public dataset | Space Ranger 2.0.0 |
| GENCODE v44 basic annotation | EBI | v44 |

Why both atlases: HLCA contains only 3 LUSC donors from a single study, so it cannot support a
tumour-vs-normal comparison alone. LuCA contributes most LUSC patients, across several studies. HLCA remains the
healthy-lung reference. Merging them safely (deduplication, gene space, label crosswalk, nested batches,
over-correction checks) is described in [DEVELOPMENT_LOG §3.3](DEVELOPMENT_LOG.md#33--merging-two-atlases--what-can-go-wrong-and-what-we-do-about-it).

## Results (run 4, 2026-11-17)

Full auto-generated report: [`results/reports/summary.md`](results/reports/summary.md) (results are not
committed; regenerate with `pixi run lusc-atlas report`). What changed from run 2 and why:
[docs/design/OVERHAUL_RUN3.md](docs/design/OVERHAUL_RUN3.md) §5; interpretation and caveats:
[DEVELOPMENT_LOG §3.12](DEVELOPMENT_LOG.md); run 4 (healthy = lung tissue from people without cancer; two checks
of the paired test) and its results: [§3.13](DEVELOPMENT_LOG.md). Run 4 changed only Context results, by design:
the paired samples, and so the Evidence, are the same as in run 3.

**In short:**
- Within the same patients, tumour tissue holds **more regulatory T, B and plasma cells** and **fewer alveolar
  macrophages** than the normal lung next to it.
- Immune cells in the tumour are reprogrammed: **126 robust gene changes** across the 10 immune cell types tested, e.g.
  *CXCL13* and *ENTPD1* (markers of exhausted, tumour-reactive T cells) in CD8 T cells, and *SPP1* and *MMP12* in macrophages.
- Malignant cells show the expected **3q gain / 3p loss**, but these calls failed their pre-registered
  false-positive check, so everything built on them is provisional.
- In tissue, tumour epithelium forms distinct niches, separate from immune- and fibroblast-rich ones (one patient,
  descriptive).

| Stage | Result |
|---|---|
| Cohort | 128 donors, 15 studies, 219,557 cells selected → 121 donors, 200,848 cells after QC. Healthy: 87 donors selected, 81 after QC (lung tissue from people without cancer, 9 studies). 15 LUSC patients with tumour and adjacent-normal tissue, from 4 studies (the paired design) |
| QC | 200,848 of 217,462 cells kept (per sample × compartment MAD; 5,655 high-mitochondrial cells; 898 Scrublet doublets) |
| Integration | scANVI chosen on held-out labels (scIB total 0.683; sysVI 0.670, scVI 0.648, Harmony 0.608, PCA 0.562) |
| Malignant cells | 16,174 CNV-called cells; 29 patients with ≥ 10, with the expected 3q gain / 3p loss — but the **pre-registered false-positive check failed** (7.9 % of adjacent-normal epithelium called, limit 5 %), so every malignant-cell result is provisional |
| Paired DE | 10 immune cell types tested at the primary tier; 126 robust changes (> 1.5-fold at a global FDR of 5 %, no study contradicting, surviving leave-one-study-out, not a contamination suspect), e.g. *CXCL13*, *ENTPD1* in CD8 T cells, *SPP1*, *MMP12* in macrophages. No epithelial or stromal type has enough paired patients |
| Checks of the paired test | label-swap (sign-flip) null: 0.51 % of genes at p < 0.01 on average, no cell type above the 3 % flag, so the paired test is not too liberal; a per-patient table shows what each adjacent-normal control contains |
| Cross-study null | two sets of *healthy* studies (lung tissue only) differ in 6.4–60.8 % of genes at p < 0.01: comparisons across studies (tumour vs healthy) are Context, hypothesis-generating only |
| Composition | within patients, tumour has more regulatory T, B and plasma cells and fewer alveolar macrophages and non-classical monocytes (three models agree); Milo agrees in direction but no neighbourhood passes FDR |
| Trajectory | malignant cells sit further from healthy basal cells (median pseudotime 0.28 vs 0.19); descriptive, root and endpoint come from different atlases, and the ordering depends substantially on the embedding (scVI sensitivity ρ = 0.59) |
| Spatial | 10x LUSC section (3,816 spots after QC) deconvolved into 26 cell types; 8 CellCharter niches, two of them 58–67 % tumour epithelium and one 30 %; n = 1 patient |
| Cell–cell communication | strongest paired changes involve neutrophils (VEGFA, PLAU; descriptive tier — 5 patients, 1 study); the paired communication tensor (11 patients) shows no programme that differs between tissues |

**Known issues:** listed with severity and status in the dashboard (*Caveats & limitations* on each page) and in
[DEVELOPMENT_LOG §3.10/§3.12](DEVELOPMENT_LOG.md). The ones that limit conclusions: the paired design is
immune-only, four studies carry it, malignant calls failed their false-positive check, and the spatial data are
one patient.

## Repository layout

```
config/config.yaml         every parameter, path, version and checksum (single source of truth)
config/label_crosswalk.csv HLCA ↔ LuCA cell-type mapping to a harmonised level
src/lusc_atlas/            analysis package — one module per stage, `steps.py` wires I/O; `export.py` builds the DuckDB
workflow/Snakefile         Snakemake rules generated from steps.py
scripts/                   run_all.py (sequential), run_parallel.sh (branch-parallel), publish/deploy helpers
app/                       Streamlit dashboard (views/ = one page per stage; lib/ = db, plots, explanations)
docs/dashboard_content.yaml all dashboard wording and decisions (no numbers; numbers come from the DB)
docs/design/               design notes, run-3 overhaul, hosting/cost, learning notes
docs/ROADMAP.md            deferred and follow-up items
tests/                     unit tests on synthetic data + dashboard page tests (CI)
legacy/v1/                 original notebooks (outputs stripped; originals in tag v1.0.0)
docs/v1_report.pdf         original project report
```

## Limitations

- One Visium section: spatial results are descriptive (n = 1).
- Atlas data are processed counts; ambient RNA cannot be removed without raw droplet matrices.
- Malignant calls are CNV-based; samples with few CNVs may be under-called, and the calls of runs 3 and 4 failed
  the pre-registered adjacent-tissue false-positive check.
- Only immune cell types can be compared within patients; tumour-epithelium results cross atlases.
- Pseudotime across donors describes transcriptional distance from healthy basal cells, not lineage.

## Status and what's next

**Done:** v2.0 pipeline, four full runs, run 4 deployed with the Evidence/Context dashboard (2026-11-24).

**Next (in this order):**
1. **Codebase cleanup** — remove dead or unwired code (incl. the parked agent/MCP prototype in
   `src/lusc_atlas/agent/`), retire superseded run notes, make docs and code agree.
2. **Architectural reasoning page** — for each design decision: why it was made, the alternatives, and why they
   were not chosen.
3. **Rerun skill** — one-shot reruns of the pipeline with a new contrast.

**Open scientific items** (details: [docs/design/OVERHAUL_RUN3.md](docs/design/OVERHAUL_RUN3.md) §6):

| Item | Next step |
|---|---|
| CNV false-positive check failed (7.9 % > 5 %, one study) | inspect that study's adjacent cells; pre-register a per-study reference rule, no tuning on these data |
| Trajectory stability (scVI sensitivity ρ 0.83 → 0.59) | repeat over several scVI seeds and roots |
| Paired design is immune-only | add a cohort with matched tumour/normal epithelium |
| Spatial is one patient | add public LUSC Visium/Xenium sections |
| Stricter integration benchmark | mask one whole study's labels at a time |
| Malignant programmes | per-patient NMF meta-programmes (Gavish 2023) |
| Doublets, spot cell counts | scDblFinder as a second caller; nuclei counts from H&E for cell2location |

Longer-term ideas (histology features, TCGA projection, ambient-RNA sensitivity): [docs/ROADMAP.md](docs/ROADMAP.md).

## Authors

Archana Balasubramanian, Shivaramakrishna Srinivasan, Aaryan Sharma, Aathira Sarath Chandran, Hersh Gupta.

## Citation

See [`CITATION.cff`](CITATION.cff). Please also cite the HLCA, LuCA and the methods listed in the
development log.
