# HATKit v1.0 — thesis pipeline archive

HATKit (HemTools Auxiliary Transcription Factor Kit) v1.0 archives the six analysis pipelines behind my dissertation on BCL11A, GATA1 and NF-Y chromatin occupancy in HUDEP-2 erythroid cells. The pipelines are kept as they were run. The only changes make them independent of where the repo and data live, and runnable off the St. Jude HPC. HATKit 2.0, a refactored toolkit, will be developed on `main`.

| Pipeline | Thesis chapter | Wrapper | Run from |
|---|---|---|---|
| `wt` | 3 — WT regulatory landscape | `run_wt_pipeline_v2.sh --samples samples.tsv` | `wt/data_final` |
| `ko` | 4 — chronic BCL11A knockout | `run_ko_pipeline.sh` | `chronic_perturbation/data_final` |
| `miniaid` | 5 — acute BCL11A degradation | `run_miniaid_pipeline.sh` | `acute_perturbation/data_final/miniAID` |
| `dtag` | 6 — acute GATA1 degradation | `run_dtag_pipeline.sh` | `acute_perturbation/data_final/dTAG` |
| `cryptic` | 6 — cryptic BCL11A sites | `run_cryptic.sh` | `acute_perturbation/data_final/cryptic_pipeline` |
| `integrative` | 7 — cross-system integration | `run_integrative_pipeline.sh` | anywhere (writes to `integrative/data_final/runs`) |

"Run from" is relative to the thesis data root; each wrapper writes its dated run directory there, as before. Each wrapper's `--help` lists its steps and options.

## Layout

```
site.config.example   machine-specific settings (copy to site.config)
lib/                  site.sh (sourced by every pipeline.config) + shared helpers
pipelines/<name>/     wrapper, config/pipeline.config, scripts/
envs/                 conda specs mirroring the HPC modules
tools/                capture_env.sh, data_manifest.py, compare_runs.py
manifests/            checksums of the input data each pipeline ran on
```

## Setup

1. `cp site.config.example site.config` and fill it in: the thesis data root, references (`hg19.fa`, `hg19.chrom.sizes`, `hg19.blacklist.bed`), the shared HemTools and Corces resources, and, for LSF, the project code.
2. **On the St. Jude HPC:** nothing else. Each step loads its pinned module, as originally.
3. **Elsewhere (Linux):** create the environments in `envs/` and list their `bin` dirs in `HATKIT_TOOL_PATH`, as `site.config.example` shows. There are eight because the pipelines ran on two Python stacks (module 3.9.9 and conda 3.13.9) and two deepTools/bedtools versions, and HOMER, MEME and R cannot share an environment. Install HOMER's genome once:
   ```bash
   perl "$CONDA_PREFIX/share/homer-4.9.1-6/configureHomer.pl" -install hg19   # in hatkit-homer
   ```

## Data

The sequencing data is unpublished and is not in this repository. Pipelines read it from `HATKIT_THESIS_ROOT` using the original directory layout. `manifests/` records the relative path, size and MD5 of every input:

```bash
python3 tools/data_manifest.py --verify manifests/<pipeline>_data.tsv --base <data dir>
```

## Verifying a rerun

```bash
python3 tools/compare_runs.py <frozen run dir> <new run dir> \
    --alias /research_jude/rgs01_jude=//research/rgs02
```

Every data output is compared; float formatting and path prefixes are tolerated, and logs and images are skipped. dTAG and cryptic also ship anchor registries (`anchor_registry.py`, `13_anchor_registry.py`) that recompute their headline numbers. Some steps draw random numbers without a seed, so expect small differences there. `wt` `05_permutation_test.R` is one; HOMER's randomized-genome background is another.

## Figures

Figure-rendering scripts live in a separate private repository. Point `HATKIT_PLOTS_DIR` at it to run them as part of the pipelines. Without it, figure steps are skipped and every analysis output is still produced. One exception: dTAG's step 23 collects per-figure summary tables written by the figure steps, so those tables need the private repo.
