# hatkit-run

`bin/hatkit-run` is the one runner for every HATKit pipeline. It replaces the six v1.0 wrappers, which each re-implemented step ordering, resume, LSF submission, logging and dry-run.

## A pipeline

```
pipelines/<name>/
  config.sh    parameters; sourced with set -a, so every value reaches the steps
  steps.sh     step definitions, in run order
  scripts/     step scripts: .sh -> bash, .py -> $HATKIT_PYTHON (or python3), .R -> Rscript
```

`steps.sh` is bash, one `step` line per step:

```bash
step peak_annotation 01_peak_annotation.sh  modules=homer/4.9.1
step signal_at_peaks 02_signal_at_peaks.sh  after=peak_annotation modules=deeptools/3.5.6 mem=32000 cores=8
step motif_scan      07_motif_scan.py       after=peak_annotation -- --threshold "${FIMO_THRESHOLD}"
step figures         13_plotting.py         after=motif_scan plot=1
```

| Key | Meaning |
|---|---|
| `after=a,b` | dependencies (must be earlier steps); used to skip dependents after a failure |
| `modules=` | environment modules loaded for this step on the HPC; ignored where there is no `module` command |
| `mem=`, `cores=`, `queue=`, `time=` | LSF resources (defaults 8000 MB, 1 core, `$HATKIT_LSF_QUEUE` or `standard`) |
| `plot=1` | the script may live in the private plots repo (`$HATKIT_PLOTS_DIR/<pipeline>/`); skipped if absent |
| `-- args...` | arguments passed to the script; config values are already expanded |

Each step sees `RUN_DIR`, `STEP_DIR` (its own `NN_<step>/` output dir), `STEP_NAME`, `PIPELINE_DIR`, `SCRIPTS_DIR`, `INVOCATION_DIR`, `HATKIT_ROOT`, and every variable from `site.config` and `config.sh`.

## Running

```bash
hatkit-run wt --list
hatkit-run wt --dry-run
hatkit-run wt --lsf                     # each step via bsub -K
hatkit-run wt --resume latest           # skip steps that succeeded and have not changed
hatkit-run wt --from motif_scan --to figures --keep-going
```

A run directory holds `state.tsv` (status and fingerprint per step), `run.log`, `logs/<step>.log`, `run_info.txt` (host, user, git commit, command) and `config/` (copies of `steps.sh`, `config.sh`, `site.config`).

## What changed from v1.0

- **Resume checks for changes.** Each step's fingerprint covers its script, its arguments and `config.sh`. On `--resume`, a step that succeeded is skipped only if all three are unchanged. v1.0 skipped any step marked SUCCESS, even after a threshold change.
- **Tool loading is declared, not coded.** `modules=` replaces the per-script `load_dependency` / conda-skip logic. Off the HPC, `HATKIT_TOOL_PATH` (or `HATKIT_TOOL_PATH_<PIPELINE>`) supplies the tools.
- **One state format** (`state.tsv`) instead of `pipeline_state.json`, `.done` files and `.state/` markers.
