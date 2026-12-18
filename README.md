# HATKit 2.0 (in development) 

HATKit (HemTools Auxiliary Transcription Factor Kit) is a Python toolkit for transcription-factor occupancy, chromatin accessibility and differential-peak analysis. It grew out of the six pipelines behind my dissertation on BCL11A, GATA1 and NF-Y in HUDEP-2 erythroid cells. Those are archived unchanged as **v1.0** (tag `v1.0`); 2.0 rebuilds them as one tested, installable library with workflows on top. Under ownership of the Y. Cheng Lab of the St Jude Hematology Department.

## Install

```bash
pip install -e ".[dev]"
hatkit --help
```

## Use

```bash
# gained / lost peaks from a HOMER-annotated DESeq2 table
hatkit da atac_treat_vs_untreated.tsv --pval fdr --lfc 1 --outdir da/ --prefix atac

# keep canonical contigs only
hatkit contigs peaks.bed --mode canonical --out peaks.canonical.bed
```

```python
from hatkit.de import load_de_table, call_da
df = load_de_table("gata1_diff.tsv", pval="nominal", lfc_sign=-1)
df["call"] = call_da(df, lfc=1.0, pval=0.05)
```

## Status

| Module | Replaces (v1.0) | State |
|---|---|---|
| `hatkit.genome` | contig filters in miniAID, integrative, WT | done |
| `hatkit.intervals` | BED/HOMER coordinate helpers, overlap index | done |
| `hatkit.de` | three differential-table readers (miniAID, KO, integrative) | done |
| `hatkit.stats` | BH-FDR, permutation p-values, seeded RNG | done |
| `hatkit.subclasses` | occupancy-subclass build/collapse/assign (KO, miniAID, integrative) | next |
| `hatkit.motifs` | FIMO/HOMER result parsing, literal motif scans | planned |
| `hatkit.signal` | bigWig summaries, metaplot matrices | planned |
| `bin/hatkit-run` | the six bash wrappers (state, resume, LSF, dry-run) | done |
| `pipelines/` | the six v1.0 pipelines, moved onto `hatkit-run` | next |

See [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) for the design and roadmap, [docs/RUNNER.md](docs/RUNNER.md) for the pipeline runner and [docs/STYLE.md](docs/STYLE.md) for the code format.

## Standalone tools

`tools/` holds standalone scripts kept as written, outside the library:

| Tool | What it does |
|---|---|
| `diffExpress_analysis_v4.py` | volcano plots, up/down region tables and replicate-correlation regression from DiffPeak/DiffGenes DESeq2 output |

## Development

```bash
pytest
ruff check src tests && ruff format --check src tests
shellcheck -S warning bin/hatkit-run
```
