# HATKit 2.0 architecture

## Principles

1. **One implementation per rule.** v1.0 carried 5 diverged copies of `utils.sh`, 3 differential-table readers and 2 subclass collapsers. Each rule now has one home in `src/hatkit/`, with tests.
2. **Behavior is set by arguments, not the environment.** v1.0 functions read `PVAL_MODE_*`, `GATA1_LFC_SIGN`, `CONTIG_FILTER` from `os.environ`. Library functions now take these as parameters; only the CLI and workflow configs read settings.
3. **Versions become flags.** Where predecessor scripts differ in a way that matters (e.g. `merge` vs exact-dedup subclass collapse, nominal vs FDR p-values), the difference is an option, not a copy.
4. **Every stochastic step is seeded.** `hatkit.stats.rng()` refuses `None`.
5. **Library first, orchestration second.** Analysis logic lives in the package and its CLI. Pipelines are run by one parent bash runner (`bin/hatkit-run`) that only wires steps together, so the library stays usable from scripts, notebooks or a workflow engine. A Snakemake workflow repo built on this library is planned as a separate project after the refactor.
6. **No figures in the core.** Thesis figures stay in the private repo; generic plot types go to Admin_tools.

## Layout

```
src/hatkit/      library + CLI (hatkit <command>)
bin/hatkit-run   parent pipeline runner (bash)
pipelines/       one dir per pipeline: config.sh, steps.sh, scripts/
tests/           pytest, synthetic data only
docs/
```

## Roadmap

| Phase | Scope |
|---|---|
| 1 | Core library (genome, intervals, differential tables, stats), CLI, CI, parent runner — **done** |
| 2 | Move the six pipelines onto `hatkit-run` with scripts unchanged; validate against v1.0 outputs |
| 3 | `subclasses`, `motifs`, `signal` modules; rewrite step scripts on the library, re-validating each |
| 4 | Standalone scripts and notebooks: fold useful ones into the CLI, archive the rest |
| 5 | Docs, synthetic example dataset, release |
