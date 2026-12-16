# Shiny performance benchmarks

Tools for measuring how fast the Explorer's plots appear, and for checking
that a faster version gives exactly the same results.

| File | What it does |
|---|---|
| `bench_browser.js` | Opens the app in headless Chromium (1366×900) and times, per new session: search usable, genome landscape painted, flow figure painted, Trans circle first draw, switching loci. "Painted" means the image has decoded or the Sankey nodes exist, not just that Shiny went idle. |
| `run_bench.sh` | Starts the app, runs cold visits (fresh R process each) and warm visits (new sessions on one running process), and records memory. |
| `summarize.py` | Before/after table with median, p95 and run counts. |
| `profile_outputs.R` | R-only cost of building and drawing each plot. |
| `rprof_session.R`, `rprof_summary.R` | Rprof of the server during one warm session. |
| `dump_app_state.R`, `test_equivalence.R` | Exact (`identical()`) comparison of every data object, release-fixed output HTML, table download and circos drawing (all 83 trans loci) between two versions of the app. |
| `test_export_policy.R` | Runs every download it can and fails if a table export has an AD GWAS p-value, z-score or -log10 p column. Lists figure exports for a person to check. |

## Reproduce

Needs R with the app's packages, Node and Playwright (Chromium).

```bash
git worktree add ../explorer_base <baseline-commit>
cd benchmarks/shiny
./run_bench.sh ../../../explorer_base/app before 7201 20 5 results
./run_bench.sh ../../app                after  7202 20 5 results
python3 summarize.py results > results/summary.md

Rscript dump_app_state.R ../../../explorer_base/app base.rds
Rscript dump_app_state.R ../../app opt.rds
Rscript test_equivalence.R base.rds opt.rds        # must print PASS
Rscript test_export_policy.R ../../app             # must print PASS
```

Run both versions on the same machine one after the other, with nothing else
heavy running. Do not compare a local run with the hosted app.
