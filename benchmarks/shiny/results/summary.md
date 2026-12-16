| Metric | Before median | After median | Change | After p95 | n (before/after) |
|---|---|---|---|---|---|
| **Warm worker, new session** | | | | | |
| Search box usable (s after page start) | 1.02 s | 1.05 s | +0.03 s (-3% faster) | 1.16 s | 20/20 |
| Genome landscape painted | 2.84 s | 2.04 s | -0.80 s (28% faster) | 2.47 s | 20/20 |
| Flow figure (Sankey) painted | 2.88 s | 2.13 s | -0.75 s (26% faster) | 2.58 s | 20/20 |
| Trans tab, first circle | 1.63 s | 0.36 s | -1.27 s (78% faster) | 0.39 s | 20/20 |
| Trans, switch to a new locus | 1.33 s | 0.09 s | -1.24 s (93% faster) | 0.11 s | 20/20 |
| Trans, back to a locus seen before | 1.33 s | 0.08 s | -1.25 s (94% faster) | 0.10 s | 20/20 |
| Trans, B again | 1.25 s | 0.08 s | -1.18 s (94% faster) | 0.09 s | 20/20 |
| **Fresh R process, first visit** | | | | | |
| Search box usable (s after page start) | 1.10 s | 1.07 s | -0.03 s (3% faster) | 1.14 s | 5/5 |
| Genome landscape painted | 6.27 s | 2.91 s | -3.37 s (54% faster) | 3.03 s | 5/5 |
| Flow figure (Sankey) painted | 6.34 s | 3.48 s | -2.85 s (45% faster) | 3.58 s | 5/5 |
| Trans tab, first circle | 1.69 s | 1.64 s | -0.05 s (3% faster) | 1.71 s | 5/5 |
| Trans, switch to a new locus | 1.23 s | 1.23 s | +0.00 s (-0% faster) | 1.25 s | 5/5 |
| Trans, back to a locus seen before | 1.17 s | 0.08 s | -1.09 s (93% faster) | 0.09 s | 5/5 |
| Trans, B again | 1.17 s | 0.08 s | -1.09 s (94% faster) | 0.08 s | 5/5 |
| R start + data load (server ready) | 6.44 s | 6.43 s | -0.01 s | 6.75 s | 5/5 |

Failed runs: before 0, after 0.  
Memory (R process RSS): before: 338 MB after first visit, 360 MB after warm runs; after: 323 MB after first visit, 336 MB after warm runs
