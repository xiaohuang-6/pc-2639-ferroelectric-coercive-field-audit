# Audit & Verification Log — PC-2639

- **2026-12-25 09:20 UTC** — Started audit of `PC-2639` (`ferroelectric()` branch of shared `fam06` `solve.cpp`, SHA-256 `af94f81234a916395d8bdd66b11a7e0496d6cf30611d9e6bee5b8c1976658e7a`). Checked repository issues: no existing open/accepted `PC-2639` submission found.
- **2026-12-25 09:21 UTC** — Audited all 4 archive shards (`results_0..3.json`, 512 replicas, 96 groups). Identified:
  - `isolated` / `growth` flip counters omit reverse `+1 -> -1` flips and survival criteria (`iso_end > N` in 24/512, max `2.308 N`; `gro_end > N` in 466/512, max `5.332 N`; max `(iso+gro)/net = 6.307`).
  - `int(0.01 / rate)` truncates to `31` at `rate = 10^-3.5` (`dE = 0.00980306`, `tlen = 511`, `E_max = 4.99956`).
  - Imbalanced replica allocation: `192` (`rate = 1e-4`) vs `160` (`10^-3.5`) vs `160` (`1e-3`).
  - Trace `t = 0` recorded after 1 MCS sweep (`84/512` shifted from exact `m_0`).
  - No surface (`z = 4, 5`) vs bulk (`z = 6`) tagging, unguarded `exp()`, no fixed-`E` benchmark, no `L`/`sigma_bias`/`depol` controls, narrow 1-decade ramp sweep.
  - All 512 replicas switched before `E = 5` (`coercive < 0`: `0/512`).
- **2026-12-25 09:22 UTC** — Verified 17 literature DOIs/arXiv IDs via Crossref API and arXiv API (`2403.09426v3` abstract checked for `0.1 MV/cm` KAI lower limit and `1 MV/cm` 60 nm `(HfO2)_3/(ZrO2)_3` superlattice result). Note: corrected initial check to verify Liu, Grinberg, and Rappe (2016) is *Nature* **534**, 360–363 (`10.1038/nature18286`), not *PRL*.
- **2026-12-25 09:23 UTC** — Compiled `solve_fixed.cpp` (`g++ -O3 -march=znver3 -std=c++17 -fopenmp -Wall -Wextra`), zero warnings after cleaning unused local variable `yu`. Improved disordered `L=2, H=3` exact-enum benchmark from `T = 1.2` (slow ergodicity) to `T = 1.8` (`sigma_bias = 0.3, E = 0.35`, `800k` MCS).
- **2026-12-25 09:27 UTC** — Completed `cluster_audit` (288 balanced runs, 3m35s wall time on 8 threads). Confirmed `88.9%` mean pure size-1 flicker fraction in unseeded runs, `99.91%–100%` seeded-wall component dominance (`nuc_ge16_c = 0` across all 144 seeded runs), and `98.3%` surface share of supercritical nuclei (`71/72` surface winners) for `H = 3, 4`.
- **2026-12-25 09:28–09:44 UTC** — Completed exact bit-for-bit archive replay check (replica 0 matched identically: `coercive = 1.3795`, end `[4.99, 1, 193, 9830]`) and all remaining `solve_fixed` modes on 8 threads:
  - `benchmarks`: 2.7 s (8 exact `2^N` enumerations + 4 `L = 64` Onsager/Yang checks)
  - `const_field`: 47.5 s (wall velocity `v(E)` + constant-field Avrami/KAI curves)
  - `disorder_depol`: 2m24s (318 runs: `sigma_bias = 0..0.4` + mean-field `alpha_dep = 0..1.0`)
  - `finite_size`: 1m39s (240 runs: `L = 48, 96, 192`)
  - `rate_scaling`: 10m23s (336 runs: `rate = 10^-5..10^-2`, 3 decades)
- **2026-12-25 09:44 UTC** — Deterministically gzipped (`mtime=0`) solver and data files, generated `submission/manifest.json`, ran `./verify.sh` twice (byte-identical `PASS`), and ran 8-case `submission/tamper_test.py`.
