# PC-2639 Audit, Repaired Solver, and Mechanism Benchmarks

Independent line-by-line audit, bug fixes, exact verification benchmarks, and multi-protocol mechanism study for **PC-2639**: *"How domain nucleation and growth set the coercive field in ferroelectric hafnia"* (`fam06` `ferroelectric()` 3D thin-film kinetic Ising proxy).

> **Scope note (partial result / computational proxy audit):** This work audits the original 512-replica dimensionless kinetic Ising archive (`J = 1`, `L = 96`, `H = 1..4`, `T = 0.45..0.90`, `sigma_bias = 0.1`), fixes all numerical, sampling, and diagnostic bugs in a repaired solver (`submission/solve_fixed.cpp.gz`), validates the implementation against exact `2^N` finite-lattice enumeration and Onsager/Yang solutions, and quantifies exact switching regimes across 1,182 new ramp runs plus constant-field wall-velocity and Avrami/KAI controls. It **does not** provide first-principles atomic switching rates, long-range depolarization fields, ferroelastic strain coupling, or the finite-temperature macroscopic coercive field of real `Pca2_1` `HfO2` capacitors; that full problem remains open.

## Key Bugs and Limitations Identified in Original `solve.cpp`

The original `PC-2639` archive shares the byte-identical `fam06` source file (`sha256: af94f81234a916395d8bdd66b11a7e0496d6cf30611d9e6bee5b8c1976658e7a`). Exact bit-for-bit replay of shard 0 replica 0 (`seed = 2639000000000`, `coercive = 1.3795`, final trace `[4.99, 1, 193, 9830]`) confirms reproduction of the archive code.

| # | Defect in original `solve.cpp` | Observed archive impact | Fix in `submission/solve_fixed.cpp.gz` |
|---|---|---|---|
| 1 | `isolated` / `growth` counters count every `-1 -> +1` flip without subtracting `+1 -> -1` reverse flips or requiring cluster survival | `iso_end > N` in **24/512** runs (max `2.308 N` = 21,269 in 9,216 spins); `gro_end > N` in **466/512** runs (max `5.332 N` = 49,136; `(iso+gro)/net` up to `6.307`) | Exact 8-way flip decomposition `(iso/gro) x (up/dn) x (surf/bulk)` with exact conservation check, pure size-1 flicker counter (`iso_died_s1_pure`), DSU birth-lineage tracking (`max_size >= 4, 16, 64`), and 6-neighbor BFS cluster snapshots at `E_10, E_50, E_90` |
| 2 | Integer truncation `int(0.01 / rate)` and non-integer step bound `5.0 / rate` | At `rate = 10^-3.5 = 3.16228e-4`: `int(31.6228) = 31` -> sample spacing `dE = 0.00980306` and **511** samples instead of 500; `15,812` steps (`E_max = 4.99956`) | Exact `llround(dE_sample / rate)` and `llround(E_max / rate)` with step indices logged explicitly |
| 3 | Imbalanced replica allocation `(idx / 8) % 3` with `REPS = 128` | `rate = 1e-4` gets **192** replicas (6/cell); `10^-3.5` and `1e-3` get **160** each (5/cell) | Balanced allocation: **288** runs (`96` cells x `3` replicas) in `cluster_audit.json.gz` |
| 4 | Trace records `t = 0` *after* the first MCS sweep | Initial magnetization shifted away from exact `-1.0` / `-0.75` in **84/512** archive replicas | Exact pre-sweep `t = 0` state emitted before sweep 0 |
| 5 | No surface (`z = 4, 5`) vs interior (`z = 6`) tagging | Masks the origin of the `~+0.9 J` coercive-field jump from `H = 1` to `H = 2` and saturation for `H = 2..4` | Separate surface vs bulk counters, `n_pos_surf` / `n_pos_bulk`, and surface-vs-bulk birth tag of every surviving nucleus |
| 6 | Unguarded `exp(2 m_i (a + E + bias_i) / T)` | Safe for archive `T >= 0.45, E <= 5` (max arg `~51`), overflows for `T -> 0` or large `E` | Numerically safe `glauber_prob(dH, T)` handling exact `T = 0` and `|dH/T| > 500` |
| 7 | Missing controls: no `rate = 0` detailed-balance test, fixed `L = 96`, fixed `sigma_bias = 0.1`, narrow 1-decade ramp sweep, zero depolarization | Cannot distinguish SD vs MD/KAI, wall-mobility vs nucleation laws, disorder pinning, or finite-size scaling | Added `benchmarks`, `const_field` (`v(E)` & KAI), `finite_size` (`L = 48, 96, 192`), `disorder_depol` (`sigma_bias = 0..0.4` & mean-field `alpha_dep = 0..1.0`), and `rate_scaling` (`10^-5..10^-2`) |

All 512 archive replicas reached complete reversal well before `E = 5` (`coercive < 0`: `0/512`, `coercive_mismatch`: `0/512`, `m_end < 0.999`: `0/512`).

## Main Verified Physics Findings

1. **Archive `isolated` flips are predominantly reversible thermal flickers, not nucleation.**
   - In the balanced 288-run `cluster_audit` grid (`L = 96`), `iso_up_c / N` reaches **`2.1232`** (`19,567` flips in `9,216` spins at `H = 1, T = 0.90, rate = 1e-4, seed_wall = 0`), yet **`17,377` (`88.8%`)** never touched a `+1` neighbor before flipping back, **`19,560`** died as isolated spins, and only **`1`** became a supercritical nucleus (`>= 16` spins).
   - Across all unseeded `cluster_audit` runs, the mean fraction of `iso_up_c` flips that die at size 1 without ever touching a `+1` neighbor is **`0.8886` (`88.9%`)** (reaching **`98.0–99.1%`** in warm seeded runs).
   - Unseeded `PC-2639` runs lie deep in the **single-droplet (SD)** regime (Rikvold et al. 1994), not multi-droplet Avrami/KAI: `nuc_ge16_c` is typically `1.0–2.0`, `S_max / N_pos >= 0.96`, and reversal is an abrupt avalanche (`E_90 - E_10 = 0.0085–0.0208`).

2. **Exact separation of wall-growth vs fresh-nucleation reversal.**
   - For all 144 seeded (`seed_wall = 1`) `cluster_audit` runs (`rate <= 1e-3`), **`nuc_ge16_c == 0`** and the exact BFS component connected to the initial stripe holds **`>= 99.9132%`** (`0.999132–1.000000`) of all `+1` spins at `E_c`, with broad transitions (`E_90 - E_10 = 0.18–1.29`).
   - Only at the fastest ramp rate **`rate = 1e-2`** in the 3-decade sweep do fresh supercritical nuclei begin competing alongside the seeded walls (`12` seeded runs with `nuc_ge16_c = 1..4`, reducing `seed_comp_pos / n_pos` to as low as `0.9420` at `H = 1, T = 0.90`).

3. **Free-surface heterogeneous nucleation governs `H >= 2` films.**
   - Open `z` boundaries give coordination `z = 4` (`H = 1`), `z = 5` (surface layers `z = 0, H - 1` for `H >= 2`), and `z = 6` (interior layers for `H >= 3`).
   - A `z = 5` surface spin pays `2J` less barrier to flip than a `z = 6` bulk spin; similarly, advancing a flat `(100)` wall in `H = 1` unzips barrierlessly along the wall at any `E > 0` (`a = 2 - 2 = 0`), whereas on a surface of an `H >= 2` film a 1D ledge has `a = 2 - 3 = -1` and requires **`E >= 1.0`** to unzip barrierlessly.
   - This explains both the large jump from `H = 1` to `H = 2` (saturation for `H = 2..4`) and the direct `cluster_audit` measurement across all 72 unseeded `H = 3, 4` runs: **`98.26%`** of all supercritical (`>= 16`) nuclei form on surface layers, and the **winning cluster originated on a surface in `71/72` (`98.6%`) runs**.

4. **Zero-parameter wall-velocity closure and opposite finite-size scaling.**
   - Measuring steady-state seeded wall mobility `mu = v_wall / E` directly at constant field (`E = 0.05..0.20`, `H = 1`, `sigma_bias = 0.1`) predicts the ramped coercive field `E_c = sqrt(3 L r / (8 mu))` with **no free parameters** to **`0.13%`** relative error at `T = 0.90`, **`0.21%`** at `T = 0.60`, and **`3.64%`** at `T = 0.45` (`rate = 1e-4, L = 96`).
   - Across **3 decades** (`rate = 10^-5..10^-2`), `H = 1, seed_wall = 1` obeys the viscous power law `E_c ~ rate^alpha` with **`alpha = 0.4816` (`R^2 = 0.9997`)** at `T = 0.90`, `0.4608` (`R^2 = 0.9983`) at `T = 0.60`, and `0.4139` (`R^2 = 0.9945`) at `T = 0.45`. By contrast, unseeded `H = 1` follows the 2D Merz/CNT nucleation law `ln(1/r) ~ B / E_c` (`R^2 = 0.9936` at `T = 0.90`, `0.9940` at `T = 0.60`, `0.9711` at `T = 0.45`), and seeded `H = 4` (`T = 0.60`) follows `ln(1/r) ~ B / E_c` (`R^2 = 0.9994`) due to surface-step nucleation.
   - Varying `L in {48, 96, 192}` produces **opposite finite-size scaling**: seeded `E_c` **increases** with `L` in every condition (mean `E_c(192)/E_c(48) = 1.8746` for `H = 1`, near `sqrt(4) = 2.0`), whereas unseeded `E_c` stays flat or **decreases** while `nuc_ge16_c` surges (`1.5 -> 4.8 -> 18.0` at `H = 1, T = 0.90, rate = 1e-3`, crossing from SD to MD/KAI).

5. **Constant-field Avrami/KAI, disorder, and mean-field depolarization checks.**
   - Naive constant-field Avrami fits `ln(-ln(1 - q))` vs `ln(t)` inflate to `n = 7.11–10.44` in the weak-field SD regime (`H = 2, E = 1.40`; `H = 4, E = 1.60`) due to long stochastic incubation times, falling toward **`n = 3.198`** at `H = 1, E = 1.30` (near the 2D continuous-nucleation value `n = d + 1 = 3`).
   - Quenched random field `sigma_bias = 0.1` shifts `E_c` by `< 5%` relative to clean `sigma_bias = 0.0` across `T = 0.45..0.90`; increasing to `sigma_bias = 0.4` weakly pins `H = 1` walls (`+17%` at `T = 0.90`) while lowering unseeded nucleation fields (rare favorable sites) and `H >= 2` step-nucleation barriers.
   - Adding an illustrative uniform mean-field depolarization term `E_eff = E - alpha_dep * m` (`alpha_dep = 0..1.0`, `T = 0.60`) lowers `E_c` strongly (`2.097 -> 1.073` for `H = 4, sw = 0`) and broadens transitions by `>15x` (`dE: 0.03 -> 0.64`) via negative feedback. This is **not** a spatially resolved `1/r^3` dipolar solver.

## Physical Gaps Relative to Real `Pca2_1` `HfO2`

- **Deep subcritical dimensionless model:** `T = 0.45..0.90` corresponds to `T / T_c(2D) = 0.198..0.397` (`T_c(2D) = 2 / ln(1 + sqrt(2)) = 2.26919`) and `T / T_c(3D) = 0.100..0.200`. Real `HfO2` operates at finite temperature with strongly anisotropic polar/spacer layers (`Pbcn`/`Pbca`/`Iba2`-type walls, Lee et al. 2020; Yang et al. 2025).
- **Missing physics:** No long-range dipole-dipole / imperfect-electrode depolarization field, no elastic strain or 90-degree ferroelastic walls, no oxygen-ion hopping barrier asymmetry, and no microscopic `HfO2` rates.
- **Ramp-rate scale:** Dimensionless `rate = 10^-5..10^-2` in `J / MCS` corresponds to ultrafast switching (orders of magnitude faster than quasistatic `kHz` loops if `1 MCS ~ 1 ps`).
- **Context vs Yang et al. (*Phys. Rev. X* 15, 021042, 2025; arXiv:2403.09426):** That multiscale atomistic study links critical nuclei to NLS and KAI switching in `HfO2` (3–20 nm thickness scaling), predicts a **`0.1 MV/cm`** lower limit for KAI-type switching from mobile domain walls, and demonstrates **`1 MV/cm`** in `60 nm` `(HfO2)_3/(ZrO2)_3` superlattices. Our kinetic Ising audit reproduces the conceptual NLS/SD-vs-KAI/wall-growth dichotomy and free-surface control cleanly, but cannot yield material-specific `MV/cm` barriers.

## Verification

All checks run with pure Python 3 standard library (`PYTHONDONTWRITEBYTECODE=1`):

```bash
./verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 submission/tamper_test.py
```

- **Exact `2^N` finite-lattice enumeration (8 cases, incl. free-`z` `H = 3, 4` and nonzero random field `sigma_bias = 0.3`):** all pass within `max |z| = 1.9851`.
- **Onsager (1944) exact 2D energy & Yang (1952) magnetization (`L = 64`, 4 temperatures):** `max |e - u_exact| = 0.001193`, `max |z| = 0.7453`.
- **Exact flip conservation, monotonic thresholds, integer-rounded step/sample cadence, exact `t = 0` trace state, balanced `cluster_audit`:** verified across all **1,182** new ramp rows (`0` failures).
- **Determinism & tamper resistance:** `./verify.sh` output is byte-identical across repeated runs; `8/8` tamper tests caught.

## Repository Contents

- `verify.sh` — reproducibility entrypoint (`PYTHONDONTWRITEBYTECODE=1`).
- `submission/verify.py` — pure Python 3 stdlib independent verifier.
- `submission/tamper_test.py` — 8-case tamper-resistance suite.
- `submission/solve_fixed.cpp.gz` — repaired C++17/OpenMP solver (gzip, `mtime=0`).
- `submission/manifest.json` — SHA-256 manifest of solver and data files.
- `submission/data/archive_summary.json` — compact audit summary of the original 512 archive replicas and exact replay proof.
- `submission/data/*.json.gz` — `benchmarks`, `cluster_audit` (288), `rate_scaling` (336), `finite_size` (240), `disorder_depol` (318), `const_field` (`wall_vel` + `kai`).
- `log.md` — concise audit and computation log.
- `LICENSE` — Apache-2.0 (code) and CC BY 4.0 (text and data).

## References

All DOIs and arXiv IDs were verified via Crossref API / arXiv API:

1. T. Zhu, L. Ma, S. Deng, and S. Liu, "Progress in computational understanding of ferroelectric mechanisms in HfO2," *npj Comput. Mater.* **10**, 188 (2024), DOI: `10.1038/s41524-024-01352-0`.
2. J. Yang, J. Wu, J. Li, C. Zhou, Y. Sun, Z. Chen, and S. Liu, "Theoretical Lower Limit of Coercive Field in Ferroelectric Hafnia," *Phys. Rev. X* **15**, 021042 (2025), DOI: `10.1103/PhysRevX.15.021042`, `arXiv:2403.09426`.
3. X. Mu, Y. Wu, B. Zeng, J. Jiang et al., "Polarization switching of HfO2 ferroelectric in bulk and electrode/ferroelectric/electrode," *npj Comput. Mater.* **11**, 126 (2025), DOI: `10.1038/s41524-025-01633-2`.
4. K. Ooe, Y. Shen, K. Shitara, R. Maki et al., "Direct observation of cation-dependent polarisation switching dynamics in fluorite ferroelectrics," *Nat. Commun.* **17**, 2660 (2026), DOI: `10.1038/s41467-026-70593-y`.
5. X. Chen, Z. Wang, J. Meng, and T. Wang, "Hafnium-Based Ferroelectric Post-Moore Electronics: Device Physics, Integration Architectures, and Neuromorphic System Implementation," *Nano-Micro Lett.* **18**, 326 (2026), DOI: `10.1007/s40820-026-02158-z`.
6. W. J. Merz, "Domain Formation and Domain Wall Motions in Ferroelectric BaTiO3 Single Crystals," *Phys. Rev.* **95**, 690–698 (1954), DOI: `10.1103/PhysRev.95.690`.
7. R. Landauer, "Electrostatic Considerations in BaTiO3 Domain Formation during Polarization Reversal," *J. Appl. Phys.* **28**, 227–234 (1957), DOI: `10.1063/1.1722712`.
8. H. F. Kay and J. W. Dunn, "Thickness dependence of the nucleation field of triglycine sulphate," *Philos. Mag.* **7**, 2027–2034 (1962), DOI: `10.1080/14786436208214471`.
9. E. Fatuzzo, "Theoretical Considerations on the Switching Transient in Ferroelectrics," *Phys. Rev.* **127**, 1999–2005 (1962), DOI: `10.1103/PhysRev.127.1999`.
10. Y. Ishibashi and Y. Takagi, "Note on Ferroelectric Domain Switching," *J. Phys. Soc. Jpn.* **31**, 506–510 (1971), DOI: `10.1143/JPSJ.31.506`.
11. A. K. Tagantsev, I. Stolichnov, N. Setter, J. S. Cross et al., "Non-Kolmogorov-Avrami switching kinetics in ferroelectric thin films," *Phys. Rev. B* **66**, 214109 (2002), DOI: `10.1103/PhysRevB.66.214109`.
12. Y.-H. Shin, I. Grinberg, I.-W. Chen, and A. M. Rappe, "Nucleation and growth mechanism of ferroelectric domain-wall motion," *Nature* **449**, 881–884 (2007), DOI: `10.1038/nature06165`.
13. S. Liu, I. Grinberg, and A. M. Rappe, "Intrinsic ferroelectric switching from first principles," *Nature* **534**, 360–363 (2016), DOI: `10.1038/nature18286`.
14. H.-J. Lee, M. Lee, K. Lee, J. Jo et al., "Scale-free ferroelectricity induced by flat phonon bands in HfO2," *Science* **369**, 1343–1347 (2020), DOI: `10.1126/science.aba0067`.
15. P. A. Rikvold, H. Tomita, S. Miyashita, and S. W. Sides, "Metastable lifetimes in a kinetic Ising model: Dependence on field and system size," *Phys. Rev. E* **49**, 5080–5090 (1994), DOI: `10.1103/PhysRevE.49.5080`.
16. L. Onsager, "Crystal Statistics. I. A Two-Dimensional Model with an Order-Disorder Transition," *Phys. Rev.* **65**, 117–149 (1944), DOI: `10.1103/PhysRev.65.117`.
17. C. N. Yang, "The Spontaneous Magnetization of a Two-Dimensional Ising Model," *Phys. Rev.* **85**, 808–816 (1952), DOI: `10.1103/PhysRev.85.808`.
