# Double Well — Part B: tunneling in imaginary time

PHYS 142 final project, Problem B. We measure the imaginary-time position correlator
C(τ) = ⟨x(0) x(τ)⟩ by path-integral Monte Carlo and fit it to the two-state form

    C(τ) ≈ |⟨φ0|x|φ1⟩|² cosh[ΔE(τ − β/2)] / cosh(βΔE/2)

to get the tunneling gap ΔE and the matrix element |⟨φ0|x|φ1⟩|. Both are compared with the
finite-difference eigenstates (Assignment 2) and with the exact correlator of the δτ lattice.
We also test whether a whole-path shift x_i → x_i + d helps the chain move between wells.

## Layout

| Path | What it is |
| --- | --- |
| `part_b.ipynb` | **Everything.** One self-contained notebook: theory, sampler, analysis, figures, answers to the handout questions, and verification checks. |
| `requirements.txt` | Python packages. |
| `results/` | Output of the default run: `summary.json` and one PNG per figure. |

The notebook needs no other files. `V`, `sweep` and `seed_numba` are copied unchanged from the group
notebook (`../Extension.ipynb`), so Part B uses exactly the group's local Metropolis sampler.

## Run

```bash
pip install -r requirements.txt
jupyter notebook part_b.ipynb     # Kernel -> Restart & Run All
```

Or headless, which executes the notebook and saves it with its outputs:

```bash
jupyter nbconvert --to notebook --execute --inplace part_b.ipynb --ExecutePreprocessor.timeout=3600
```

* **Run time.** The full run took about 19 minutes with numba on the machine used for the results. Without numba the code still runs
  in pure Python, but about 50× slower.
* **Quick test.** Set `QUICK = True` in the settings cell (§0) for a ~30 s run (4 seeds × 20,000 sweeps).
  Its numbers are too noisy to quote.
* **Reproducibility.** All randomness comes from `SEED = 10142`. Replicate r seeds the sampler with
  `SEED + r`, and the bootstrap uses `SEED`. A re-run gives the same numbers.

## Settings (all in the notebook's §0 cell)

| Name | Meaning | Default |
| --- | --- | --- |
| `ALPHA` | V(x) = αx⁴ − 2x² + 1/α, minima at ±1/√α | 0.4 |
| `BETA`, `DTAU` | inverse temperature β and time step δτ (N = β/δτ slices) | 16, 0.1 (N = 160) |
| `HIT` | single-slice proposal half-width h | 0.6 |
| `BURN`, `SWEEPS` | burn-in and production sweeps per chain | 20,000, 500,000 |
| `REPS` | independent chains | 20 |
| `THIN` | sweeps between stored lag vectors (the center is stored every sweep) | 25 |
| `SEED` | master random seed | 10142 |
| `BOOTSTRAP` | moving-block bootstrap resamples | 400 |
| `PRIMARY_CUTOFF` | fit window τ ≥ τ_min (0.5, 2 and 3 are also reported) | 1.0 |

The whole-path shift proposes d ~ Uniform[−2/√α, 2/√α], where 2/√α is the distance between the minima.

## Notebook outline

| § | Section | Main functions |
| --- | --- | --- |
| 0 | Setup, settings and plot style | `save`, `metrics_box`, `side_legend`, `pad`, `fmt_range` |
| 1 | Theory: path weight, eigenstate expansion, shift move | — |
| 2 | Model and local sampler (from the group notebook) | `V`, `sweep`, `seed_numba` |
| 3 | Benchmarks | `benchmark` (finite-difference eigenstates), `lattice_correlator`, `lattice_benchmark` (exact δτ transfer matrix) |
| 4 | C(τ) on one path, with FFT, reflection and translation checks | `measure_path` |
| 5 | Two matched samplers, 20 seeds | `run_replicate`, `simulate` |
| 6 | Mixing: well switches, τ_int, center traces, sample paths | `tau_int`, `count_switches`, `analyze`, `plot_switches`, `plot_acceptance`, `plot_tau_int`, `plot_center_trace`, `plot_paths` |
| 7 | Two-state fit, block bootstrap, fit-window sensitivity | `correlation_shape`, `fit_correlation`, `moving_block_means`, `plot_correlation_fit`, `plot_energy_levels`, `plot_gap_by_sampler` |
| 8 | Seed spread, run-length scan, burn-in check, pulls | `plot_seed_fit`, `run_length_scan`, `plot_run_length_gap`, `plot_run_length_error` |
| 9 | Deterministic check: the fit recovers the exact lattice gap | — |
| 10 | Write `results/summary.json` | — |

Every function has a docstring that gives its inputs, outputs and conventions.

## Method in brief

* **Measurement.** For every stored path, C(kδτ) = (1/N) Σᵢ xᵢ x_{i+k} (periodic, k = 0…N/2), computed with an FFT.
* **Fit.** Unweighted least squares on τ ≥ 1, with the amplitude profiled out analytically and the gap searched on [0, 10].
* **Errors.**
  * The main error is a circular moving-block bootstrap. It resamples whole lag vectors in blocks of about 10 τ_int within each chain, with the block capped at 1/5 of a chain.
  * As a cross-check that needs no block length, each seed is also fit on its own, and the seed-to-seed spread gives a standard error.
* **τ_int.** Initial positive monotone sequence estimator, with τ_int = ½ + Σ_{t≥1} ρ(t).
* **Switches.** A switch is counted when the path center x̄ crosses the dead zone |x̄| < ½/√α.

## Results (default run: 20 seeds × 500,000 sweeps, seed 10142)

| Sampler | ΔE | 95% bootstrap | Seed mean ± SE | \|x01\| | Switches per 1000 sweeps |
| --- | --- | --- | --- | --- | --- |
| Local sweeps only | 0.1167 | [0.108, 0.127] | 0.1170 ± 0.0077 | 1.356 | 0.01 |
| Local + whole-path shift | 0.1166 | [0.108, 0.127] | 0.1166 ± 0.0038 | 1.359 | 17 |
| Benchmark (eigenstates) | 0.1124 | — | — | 1.351 | — |
| Exact δτ = 0.1 lattice, same fit | 0.1128 | — | — | 1.356 | — |

* The benchmark gap is inside both intervals; the shift arm sits about 1σ high.
* The lattice row accounts for the small |x01| offset from the continuum value: it is a
  discretization and fit-window effect, not sampling error.
* The shift cuts the center's τ_int about 250×, but the correlator's τ_int only about 1.3×.
  C(τ) is unchanged under x → −x and depends on kinks *within* a path, which a uniform shift cannot create or remove.

## Figures

Every figure holds a single plot. Each has a small boxed table of the numbers behind it, drawn by `metrics_box` (§0). The box sits beside the axes, so it never covers data, and any legend sits under it.

The notebook fixes a light theme: black text on white, with the boxes on light grey. Figures look the same in a dark editor theme. Text is at least 11 pt, and the sampler colors appear only on marks, never as text color. Each figure is saved to `results/`:

| File | Plot | Metric box |
| --- | --- | --- |
| `switches.png` | Well switches per 1000 sweeps, one dot per seed, with medians | Median [range] per sampler and the gain from the shift |
| `acceptance.png` | Single-slice and shift acceptance, one dot per seed | Median slice and shift acceptance per sampler |
| `tau_int.png` | τ_int of x̄ and C(β/2), one dot per seed | Median τ_int per sampler and the local / shift ratio |
| `centers_local.png`, `centers_shift.png` | Path-center time series (chain 1, seed 10142), one sampler each, same y-range | Switches, switches per 1000 sweeps, τ_int(x̄), fraction of time in a well, mean x̄ |
| `paths_local.png`, `paths_shift.png` | Five sampled paths (chain 1, seed 10142), one sampler each, same y-range | Slice and shift acceptance, kinks per path, x̄ per path |
| `correlation_fit.png` | C(τ) with the two-state fit and the benchmark curve | ΔE and \|x01\| for fit (with 95% interval), benchmark and lattice; seed mean and its pull |
| `energy_levels.png` | Benchmark E0, E1 next to E0 + fitted ΔE (95% band) | E0, E1, ΔE, fitted ΔE, difference and pull |
| `gap_by_sampler.png` | Pooled-fit ΔE and 95% interval per sampler | Benchmark, whether it is in each interval, pull |
| `seed_fits_gap.png`, `seed_fits_matrix_element.png` | Per-seed fits, pooled fit and seed mean, for ΔE and for \|x01\| | Seed mean ± SE, pulls vs benchmark and lattice, seed SD and its ratio |
| `run_length_gap.png` | Gap (seed mean ± SE) against sweeps used | Gap ± SE at the shortest and full length; benchmark |
| `run_length_error.png` | Standard error of the gap against sweeps used | Log-log slope of the SE (−0.5 expected) |
