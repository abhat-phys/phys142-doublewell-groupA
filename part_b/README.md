# Double Well — Part B: tunneling in imaginary time

PHYS 142 final project, Problem B. This code measures the imaginary-time position correlator
C(τ) = ⟨x(0) x(τ)⟩ by path-integral Monte Carlo, fits the two-state form

    C(τ) ≈ |⟨φ0|x|φ1⟩|² cosh[ΔE(τ − β/2)] / cosh(βΔE/2)

for ΔE and |⟨φ0|x|φ1⟩|, and compares them with the finite-difference eigenstates (Assignment 2).
It also asks whether a whole-path shift x_i → x_i + d helps the chain move between wells.

## Layout

| Path | What it is |
| --- | --- |
| `code/part_b.ipynb` | **Start here.** Readable walkthrough: derivation, code for each step, figures, answers to the handout questions. |
| `code/part_b_analysis.py` | CLI: runs the samplers, fits, bootstrap, writes `results/`. |
| `code/part_b_pilot.py` | The two matched samplers: local sweeps only, and local sweeps + whole-path shift. |
| `code/part_b_measurements.py` | Path center and periodic correlation C(k δτ) for one path (FFT). |
| `code/verify_part_b.py` | Deterministic checks (direct sum, reflection, translation, transfer-matrix fit). |
| `../double_well_extension.ipynb` | Group notebook at the repo root; only its `V`, `sweep` and `seed_numba` are loaded (the notebook is not run). |
| `code/slide_figures.py` | Slide-sized figures and equation images for the presentation (`results/slides/`). |
| `results/` | `summary.json` and figures from the default run. |
| `slides/` | Draft of the group deck with the Part B slides inserted after Peter's divider. |

## Run

```bash
pip install -r requirements.txt
cd code
python verify_part_b.py      # ~3 s
python part_b_analysis.py    # ~4 min with numba; writes ../results
jupyter notebook part_b.ipynb
```

Defaults: α = 0.4, β = 16, δτ = 0.1 (N = 160), hit size h = 0.6, 20 independent seeds, each with
20,000 burn-in and 500,000 production sweeps (lag vector stored every 25 sweeps), seed 10142,
400 bootstrap resamples, fit window τ ≥ 1. Shift proposal d ~ Uniform[−2/√α, 2/√α].
See `python part_b_analysis.py --help`.

## Results (default run: 20 seeds × 500,000 sweeps)

| Sampler | ΔE | 95% bootstrap | Seed mean ± SE | \|x01\| | Switches per 1000 sweeps |
| --- | --- | --- | --- | --- | --- |
| Local sweeps only | 0.1167 | [0.108, 0.127] | 0.1170 ± 0.0077 | 1.356 | 0.01 |
| Local + whole-path shift | 0.1166 | [0.108, 0.127] | 0.1166 ± 0.0038 | 1.359 | 17 |
| Benchmark (eigenstates) | 0.1124 | — | — | 1.351 | — |

The benchmark gap is inside both intervals (shift arm about 1σ high). The fit applied to the exact δτ = 0.1
lattice correlator gives ΔE = 0.1128 and |x01| = 1.3563, which accounts for the small |x01| offset.
The shift cuts the center's τ_int about 250× but the correlator's only about 1.3×.

Figures in `results/`: `correlation.png`, `seed_fits.png`, `run_length.png`, `mixing.png`, `tau_int.png`,
`centers.png`, `paths.png`. Earlier runs for comparison: `results/pilot_3x20k/` (3 × 20,000 sweeps)
and `results/run_10x200k/summary.json`.
