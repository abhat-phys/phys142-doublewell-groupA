# Double Well Potential with MCMC — PHYS 142 Final Project, Group A
 
Kush Sachdeva, Peter Dowd, Kabir Arora, Anish Bhat — UC San Diego, Fall 2026
 
We study a quantum particle in the double-well potential
 
    V(x) = α x⁴ − 2 x² + 1/α,    α = 0.4   (units m = ħ = 1)
 
using imaginary-time path-integral Markov chain Monte Carlo, and compare every result with the exact
diagonalization of the Hamiltonian from Assignment 2. The minima are at x = ±1/√α ≈ ±1.58, the barrier
height is 1/α = 2.5, and the tunneling splitting is ΔE = E₁ − E₀ ≈ 0.112.
 
## Repository layout
 
| Path | Part | What it does |
| --- | --- | --- |
| `part_a/` | A | Ground state from the large-β limit, and the effect of the time step δτ |
| `part_b/` | B | ΔE and \|⟨φ₀\|x\|φ₁⟩\| from the correlator C(τ); does a whole-path shift help? (`part_b.ipynb`, `results/`, own README) |
| `problemC.ipynb` | C | Finite temperature: sampled position and energy distributions vs the exact thermal distribution |
| `Extension.ipynb` | Extension | Gaussian whole-path proposals: when and why do they fail? |
 
### Part A — ground state and time step
Each notebook runs local Metropolis on closed paths and measures the thermal energy with the virial
estimator ⟨V + ½ x V′⟩, plus a histogram of sampled positions.
 
- `10.ipynb`, `12.ipynb`, `14.ipynb`, `16.ipynb`, `20.ipynb`: β = 10–20 at δτ = 0.1. The energy approaches
  E₀ = 1.2345 and the position histogram approaches |φ₀(x)|².
- `p01.ipynb`, `p02.ipynb`, `p05.ipynb`, `p1.ipynb`, `p2.ipynb`, `p4.ipynb`, `p8.ipynb`: β = 10 with
  δτ = 0.01, 0.02, 0.05, 0.1, 0.2, 0.4, 0.8. Shows the discretization error growing with δτ.
- `Graph1.pdf`, `Graph2.pdf`: the resulting figures.
 
### Part B — tunneling in imaginary time
`part_b/part_b.ipynb` is one self-contained notebook (theory, sampler, analysis, figures, checks), with its
outputs in `part_b/results/`. It measures C(τ) = ⟨x(0)x(τ)⟩, fits the two-state form for ΔE and
|⟨φ₀|x|φ₁⟩|, and compares local sweeps with local sweeps plus a whole-path shift (20 seeds × 500,000 sweeps).
Result: ΔE = 0.1166 ± 0.0038 (exact 0.1124), |x₀₁| = 1.359 (exact 1.351). The shift speeds up the path
center about 250× but C(τ) only about 1.3×, because C(τ) depends on tunneling kinks within a path, which a
uniform shift cannot create or remove. Settings, run time and a figure guide are in
[`part_b/README.md`](part_b/README.md).
 
### Part C — finite temperature
Compares sampled position densities and energies with the exact thermal distribution
ρ_β(x) = Σₙ e^(−βEₙ)|φₙ(x)|² / Σₙ e^(−βEₙ) for β from 1/ΔE ≈ 8.9 down to 0.1, and checks convergence of
the exact result in the number of eigenstates and grid points.
 
### Extension — Gaussian whole-path proposals
`Extension.ipynb` also holds the group's shared `V`, `sweep` and `seed_numba` functions, which Part B copies.
Each iteration is one local Metropolis sweep plus one proposal of an entire new path, drawn from the
harmonic approximation of a randomly chosen well (sampled exactly with a Cholesky factorization) and
accepted with the Metropolis–Hastings rule, so results stay exact.
 
- Validation: acceptance is exactly 1 for a harmonic target, and energies agree with an exact
  transfer-matrix calculation within 1.5σ.
- Scan: α = 0.35–0.50, β = 1–16, δτ = 0.1, 3 independent runs per point.
- Result: two failure mechanisms. (1) The wells are not exactly harmonic, and this mismatch adds up over
  the time slices of a path, so acceptance decays roughly as e^(−κβ) (κ = 0.11–0.16). (2) Once
  β ≳ 1/ΔE, paths that tunnel between the wells appear, and the Gaussian cannot describe them
  (2 of 1.9 × 10⁵ proposals accepted from such paths).
 
The idea follows A. Bhat, R. Ide and Z. Zhao, "When Independent Gaussian Models Break Down", PAI 2026,
doi:10.5281/zenodo.21056890.
 
## Running the code
 
```bash
pip install numpy scipy matplotlib pandas jupyter numba
jupyter notebook
```
 
Open notebook for any problem and run all cells (Kernel → Restart & Run All). Part B's full run takes about 20 minutes
with numba. Set `QUICK = True` in its settings cell for a 30-second test run (see `part_b/README.md`).
The base random seed used throughout is 10142.
 
## Course
 
UCSD PHYS 142, taught by Professor Javier Duarte. Course materials: https://github.com/jmduarte/phys142
