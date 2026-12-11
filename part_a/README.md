# PHYS 142 Double-Well Project — Part A

Part A uses path-integral Monte Carlo to estimate the mean energy of a particle in the quartic double-well potential $V(x)=0.4x^4-2x^2+2.5$. The code uses Metropolis updates to sample periodic imaginary-time paths, evaluates the virial energy estimator, and averages the energy after burn-in. It uses block averaging to estimate the statistical uncertainty because successive Monte Carlo sweeps are correlated.

## Files in the ZIP

The archive contains 13 Jupyter notebook PDF exports with Python code, printed results, and plots. Each file records one run. The tables list the parameters in the exported code.

### Inverse-temperature scan

These runs vary the inverse temperature $\beta$ at fixed imaginary-time step $\Delta\tau=0.1$.

| PDF | $\beta$ | Sweeps | Burn-in |
| --- | ---: | ---: | ---: |
| `10.ipynb (16) - JupyterLab.pdf` | 10 | 240,000 | 20,000 |
| `12.pdf` | 12 | 240,000 | 20,000 |
| `14.pdf` | 14 | 200,000 | 20,000 |
| `16.pdf` | 16 | 200,000 | 20,000 |
| `20 (2).pdf` | 20 | 200,000 | 20,000 |

### Imaginary-time step scan

These runs vary $\Delta\tau$ at fixed $\beta=10$ to check how the time discretization affects the energy estimate.

| PDF | $\Delta\tau$ | Sweeps | Burn-in |
| --- | ---: | ---: | ---: |
| `p01.pdf` | 0.010 | 100,000 | 40,000 |
| `p02.pdf` | 0.020 | 100,000 | 40,000 |
| `p025.pdf` | 0.025 | 50,000 | 20,000 |
| `p05.pdf` | 0.050 | 50,000 | 5,000 |
| `p1.pdf` | 0.100 | 50,000 | 5,000 |
| `p2.pdf` | 0.200 | 100,000 | 5,000 |
| `p4.pdf` | 0.400 | 50,000 | 5,000 |
| `p8.pdf` | 0.800 | 50,000 | 5,000 |

The two runs at $\beta=10$ and $\Delta\tau=0.1$ use different sweep and burn-in counts. The exports for `p01.pdf` and `p02.pdf` show the same final energy and uncertainty despite different time steps in the code. Rerun those two cases before using their printed results as separate data points.

## View or rerun

1. Extract the ZIP and open the PDF for the parameter setting you want. The $\beta=10$ export in the inverse-temperature table is a good starting point for reviewing the full calculation.
2. To rerun a case, copy its Python cells into a Jupyter notebook, check the indentation and any lines wrapped by the PDF, and run the cells from top to bottom. The archive provides the code as PDF exports, so this step requires recreating the executable notebook.
3. Use Python 3 with NumPy and Matplotlib. If either package is missing, install both with `python -m pip install numpy matplotlib`.
