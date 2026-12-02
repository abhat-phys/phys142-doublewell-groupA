"""Independent numerical checks for the Part B analysis."""

from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from part_b_analysis import GROUP_NOTEBOOK, benchmark, fit_correlation, group_sampler
from part_b_measurements import measure_path


def main():
    _, potential, _ = group_sampler(GROUP_NOTEBOOK)
    rng = np.random.default_rng(142)
    for n in (7, 8, 159, 160):
        path = rng.normal(size=n)
        center, corr = measure_path(path)
        direct = [np.mean(path * np.roll(path, k)) for k in range(n // 2 + 1)]
        np.testing.assert_allclose(corr, direct, atol=1e-13)
        np.testing.assert_allclose(measure_path(-path)[1], corr, atol=1e-13)
        d = 0.37
        np.testing.assert_allclose(measure_path(path + d)[1], corr + 2*d*center + d*d)

    x = np.linspace(-6, 6, 601)
    dx = x[1] - x[0]
    dtau, n = 0.1, 160
    v = potential(x, 0.4)
    transfer = dx / np.sqrt(2*np.pi*dtau) * np.exp(
        -(x[:, None]-x[None, :])**2/(2*dtau) - dtau*(v[:, None]+v[None, :])/2
    )
    weights, vectors = eigh(transfer, subset_by_index=(len(x)-60, len(x)-1))
    weights = np.maximum(weights, 0) / weights[-1]
    x_squared = (vectors.T @ (x[:, None] * vectors))**2
    lags = np.arange(n//2 + 1)
    curve = np.array([np.einsum("i,ij,j->", weights**(n-k), x_squared, weights**k)
                      / np.sum(weights**n) for k in lags])
    gap_lattice = -np.log(weights[-2]) / dtau
    fit = fit_correlation(dtau*lags[10:], curve[10:], n*dtau)
    assert abs(fit[0] - gap_lattice) < 0.002
    print("Direct circular sum, reflection, and translation checks passed.")
    print("Finite-difference benchmark:", benchmark(potential, 0.4))
    print("Transfer-matrix lattice gap:", gap_lattice)
    print("Fit to transfer-matrix correlation:", fit)


if __name__ == "__main__":
    main()
