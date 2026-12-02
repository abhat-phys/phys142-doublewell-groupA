"""Per-path measurements for the double-well imaginary-time correlator."""

import numpy as np


def measure_path(path):
    """Return the path center and circular correlation at lags 0 through N//2."""
    positions = np.asarray(path, dtype=float)
    if positions.ndim != 1 or positions.size < 2:
        raise ValueError("Expected a one-dimensional path with at least two slices.")
    if not np.isfinite(positions).all():
        raise ValueError("Path positions must be finite.")

    n_slices = positions.size
    spectrum = np.fft.rfft(positions)
    circular_products = np.fft.irfft(np.abs(spectrum) ** 2, n=n_slices)
    correlation = circular_products[: n_slices // 2 + 1] / n_slices
    return positions.mean(), correlation
