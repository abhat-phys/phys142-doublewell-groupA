"""Matched comparison of local sweeps with and without a whole-path shift."""

import numpy as np

from part_b_measurements import measure_path


def run_pilot(sweep, potential, *, beta, n_slices, hit, burn, sweeps, seed, alpha=0.4,
              thin=1):
    """Return sweep-ordered measurements for two matched update schedules.

    ``local_only``: one local Metropolis sweep (N single-slice proposals) per iteration.
    ``broad``: the same sweep, then one whole-path shift x_i -> x_i + d with
    d ~ Uniform[-D, D], D = 2/sqrt(alpha) the separation of the two minima.

    Pass the group's sweep(x, h, dtau, alpha) and V(x, alpha) functions.
    Seed the local sweep RNG before calling if reproducibility is needed.
    Both schedules start from a flat path at the right minimum.
    The path center is recorded every sweep; the lag vector every `thin` sweeps.
    """
    separation = 2 / np.sqrt(alpha)
    dtau = beta / n_slices
    rng = np.random.default_rng(seed)
    proposals = {
        "local_only": None,
        "broad": lambda: rng.uniform(-separation, separation),
    }
    results = {}
    for name, propose in proposals.items():
        path = np.full(n_slices, separation / 2)
        centers = np.empty(sweeps)
        correlations = np.empty((-(-sweeps // thin), n_slices // 2 + 1))
        snapshots = {}
        snapshot_indices = set(np.linspace(0, sweeps - 1, min(5, sweeps), dtype=int))
        slice_accepts = shift_accepts = 0
        for index in range(-burn, sweeps):
            accepted_slices = sweep(path, hit, dtau, alpha)
            accepted_shift = False
            if propose is not None:
                candidate = path + propose()
                # Neighbor differences are unchanged, so only the potential term moves.
                delta_action = dtau * np.sum(
                    potential(candidate, alpha) - potential(path, alpha)
                )
                # Exponential(1) >= dS  <=>  u < exp(-dS): Metropolis for a symmetric proposal.
                accepted_shift = rng.exponential() >= delta_action
                if accepted_shift:
                    path[:] = candidate
            if index >= 0:
                slice_accepts += accepted_slices
                shift_accepts += accepted_shift
                if index % thin == 0:
                    centers[index], correlations[index // thin] = measure_path(path)
                else:
                    centers[index] = path.mean()
                if index in snapshot_indices:
                    snapshots[index + 1] = path.copy()
        results[name] = {
            "center": centers,
            "correlation": correlations,
            "snapshots": snapshots,
            "thin": thin,
            "slice_acceptance": slice_accepts / (sweeps * n_slices),
            "shift_acceptance": None if propose is None else shift_accepts / sweeps,
        }
    return results
