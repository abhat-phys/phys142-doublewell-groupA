"""Run the double-well Part B analysis from the group notebook's sampler.

Compares local Metropolis sweeps with and without a whole-path shift, fits the
two-state form of the imaginary-time position correlator, and writes
summary.json plus figures to the output folder (default: <repo>/results).
"""

import argparse
import ast
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh

from part_b_pilot import run_pilot

GAP_UPPER = 10.0
FIT_CUTOFFS = (0.5, 1.0, 2.0, 3.0)
PRIMARY_CUTOFF = 1.0
ARM_STYLE = {
    "local_only": {"label": "Local sweeps only", "color": "#3B6FB6"},
    "broad": {"label": "Local + whole-path shift", "color": "#D9822B"},
}
BENCHMARK_COLOR = "#2E2E2E"
# The group notebook lives at the group repo's root; a copy next to this file also works.
_HERE = Path(__file__).resolve().parent
GROUP_NOTEBOOK = next((p for p in (_HERE / "double_well_extension.ipynb",
                                   _HERE.parent.parent / "double_well_extension.ipynb")
                       if p.exists()), _HERE / "double_well_extension.ipynb")


def group_sampler(notebook):
    """Load only V, sweep and seed_numba from the group notebook, without running it."""
    try:
        from numba import njit
    except ImportError:
        def njit(function):
            return function

    names = {"V", "sweep", "seed_numba"}
    definitions = []
    for cell in json.loads(Path(notebook).read_text())["cells"]:
        if cell["cell_type"] == "code":
            tree = ast.parse("".join(cell["source"]))
            definitions.extend(node for node in tree.body
                               if isinstance(node, ast.FunctionDef) and node.name in names)
    namespace = {"njit": njit, "np": np}
    exec(compile(ast.Module(body=definitions, type_ignores=[]),
                 str(notebook), "exec"), namespace)
    return namespace["sweep"], namespace["V"], namespace["seed_numba"]


def benchmark(potential, alpha):
    """Finite-difference eigenstates on the group notebook's grid (Assignment 2 benchmark).

    Returns E0, E1, the gap E1 - E0 and |<phi_0|x|phi_1>|.
    """
    x = np.linspace(-6, 6, 1201)
    dx = x[1] - x[0]
    off = np.full(x.size - 1, -0.5 / dx**2)
    hamiltonian = diags([off, dx**-2 + potential(x, alpha), off], [-1, 0, 1],
                        format="csc")
    # V >= 0, so every eigenvalue is positive and the two nearest sigma = 0 are E0, E1.
    energies, states = eigsh(hamiltonian, k=2, sigma=0, which="LM")
    order = np.argsort(energies)
    energies = energies[order]
    ground, excited = states[:, order].T
    return {"E0": float(energies[0]), "E1": float(energies[1]),
            "gap": float(energies[1] - energies[0]),
            "matrix_element": float(abs(ground @ (x * excited)))}


def tau_int(values):
    """Integrated autocorrelation time in sweeps (initial positive monotone sequence).

    Convention: tau_int = 1/2 + sum_{t>=1} rho(t), so independent samples give 1/2
    and the variance of the mean is 2 tau_int var / n.
    """
    centered = values - np.mean(values)
    size = centered.size
    spectrum = np.fft.rfft(centered, n=2 * size)
    covariance = np.fft.irfft(abs(spectrum)**2, n=2 * size)[:size]
    if covariance[0] <= 0:
        return None
    rho = covariance / covariance[0]
    n_pairs = size // 2
    pairs = rho[:2*n_pairs:2] + rho[1:2*n_pairs:2]
    nonpositive = np.flatnonzero(pairs <= 0)
    if nonpositive.size:
        pairs = pairs[:nonpositive[0]]
    return float(max(0.5, np.minimum.accumulate(pairs).sum() - 0.5))


def correlation_shape(tau, beta, gap):
    """cosh[gap (tau - beta/2)] / cosh(beta gap / 2) in a numerically stable form."""
    return (np.exp(-gap * tau) + np.exp(-gap * (beta - tau))) / (
        1 + np.exp(-gap * beta)
    )


def fit_correlation(tau, values, beta):
    """Unweighted least-squares fit of |x01|^2 * shape; returns (gap, |x01|).

    The amplitude is profiled out analytically (clipped at zero) and the gap is
    searched on [0, GAP_UPPER]; the endpoints are also checked.
    """
    def profile(gap):
        shape = correlation_shape(tau, beta, gap)
        amplitude = max(0, np.dot(shape, values) / np.dot(shape, shape))
        residual = values - amplitude * shape
        return np.dot(residual, residual), amplitude

    result = minimize_scalar(lambda gap: profile(gap)[0], bounds=(0, GAP_UPPER),
                             method="bounded")
    gap = min((0.0, float(result.x), GAP_UPPER), key=lambda value: profile(value)[0])
    return gap, float(np.sqrt(profile(gap)[1]))


def moving_block_means(chains, block_length, replicates, rng):
    """Circular moving-block bootstrap of the pooled mean lag vector.

    Whole lag vectors are resampled together (keeping lag-lag correlations), in
    blocks within each independent chain (keeping sweep-sweep correlations).
    """
    bootstrap = np.zeros((replicates, chains[0].shape[1]))
    total_sweeps = 0
    for chain in chains:
        n = len(chain)
        prefix = np.vstack((np.zeros(chain.shape[1]), np.cumsum(
            np.concatenate((chain, chain[:block_length])), axis=0
        )))
        for offset in range(0, n, block_length):
            width = min(block_length, n - offset)
            starts = rng.integers(n, size=replicates)
            bootstrap += prefix[starts + width] - prefix[starts]
        total_sweeps += n
    return bootstrap / total_sweeps


def count_switches(center, threshold):
    """Count well changes of the path center, with a dead zone |center| < threshold."""
    labels = np.sign(center[np.abs(center) >= threshold])
    return int(np.count_nonzero(np.diff(labels)))


def simulate(sweep, potential, seed_local, *, alpha, beta, n_slices, hit, burn,
             sweeps, reps, seed, thin=1, verbose=True):
    """Run `reps` independent replicates (seeds seed, seed+1, ...); return {arm: [run, ...]}."""
    by_arm = {}
    for rep in range(reps):
        rep_seed = seed + rep
        seed_local(rep_seed)
        runs = run_pilot(sweep, potential, beta=beta, n_slices=n_slices, hit=hit,
                         burn=burn, sweeps=sweeps, seed=rep_seed, alpha=alpha, thin=thin)
        for name, run in runs.items():
            by_arm.setdefault(name, []).append(run)
        if verbose:
            print(f"Completed sampler replicate {rep + 1}/{reps}", flush=True)
    return by_arm


def analyze(runs, beta, dtau, threshold, bootstrap_count, rng):
    """Mixing diagnostics, two-state fits and bootstrap intervals for one arm.

    Returns (summary, tau, mean correlation, bootstrap standard error).
    """
    chains = [r["correlation"] for r in runs]
    thin = runs[0].get("thin", 1)   # sweeps between stored lag vectors
    tau = dtau * np.arange(chains[0].shape[1])
    mean = np.mean([c.mean(axis=0) for c in chains], axis=0)
    cutoffs = [c for c in FIT_CUTOFFS if np.count_nonzero(tau >= c) >= 3]
    if not cutoffs:
        raise ValueError("Increase beta or resolve the fit window with more slices.")
    primary = min(cutoffs, key=lambda cutoff: abs(cutoff - PRIMARY_CUTOFF))

    mixing = []
    correlation_times = []
    for run in runs:
        # tau_int of stored lag vectors, in units of stored samples
        lag_times = [tau_int(run["correlation"][:, k]) for k in range(len(tau))
                     if tau[k] >= min(cutoffs)]
        correlation_times.extend(value for value in lag_times if value is not None)
        switches = count_switches(run["center"], threshold)
        mixing.append({
            "switches": switches,
            "switches_per_1000": 1000 * switches / len(run["center"]),
            "center_tau_int": tau_int(run["center"]),
            "midpoint_tau_int": None if lag_times[-1] is None else thin * lag_times[-1],
            "slice_acceptance": run["slice_acceptance"],
            "shift_acceptance": run["shift_acceptance"],
        })

    # Blocks should be ~10 tau_int long, but at least 5 blocks per chain are kept.
    target_block = max(1, int(np.ceil(10 * max(correlation_times, default=0.5))))
    block_cap = max(1, min(map(len, chains)) // 5)
    block = min(target_block, block_cap)
    samples = moving_block_means(chains, block, bootstrap_count, rng)
    standard_error = samples.std(axis=0, ddof=1)

    sensitivity = []
    for cutoff in cutoffs:
        mask = tau >= cutoff
        gap, matrix_element = fit_correlation(tau[mask], mean[mask], beta)
        sensitivity.append({"tau_min": cutoff, "gap": gap,
                            "matrix_element": matrix_element})

    mask = tau >= primary
    gap, matrix_element = fit_correlation(tau[mask], mean[mask], beta)
    estimates = np.array([fit_correlation(tau[mask], row[mask], beta) for row in samples])
    fit = {
        "tau_min": primary, "gap": gap, "matrix_element": matrix_element,
        "gap_interval_95": np.percentile(estimates[:, 0], [2.5, 97.5]).tolist(),
        "matrix_element_interval_95": np.percentile(estimates[:, 1], [2.5, 97.5]).tolist(),
        "gap_boundary_fraction": float(np.mean(
            (estimates[:, 0] == 0) | (estimates[:, 0] == GAP_UPPER))),
    }
    # Independent check on the bootstrap: fit each seed on its own; the spread
    # between seeds gives a standard error that needs no block-length choice.
    seed_fits = [fit_correlation(tau[mask], chain.mean(axis=0)[mask], beta)
                 for chain in chains]
    seed_gaps = np.array([g for g, _ in seed_fits])
    seed_spread = {
        "gaps": seed_gaps.tolist(),
        "matrix_elements": [m for _, m in seed_fits],
        "gap_mean": float(seed_gaps.mean()),
        "gap_standard_error": (float(seed_gaps.std(ddof=1) / np.sqrt(len(seed_gaps)))
                               if len(seed_gaps) > 1 else None),
    }
    # Burn-in check: pooled fit to the first and second halves of every chain.
    half = min(map(len, chains)) // 2
    halves = {label: fit_correlation(tau[mask], np.mean(
        [c[part].mean(axis=0) for c in chains], axis=0)[mask], beta)[0]
        for label, part in (("first_half_gap", slice(0, half)),
                            ("second_half_gap", slice(half, 2 * half)))}

    summary = {"mixing": mixing, "fit": fit, "fit_window_sensitivity": sensitivity,
               "seed_fits": seed_spread, "burn_in_check": halves,
               "block_sweeps": block * thin, "target_block_sweeps": target_block * thin,
               "block_length_capped": target_block > block_cap}
    return summary, tau, mean, standard_error


# ---------------------------------------------------------------- figures


def _arm_positions(names, center, width=0.18):
    offsets = np.linspace(-width, width, len(names)) if len(names) > 1 else [0.0]
    return {name: center + offset for name, offset in zip(names, offsets)}


def _per_seed(ax, names, center, values_by_arm, jitter=0.0):
    """Plot one dot per seed for each arm at `center`, joining seeds across arms."""
    xs = _arm_positions(names, center)
    present = [n for n in names if values_by_arm.get(n) is not None]
    for name in present:
        values = values_by_arm[name]
        ax.scatter(np.full(len(values), xs[name]) + jitter * np.arange(len(values)),
                   values, s=36, color=ARM_STYLE[name]["color"], zorder=3,
                   edgecolor="white", linewidth=0.6)
    if len(present) == 2:
        a, b = present
        for va, vb in zip(values_by_arm[a], values_by_arm[b]):
            ax.plot([xs[a], xs[b]], [va, vb], color="0.75", lw=0.8, zorder=1)


def _legend_handles(names):
    return [plt.Line2D([], [], marker="o", ls="", color=ARM_STYLE[n]["color"],
                       label=ARM_STYLE[n]["label"]) for n in names]


def plot_mixing(results):
    """Per-seed switch rate and acceptance (slice vs whole-path updates)."""
    names = list(results)
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    switches = {n: [m["switches_per_1000"] for m in results[n][1]["mixing"]] for n in names}
    _per_seed(left, names, 0, switches)
    left.set(xticks=[0], xticklabels=["Center well switches"], xlim=(-0.6, 0.6),
             ylabel="Switches per 1000 sweeps", title="How often the chain changes wells")
    left.grid(axis="y", alpha=0.3)

    slice_rates = {n: [m["slice_acceptance"] for m in results[n][1]["mixing"]] for n in names}
    shift_rates = {n: ([m["shift_acceptance"] for m in results[n][1]["mixing"]]
                       if results[n][1]["mixing"][0]["shift_acceptance"] is not None else None)
                   for n in names}
    _per_seed(right, names, 0, slice_rates)
    _per_seed(right, names, 1, shift_rates)
    right.set(xticks=[0, 1], xticklabels=["Single-slice updates", "Whole-path shift"],
              xlim=(-0.6, 1.6), ylim=(0, 1), ylabel="Acceptance rate",
              title="Proposal acceptance")
    right.grid(axis="y", alpha=0.3)
    right.legend(handles=_legend_handles(names), loc="upper right", fontsize="small")
    return fig


def plot_tau_int(results, sweeps):
    """Per-seed integrated autocorrelation times on a shared log axis."""
    names = list(results)
    fig, ax = plt.subplots(figsize=(7, 4.5), layout="constrained")
    for position, key in enumerate(("center_tau_int", "midpoint_tau_int")):
        _per_seed(ax, names, position,
                  {n: [m[key] for m in results[n][1]["mixing"]] for n in names})
    ax.axhline(sweeps, color=BENCHMARK_COLOR, ls="--", lw=1)
    ax.text(1.55, sweeps, "production length", ha="right", va="bottom", fontsize="small")
    ax.axhline(sweeps / 50, color="0.5", ls=":", lw=1)
    ax.text(1.55, sweeps / 50, "length / 50", ha="right", va="bottom", fontsize="small",
            color="0.4")
    ax.set(yscale="log", xticks=[0, 1], xlim=(-0.6, 1.6),
           xticklabels=["Path center  x̄", "Midpoint correlation  C(β/2)"],
           ylabel="τ_int (sweeps)", title="Integrated autocorrelation time per seed")
    ax.grid(axis="y", which="both", alpha=0.3)
    ax.legend(handles=_legend_handles(names), loc="lower left", fontsize="small")
    return fig


def plot_centers(results, threshold, rep=0):
    """Stacked center traces for the same seed, wells shaded beyond the threshold."""
    names = list(results)
    fig, axes = plt.subplots(len(names), 1, figsize=(10, 2.4 * len(names)), sharex=True,
                             sharey=True, layout="constrained", squeeze=False)
    for ax, name in zip(axes[:, 0], names):
        runs, summary = results[name][0], results[name][1]
        center = runs[rep]["center"]
        limit = 1.15 * max(np.abs(center).max(), 2 * threshold)
        ax.axhspan(threshold, limit, color="0.92", zorder=0)
        ax.axhspan(-limit, -threshold, color="0.92", zorder=0)
        ax.plot(np.arange(1, len(center) + 1), center, lw=0.4,
                color=ARM_STYLE[name]["color"])
        ax.set_ylim(-limit, limit)
        ax.set_ylabel("Path center x̄")
        ax.set_title(f"{ARM_STYLE[name]['label']}: "
                     f"{summary['mixing'][rep]['switches']} well switches (seed {rep + 1})",
                     loc="left", fontsize="medium")
    axes[-1, 0].set_xlabel("Production sweep")
    return fig


def plot_correlation(results, reference, beta, show="broad"):
    """Fit panel, energy-level comparison and gap intervals across arms."""
    names = list(results)
    show = show if show in results else names[-1]
    _, summary, tau, mean, error = results[show]
    fit = summary["fit"]
    fig, (ax_fit, ax_lev, ax_gap) = plt.subplots(
        1, 3, figsize=(13, 4.3), layout="constrained", width_ratios=(2.2, 1, 1.3))

    color = ARM_STYLE[show]["color"]
    ax_fit.axvspan(0, fit["tau_min"], color="0.93", zorder=0)
    ax_fit.errorbar(tau, mean, yerr=error, fmt=".", ms=3, color=color, elinewidth=0.6,
                    label="PIMC  ± 1 bootstrap SE")
    dense = np.linspace(fit["tau_min"], tau[-1], 200)
    ax_fit.plot(dense, fit["matrix_element"]**2 * correlation_shape(dense, beta, fit["gap"]),
                color="black", lw=1.5, label=f"Two-state fit, τ ≥ {fit['tau_min']:g}")
    ax_fit.plot(dense, reference["matrix_element"]**2
                * correlation_shape(dense, beta, reference["gap"]),
                color=BENCHMARK_COLOR, ls="--", lw=1, label="Benchmark (eigenstates)")
    ax_fit.text(fit["tau_min"] / 2, 0.02, "excluded:\nhigher states", ha="center",
                va="bottom", fontsize="x-small", color="0.4",
                transform=ax_fit.get_xaxis_transform())
    ax_fit.set(xlabel="Imaginary time τ", ylabel="C(τ) = ⟨x(0) x(τ)⟩",
               title=f"Correlation fit ({ARM_STYLE[show]['label']})")
    ax_fit.legend(fontsize="small")

    e0, e1 = reference["E0"], reference["E1"]
    lo, hi = fit["gap_interval_95"]
    ax_lev.axhspan(e0 + lo, e0 + hi, xmin=0.55, xmax=0.95, color=color, alpha=0.25)
    for level, text in ((e0, "E₀"), (e1, "E₁")):
        ax_lev.hlines(level, 0.05, 0.45, color=BENCHMARK_COLOR, lw=2)
        ax_lev.text(0.0, level, text, ha="right", va="center")
    ax_lev.hlines(e0, 0.55, 0.95, color=BENCHMARK_COLOR, lw=2, ls=":")
    ax_lev.hlines(e0 + fit["gap"], 0.55, 0.95, color=color, lw=2)
    ax_lev.annotate("", xy=(0.5, e1), xytext=(0.5, e0),
                    arrowprops=dict(arrowstyle="<->", color="0.4"))
    ax_lev.text(0.25, e1 + 0.01, "benchmark", ha="center", va="bottom", fontsize="small")
    ax_lev.text(0.75, e0 + hi + 0.01, "E₀ + ΔE fit\n(95% band)", ha="center",
                va="bottom", fontsize="small")
    ax_lev.set(xlim=(-0.1, 1), ylim=(e0 - 0.05, e0 + max(hi, e1 - e0) + 0.08),
               xticks=[], ylabel="Energy", title="Energy levels")
    ax_lev.spines[["top", "right", "bottom"]].set_visible(False)

    for row, name in enumerate(names):
        arm_fit = results[name][1]["fit"]
        lo, hi = arm_fit["gap_interval_95"]
        ax_gap.plot([lo, hi], [row, row], color=ARM_STYLE[name]["color"], lw=3,
                    solid_capstyle="round")
        ax_gap.plot(arm_fit["gap"], row, "o", color="white",
                    markeredgecolor=ARM_STYLE[name]["color"], markersize=8, mew=2)
    ax_gap.axvline(reference["gap"], color=BENCHMARK_COLOR, ls="--", lw=1)
    ax_gap.text(reference["gap"], len(names) - 0.5, f"benchmark\n{reference['gap']:.4f}",
                ha="center", va="bottom", fontsize="small")
    ax_gap.set(yticks=range(len(names)), yticklabels=[ARM_STYLE[n]["label"] for n in names],
               ylim=(-0.6, len(names) + 0.2), xlabel="ΔE (95% bootstrap interval)",
               title="Gap by sampler")
    ax_gap.grid(axis="x", alpha=0.3)
    return fig


def plot_seed_fits(results, reference):
    """Per-seed fits next to the pooled fit, for the gap and the matrix element."""
    names = list(results)
    fig, axes = plt.subplots(1, 2, figsize=(11, 1.6 + 1.3 * len(names)), sharey=True,
                             layout="constrained")
    panels = (("gaps", "gap", "gap_interval_95", "gap", "ΔE"),
              ("matrix_elements", "matrix_element", "matrix_element_interval_95",
               "matrix_element", "|⟨φ₀|x|φ₁⟩|"))
    for ax, (seed_key, fit_key, interval_key, ref_key, label) in zip(axes, panels):
        for row, name in enumerate(names):
            summary = results[name][1]
            color = ARM_STYLE[name]["color"]
            values = np.array(summary["seed_fits"][seed_key])
            spread = np.linspace(-0.12, 0.12, len(values)) if len(values) > 1 else [0]
            ax.scatter(values, row + 0.12 + np.asarray(spread), s=22, color=color,
                       alpha=0.75, edgecolor="white", linewidth=0.5,
                       label="Single seed" if row == 0 else None)
            lo, hi = summary["fit"][interval_key]
            ax.plot([lo, hi], [row - 0.18] * 2, color=color, lw=3, solid_capstyle="round",
                    label="Pooled fit, 95% bootstrap" if row == 0 else None)
            ax.plot(summary["fit"][fit_key], row - 0.18, "o", color="white",
                    markeredgecolor=color, mew=2, ms=7)
            if len(values) > 1:
                ax.errorbar(values.mean(), row - 0.36,
                            xerr=values.std(ddof=1) / np.sqrt(len(values)), fmt="D",
                            color="black", ms=4, capsize=3,
                            label="Seed mean ± SE" if row == 0 else None)
        ax.axvline(reference[ref_key], color=BENCHMARK_COLOR, ls="--", lw=1,
                   label="Benchmark")
        ax.set(xlabel=label)
        ax.grid(axis="x", alpha=0.3)
    axes[0].set(yticks=range(len(names)), ylim=(-0.65, len(names) - 0.6),
                yticklabels=[ARM_STYLE[n]["label"] for n in names])
    axes[0].set_title("Energy gap", loc="left")
    axes[1].set_title("Position matrix element", loc="left")
    neutral = "0.45"
    handles = [
        plt.Line2D([], [], marker="o", ls="", color=neutral, label="Single seed"),
        plt.Line2D([], [], color=neutral, lw=3, marker="o", mfc="white",
                   label="Pooled fit, 95% bootstrap"),
        plt.Line2D([], [], marker="D", color="black", label="Seed mean ± SE"),
        plt.Line2D([], [], color=BENCHMARK_COLOR, ls="--", label="Benchmark"),
    ]
    axes[1].legend(handles=handles, fontsize="small", loc="upper right")
    return fig


def run_length_scan(results, beta, fractions=(0.05, 0.1, 0.25, 0.5, 1.0)):
    """Per-seed gap fits using only the first fraction of each chain.

    Returns {arm: [(sweeps, seed-mean gap, seed standard error), ...]}.
    """
    scan = {}
    for name, (runs, summary, tau, *_rest) in results.items():
        thin = runs[0].get("thin", 1)
        mask = tau >= summary["fit"]["tau_min"]
        stored = min(len(r["correlation"]) for r in runs)
        rows = []
        for fraction in fractions:
            length = max(2, int(round(fraction * stored)))
            gaps = np.array([fit_correlation(tau[mask], r["correlation"][:length].mean(axis=0)[mask],
                                             beta)[0] for r in runs])
            error = gaps.std(ddof=1) / np.sqrt(len(gaps)) if len(gaps) > 1 else np.nan
            rows.append((length * thin, float(gaps.mean()), float(error)))
        scan[name] = rows
    return scan


def plot_run_length(results, reference, beta):
    """Gap estimate and its seed-to-seed error as the chains get longer."""
    scan = run_length_scan(results, beta)
    fig, (ax_gap, ax_err) = plt.subplots(1, 2, figsize=(11, 4), layout="constrained")
    for offset, (name, rows) in zip((0.97, 1.03), scan.items()):
        sweeps, gaps, errors = map(np.array, zip(*rows))
        color = ARM_STYLE[name]["color"]
        ax_gap.errorbar(sweeps * offset, gaps, yerr=errors, fmt="o-", color=color, capsize=3,
                        label=ARM_STYLE[name]["label"])
        ax_err.plot(sweeps, errors, "o-", color=color, label=ARM_STYLE[name]["label"])
    ax_gap.axhline(reference["gap"], color=BENCHMARK_COLOR, ls="--", lw=1, label="Benchmark")
    ax_gap.set(xscale="log", xlabel="Sweeps used per seed", ylabel="ΔE (seed mean ± SE)",
               title="Gap estimate vs run length")
    ax_gap.legend(fontsize="small")
    first = next(iter(scan.values()))
    s0, e0 = first[0][0], first[0][2]
    guide = np.array([s0, first[-1][0]])
    ax_err.plot(guide, e0 * np.sqrt(s0 / guide), color="0.5", ls=":", label="∝ 1/√sweeps")
    ax_err.set(xscale="log", yscale="log", xlabel="Sweeps used per seed",
               ylabel="Standard error of ΔE", title="Error shrinks with run length")
    ax_err.legend(fontsize="small")
    for ax in (ax_gap, ax_err):
        ax.grid(alpha=0.3, which="both")
    return fig


def plot_paths(results, beta, rep=0):
    """A few sampled paths, spread through the production run, for each arm."""
    names = list(results)
    fig, axes = plt.subplots(1, len(names), figsize=(5.5 * len(names), 4), sharey=True,
                             layout="constrained", squeeze=False)
    for ax, name in zip(axes[0], names):
        snapshots = results[name][0][rep]["snapshots"]
        shades = plt.cm.viridis(np.linspace(0, 0.85, len(snapshots)))
        for shade, (sweep, path) in zip(shades, snapshots.items()):
            ax.plot(np.linspace(0, beta, len(path) + 1), np.r_[path, path[0]], lw=0.9,
                    color=shade, label=f"Sweep {sweep}")
        ax.set(xlabel="Imaginary time τ", title=ARM_STYLE[name]["label"])
        ax.legend(fontsize="x-small", loc="lower right")
    axes[0, 0].set_ylabel(f"Position x(τ)  (seed {rep + 1})")
    return fig


def save_figures(results, output, reference, beta, threshold, sweeps):
    figures = {
        "mixing": plot_mixing(results),
        "tau_int": plot_tau_int(results, sweeps),
        "centers": plot_centers(results, threshold),
        "correlation": plot_correlation(results, reference, beta),
        "seed_fits": plot_seed_fits(results, reference),
        "run_length": plot_run_length(results, reference, beta),
        "paths": plot_paths(results, beta),
    }
    for stem, figure in figures.items():
        figure.savefig(output / f"{stem}.png", dpi=160)
        plt.close(figure)


def print_summary(summary):
    ref = summary["benchmark"]
    print(f"Benchmark: gap {ref['gap']:.5f}, |x01| {ref['matrix_element']:.5f}")
    for name, arm in summary["arms"].items():
        fit = arm["fit"]
        lo, hi = fit["gap_interval_95"]
        mlo, mhi = fit["matrix_element_interval_95"]
        switches = ", ".join(str(m["switches"]) for m in arm["mixing"])
        seeds = arm["seed_fits"]
        seed_text = (f"seed mean {seeds['gap_mean']:.4f} ± {seeds['gap_standard_error']:.4f}"
                     if seeds["gap_standard_error"] is not None else "")
        halves = arm["burn_in_check"]
        print(f"{name:>10}: gap {fit['gap']:.4f} [{lo:.4f}, {hi:.4f}]  {seed_text}  "
              f"|x01| {fit['matrix_element']:.4f} [{mlo:.4f}, {mhi:.4f}]\n"
              f"{'':>12}halves {halves['first_half_gap']:.4f} / "
              f"{halves['second_half_gap']:.4f}  switches {switches}  "
              f"block {arm['block_sweeps']}{' (capped)' if arm['block_length_capped'] else ''}")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--beta", type=float, default=16)
    parser.add_argument("--dtau", type=float, default=0.1)
    parser.add_argument("--alpha", type=float, default=0.4)
    parser.add_argument("--hit", type=float, default=0.6)
    parser.add_argument("--burn", type=int, default=20000)
    parser.add_argument("--sweeps", type=int, default=500000)
    parser.add_argument("--reps", type=int, default=20)
    parser.add_argument("--thin", type=int, default=25,
                        help="sweeps between stored lag vectors (center stored every sweep)")
    parser.add_argument("--seed", type=int, default=10142)
    parser.add_argument("--bootstrap", type=int, default=400)
    parser.add_argument("--output", type=Path,
                        default=Path(__file__).resolve().parent.parent / "results")
    args = parser.parse_args()
    if min(args.beta, args.dtau, args.alpha, args.hit) <= 0 or args.burn < 0:
        parser.error("Use positive beta, dtau, alpha and hit, and nonnegative burn.")
    n_slices = round(args.beta / args.dtau)
    if n_slices < 4 or args.reps < 1 or args.bootstrap < 2 or args.thin < 1:
        parser.error("Use at least 4 slices, 1 chain, 2 resamples and thin >= 1.")
    if args.sweeps < 10 * args.thin:
        parser.error("Store at least 10 lag vectors: sweeps >= 10 * thin.")
    dtau = args.beta / n_slices
    if args.beta / 2 - 0.5 < 2 * dtau:
        parser.error("Use at least three sampled lags in the fit window.")

    sweep, potential, seed_local = group_sampler(GROUP_NOTEBOOK)
    reference = benchmark(potential, args.alpha)
    by_arm = simulate(sweep, potential, seed_local, alpha=args.alpha, beta=args.beta,
                      n_slices=n_slices, hit=args.hit, burn=args.burn, sweeps=args.sweeps,
                      reps=args.reps, seed=args.seed, thin=args.thin)

    threshold = 0.5 / np.sqrt(args.alpha)
    rng = np.random.default_rng(args.seed)
    results = {name: (runs, *analyze(runs, args.beta, dtau, threshold, args.bootstrap, rng))
               for name, runs in by_arm.items()}
    args.output.mkdir(parents=True, exist_ok=True)
    settings = {key: value for key, value in vars(args).items() if key != "output"}
    settings.update(dtau=dtau, n_slices=n_slices, switch_threshold=threshold,
                    shift_half_width=2 / np.sqrt(args.alpha))
    summary = {"settings": settings, "benchmark": reference,
               "arms": {name: result[1] for name, result in results.items()}}
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    save_figures(results, args.output, reference, args.beta, threshold, args.sweeps)
    print_summary(summary)


if __name__ == "__main__":
    main()
