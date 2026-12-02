"""Slide-sized figures and equation images for the Part B presentation.

Reruns the production analysis (same defaults and seeds as part_b_analysis.py,
~4 min) and writes PNGs to <repo>/results/slides/.
"""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import part_b_analysis as pa

OUT = Path(__file__).resolve().parent.parent / "results" / "slides"
# Use exactly the settings of the production run, so slide numbers match results/.
_SETTINGS = json.loads((OUT.parent / "summary.json").read_text())["settings"]
ALPHA, BETA, DTAU, HIT = (_SETTINGS[k] for k in ("alpha", "beta", "dtau", "hit"))
BURN, SWEEPS, REPS, SEED, THIN, BOOTSTRAP = (
    _SETTINGS[k] for k in ("burn", "sweeps", "reps", "seed", "thin", "bootstrap"))
LOCAL, SHIFT = pa.ARM_STYLE["local_only"]["color"], pa.ARM_STYLE["broad"]["color"]
# Equation colors used in the group's slides
INK, BLUE, RED, GREEN, MAGENTA = "#1B1F27", "#0B3BD6", "#D11A1A", "#178A3A", "#B0177A"
STYLE = {"font.family": "DejaVu Sans", "font.size": 13, "axes.spines.top": False,
         "axes.spines.right": False, "legend.frameon": False}


def equation(name, latex, color=INK, size=22):
    """Render one line of mathtext to a tight transparent PNG."""
    with plt.rc_context({"mathtext.fontset": "stix"}):
        fig = plt.figure(figsize=(0.1, 0.1))
        fig.text(0, 0, f"${latex}$", fontsize=size, color=color)
        fig.savefig(OUT / f"eq_{name}.png", dpi=300, bbox_inches="tight", pad_inches=0.04,
                    transparent=True)
        plt.close(fig)


def equations():
    equation("estimator", r"C(k\,\delta\tau)=\left\langle \frac{1}{N}\sum_{i=0}^{N-1} x_i\,x_{i+k}\right\rangle,"
             r"\quad x_{N}\equiv x_0", BLUE)
    equation("trace", r"C(\tau)=\frac{1}{Z}\,\mathrm{Tr}\left[e^{-(\beta-\tau)\hat H}\,\hat x\,"
             r"e^{-\tau\hat H}\,\hat x\right]")
    equation("insert", r"C(\tau)=\frac{\sum_{n,m}\,e^{-(\beta-\tau)E_n}\,e^{-\tau E_m}\,"
             r"|\langle n|\hat x|m\rangle|^2}{\sum_n e^{-\beta E_n}}")
    equation("parity", r"\langle 0|\hat x|0\rangle=\langle 1|\hat x|1\rangle=0", MAGENTA)
    equation("twostate", r"C(\tau)\approx|x_{01}|^2\,\frac{e^{-\tau\Delta E}+e^{-(\beta-\tau)\Delta E}}"
             r"{1+e^{-\beta\Delta E}}")
    equation("cosh", r"C(\tau)\approx|x_{01}|^2\,\frac{\cosh[\Delta E\,(\tau-\beta/2)]}"
             r"{\cosh(\beta\Delta E/2)}", BLUE, 24)
    equation("shift", r"x_i\to x_i+d:\quad \Delta S_E=\delta\tau\sum_i\left[V(x_i+d)-V(x_i)\right]", BLUE)
    equation("accept", r"d\sim U[-D,D],\quad p_{\rm acc}=\min\left(1,\,e^{-\Delta S_E}\right)", GREEN)
    equation("symmetry", r"C[-x]=C[x],\qquad C[x+d]=C[x]+2d\,\bar x+d^2", RED)
    equation("segment", r"x_i\to -x_i\ \ (i_1\leq i<i_2):\quad \Delta S_E=\frac{2}{\delta\tau}"
             r"\left(x_{i_1-1}\,x_{i_1}+x_{i_2-1}\,x_{i_2}\right)", MAGENTA)
    equation("neff", r"N_{\rm eff}\approx\frac{n_{\rm sweeps}}{2\,\tau_{\rm int}}", GREEN)


def fig_paths(results):
    with plt.rc_context(STYLE):
        fig, ax = plt.subplots(figsize=(5, 3.4), layout="constrained")
        snapshots = results["broad"][0][0]["snapshots"]
        picks = list(snapshots.items())[1:4]
        a = 1 / np.sqrt(ALPHA)
        for value in (a, -a):
            ax.axhline(value, color="0.6", ls=":", lw=1)
        for color, (sweep, path) in zip(("#3B6FB6", "#D9822B", "#5E9E5A"), picks):
            ax.plot(np.linspace(0, BETA, len(path) + 1), np.r_[path, path[0]], lw=1.1,
                    color=color, label=f"sweep {sweep:,}")
        ax.text(-0.3, a, "+a", ha="right", va="center", color="0.4")
        ax.text(-0.3, -a, "−a", ha="right", va="center", color="0.4")
        ax.set(xlabel="Imaginary time τ", ylabel="Position x(τ)", xlim=(0, BETA))
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), fontsize=10, ncol=3,
                  handlelength=1.2, columnspacing=1.0)
        fig.savefig(OUT / "paths.png", dpi=200)
        plt.close(fig)


def fig_two_state(reference):
    """Sketch of the two cosh terms: excited state on either arc."""
    gap, amp = reference["gap"], reference["matrix_element"] ** 2
    tau = np.linspace(0, BETA, 400)
    norm = 1 + np.exp(-gap * BETA)
    left = amp * np.exp(-gap * tau) / norm
    right = amp * np.exp(-gap * (BETA - tau)) / norm
    with plt.rc_context(STYLE):
        fig, ax = plt.subplots(figsize=(4.6, 3.2), layout="constrained")
        ax.fill_between(tau, 0, left, color=BLUE, alpha=0.12)
        ax.fill_between(tau, 0, right, color=RED, alpha=0.12)
        ax.plot(tau, left, color=BLUE, lw=1.4, label=r"$e^{-\tau\Delta E}$  (φ₁ on [0, τ])")
        ax.plot(tau, right, color=RED, lw=1.4, label=r"$e^{-(\beta-\tau)\Delta E}$  (φ₁ on [τ, β])")
        ax.plot(tau, left + right, color=INK, lw=2.2, label="C(τ), sum")
        ax.axvspan(0, 1, color="0.9", zorder=0)
        ax.axvspan(BETA - 1, BETA, color="0.9", zorder=0)
        ax.axvline(BETA / 2, color="0.5", ls="--", lw=0.8)
        ax.set(xlabel="Imaginary time τ", ylabel="C(τ)", xlim=(0, BETA), ylim=(0, 2.1))
        ax.legend(fontsize=10, loc="upper center")
        fig.savefig(OUT / "two_state.png", dpi=200)
        plt.close(fig)


def fig_fit(results, reference):
    _, summary, tau, mean, error = results["broad"]
    fit = summary["fit"]
    dense = np.linspace(fit["tau_min"], tau[-1], 200)
    with plt.rc_context(STYLE):
        fig, ax = plt.subplots(figsize=(5, 3.4), layout="constrained")
        ax.axvspan(0, fit["tau_min"], color="0.92", zorder=0)
        ax.errorbar(tau, mean, yerr=error, fmt="o", ms=2.5, color=SHIFT, elinewidth=0.8,
                    label="PIMC (± 1 SE)")
        ax.plot(dense, fit["matrix_element"] ** 2 * pa.correlation_shape(dense, BETA, fit["gap"]),
                color=INK, lw=1.8, label="two-state fit, τ ≥ 1")
        ax.plot(dense, reference["matrix_element"] ** 2
                * pa.correlation_shape(dense, BETA, reference["gap"]),
                color=INK, ls="--", lw=1, label="Assignment 2 eigenstates")
        ax.set(xlabel="Imaginary time τ", ylabel="C(τ)", xlim=(0, BETA / 2))
        ax.legend(fontsize=11)
        fig.savefig(OUT / "fit.png", dpi=200)
        plt.close(fig)


def fig_gap_seeds(results, reference):
    labels = {"local_only": "local only", "broad": "local + shift"}
    with plt.rc_context(STYLE):
        fig, ax = plt.subplots(figsize=(4.6, 2.3), layout="constrained")
        for row, name in enumerate(("local_only", "broad")):
            summary = results[name][1]
            color = pa.ARM_STYLE[name]["color"]
            gaps = np.array(summary["seed_fits"]["gaps"])
            ax.scatter(gaps, np.full(len(gaps), row + 0.18), s=16, color=color, alpha=0.6,
                       edgecolor="none")
            se = summary["seed_fits"]["gap_standard_error"]
            ax.errorbar(summary["fit"]["gap"], row - 0.12, xerr=se, fmt="o", color=color,
                        ms=7, capsize=4, lw=2)
        ax.axvline(reference["gap"], color=INK, ls="--", lw=1)
        ax.text(reference["gap"], 1.55, "Assignment 2", ha="center", fontsize=10)
        ax.set(xticks=[0.08, 0.12, 0.16, 0.20], yticks=[0, 1],
               yticklabels=[labels["local_only"], labels["broad"]],
               ylim=(-0.5, 1.75), xlabel="ΔE   (dots: single seeds; bar: ± 1 SE)")
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
        fig.savefig(OUT / "gap_seeds.png", dpi=200)
        plt.close(fig)


def fig_centers(results, threshold, window=60000):
    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(2, 1, figsize=(5.2, 3.6), sharex=True, sharey=True,
                                 layout="constrained")
        for ax, name, title in zip(axes, ("local_only", "broad"),
                                   ("local sweeps only", "local + whole-path shift")):
            center = results[name][0][0]["center"][:window]
            ax.axhspan(threshold, 2, color="0.93", zorder=0)
            ax.axhspan(-2, -threshold, color="0.93", zorder=0)
            ax.plot(np.arange(1, len(center) + 1) / 1000, center, lw=0.35,
                    color=pa.ARM_STYLE[name]["color"])
            rate = np.median([m["switches_per_1000"] for m in results[name][1]["mixing"]])
            ax.set_title(f"{title}: {rate:.2g} switches / 1000 sweeps", loc="left", fontsize=11)
            ax.set(ylim=(-2, 2), ylabel="x̄")
        axes[-1].set_xlabel("Sweep (thousands), first 60k of seed 1")
        fig.savefig(OUT / "centers.png", dpi=200)
        plt.close(fig)


def fig_tau(results):
    rows = (("center_tau_int", "path center x̄"), ("midpoint_tau_int", "C(β/2)"))
    with plt.rc_context(STYLE):
        fig, ax = plt.subplots(figsize=(4.4, 2.5), layout="constrained")
        for col, (key, label) in enumerate(rows):
            for offset, name in ((-0.17, "local_only"), (0.17, "broad")):
                values = [m[key] for m in results[name][1]["mixing"]]
                ax.bar(col + offset, np.median(values), width=0.32,
                       color=pa.ARM_STYLE[name]["color"],
                       label=("local only" if name == "local_only" else "local + shift")
                       if col == 0 else None)
                ax.text(col + offset, np.median(values) * 1.15, f"{np.median(values):,.0f}",
                        ha="center", fontsize=10)
        ax.set(yscale="log", ylim=(30, 2e5), xticks=[0, 1],
               xticklabels=[label for _, label in rows], ylabel="τ_int (sweeps, median)")
        ax.legend(fontsize=10, loc="upper right")
        fig.savefig(OUT / "tau_int.png", dpi=200)
        plt.close(fig)


def fig_run_length(results, reference):
    scan = pa.run_length_scan(results, BETA)
    with plt.rc_context(STYLE):
        fig, ax = plt.subplots(figsize=(5, 3.3), layout="constrained")
        for offset, name in ((0.96, "local_only"), (1.04, "broad")):
            sweeps, gaps, errors = map(np.array, zip(*scan[name]))
            ax.errorbar(sweeps * offset, gaps, yerr=errors, fmt="o-", capsize=3,
                        color=pa.ARM_STYLE[name]["color"],
                        label="local only" if name == "local_only" else "local + shift")
        ax.axhline(reference["gap"], color=INK, ls="--", lw=1, label="Assignment 2")
        ax.set(xscale="log", xlabel="Sweeps used per seed (20 seeds)",
               ylabel="ΔE  (seed mean ± SE)")
        ax.legend(fontsize=10)
        fig.savefig(OUT / "run_length.png", dpi=200)
        plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    equations()
    sweep, potential, seed_local = pa.group_sampler(pa.GROUP_NOTEBOOK)
    reference = pa.benchmark(potential, ALPHA)
    fig_two_state(reference)
    n_slices = round(BETA / DTAU)
    by_arm = pa.simulate(sweep, potential, seed_local, alpha=ALPHA, beta=BETA,
                         n_slices=n_slices, hit=HIT, burn=BURN, sweeps=SWEEPS, reps=REPS,
                         seed=SEED, thin=THIN)
    threshold = 0.5 / np.sqrt(ALPHA)
    rng = np.random.default_rng(SEED)
    results = {name: (runs, *pa.analyze(runs, BETA, BETA / n_slices, threshold, BOOTSTRAP, rng))
               for name, runs in by_arm.items()}
    fig_paths(results)
    fig_fit(results, reference)
    fig_gap_seeds(results, reference)
    fig_centers(results, threshold)
    fig_tau(results)
    fig_run_length(results, reference)
    pa.print_summary({"benchmark": reference,
                      "arms": {name: r[1] for name, r in results.items()}})


if __name__ == "__main__":
    main()
