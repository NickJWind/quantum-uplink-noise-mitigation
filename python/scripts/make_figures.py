"""Regenerate the README figures in docs/figures/.

    python scripts/make_figures.py
"""
from __future__ import annotations

import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import uplink as U  # noqa: E402

OUT = pathlib.Path(__file__).resolve().parents[2] / "docs" / "figures"
NS, KM = 1e-9, 1e3

# Ordinal blue ramp for ordered series, categorical for floors.
RAMP5 = ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0e3d7e"]
RAMP4 = ["#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]
CAT3 = ["#257de0", "#f47230", "#00b894"]
INK, INK2, GRID = "#1a1a1a", "#666666", "#e6e6e6"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": INK2,
    "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2,
    "legend.frameon": False, "figure.dpi": 150, "savefig.bbox": "tight",
    "axes.titleweight": "bold", "axes.titlesize": 11, "axes.titlelocation": "left",
})


def gate_tradeoff():
    """Thesis Fig. 4.1: F and eta vs gate width, h = 500 km, D_G = 1000 km."""
    widths = np.arange(5, 251, 5) * NS
    sigmas = [10, 20, 30, 40]
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.8))
    for s, col in zip(sigmas, RAMP4):
        p = U.Params(sigma_t=s * NS)
        res = [U.evaluate(500 * KM, 1000 * KM, p, gate=(-w / 2, w / 2)) for w in widths]
        a.plot(widths / NS, [r.fidelity for r in res], color=col, label=f"σₜ = {s} ns")
        b.plot(widths / NS, [r.eta * 1e6 for r in res], color=col, label=f"σₜ = {s} ns")
    a.set(xlabel="Gate width (ns)", ylabel="Fidelity F", ylim=(0.5, 1), title="Fidelity falls as the gate widens")
    b.set(xlabel="Gate width (ns)", ylabel="Success probability η (×10⁻⁶)", ylim=(0, None),
          title="…while success probability rises")
    a.legend(loc="upper right")
    fig.savefig(OUT / "gate_tradeoff.png")


def matched_vs_baseline():
    """Thesis Figs. 4.2/4.4/4.5: baseline vs matched filter across LEO altitudes."""
    alts = np.arange(200, 2001, 25) * KM
    dgs = [300, 600, 900, 1200, 1500]
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.2))
    for dg, col in zip(dgs, RAMP5):
        base = [U.evaluate(h, dg * KM) for h in alts]
        mf = [U.evaluate(h, dg * KM, receiver="matched") for h in alts]
        a.plot(alts / KM, [r.fidelity for r in base], color=col, ls="--", lw=1.5)
        a.plot(alts / KM, [r.fidelity for r in mf], color=col, label=f"D_G = {dg} km")
        b.semilogy(alts / KM, [r.eta for r in base], color=col, ls="--", lw=1.5)
        b.semilogy(alts / KM, [r.eta for r in mf], color=col, label=f"D_G = {dg} km")
    for thr in (0.90, 0.95):
        a.axhline(thr, color=INK2, lw=0.8, ls=":")
        a.text(2000, thr + 0.004, f"F = {thr:.2f}", ha="right", va="bottom", color=INK2, fontsize=8)
    a.set(xlabel="Satellite altitude (km)", ylabel="Fidelity F", ylim=(0.25, 1.0),
          title="Matched filter (solid) vs 40 ns gate (dashed)")
    b.set(xlabel="Satellite altitude (km)", ylabel="Success probability η",
          title="Rate is preserved or slightly improved")
    a.legend(loc="lower left", fontsize=8.5)
    fig.savefig(OUT / "matched_vs_baseline.png")


def adaptive_gating():
    """Thesis Fig. 4.3: controller transient for three fidelity floors."""
    floors = [0.90, 0.95, 0.98]
    runs = [U.run_adaptive_gating(200 * KM, 300 * KM, f, n_blocks=20, rng=3) for f in floors]
    blocks = np.arange(1, 21)
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 3.8))
    for h, col in zip(runs, CAT3):
        a.plot(blocks, h.fidelity, color=col, marker="o", ms=4)
        b.plot(blocks, h.eta * 1e4, color=col, marker="o", ms=4)
        for ax, y in ((a, h.fidelity[-1]), (b, h.eta[-1] * 1e4)):
            ax.annotate(f"F_min = {h.f_min:.2f}", (20, y), xytext=(6, 0), textcoords="offset points",
                        va="center", color=INK, fontsize=8.5)
    for ax, y in ((a, runs[0].static_fidelity), (b, runs[0].static_eta * 1e4)):
        ax.axhline(y, color=INK, ls="--", lw=1.2)
        ax.annotate("static 40 ns gate", (12, y), xytext=(0, -12), textcoords="offset points",
                    color=INK2, fontsize=8.5)
    a.set(xlabel="Block", ylabel="Fidelity F", title="Fidelity locks to the chosen floor",
          xlim=(1, 25), xticks=[1, 5, 10, 15, 20])
    b.set(xlabel="Block", ylabel="Success probability η (×10⁻⁴)", xlim=(1, 25), xticks=[1, 5, 10, 15, 20],
          title="…trading success probability to get there")
    fig.savefig(OUT / "adaptive_gating.png")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    gate_tradeoff()
    matched_vs_baseline()
    adaptive_gating()
    print(f"Figures written to {OUT}")
