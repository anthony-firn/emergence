"""Figure for analysis/percolation.md from the study's JSON output.

    python3 analysis/percolation_plots.py square.json networks.json out.png

square.json and networks.json come from
`cargo run --release -p statmech --example percolation_study -- square 4 square.json`
(and `networks`). Needs matplotlib.
"""
import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

BLUE_RAMP = ["#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#0f4a96"]  # sequential, light to dark
BLUE, ORANGE, INK, MUTED, RULE = "#257de0", "#f47230", "#191919", "#666666", "#e2e2e2"


def style(ax):
    ax.grid(True, color=RULE, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#b3b3b3")
    ax.tick_params(colors=MUTED, labelsize=9)


def main(square_path, networks_path, out):
    sq = json.load(open(square_path))
    nw = json.load(open(networks_path))
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), dpi=110)

    # (a) wrapping probability curves cross at p_c = 1/2 at height R_h.
    ax = axes[0]
    for i, (L, curve) in enumerate(zip(sq["square_bond_sizes"], sq["square_bond_curves"])):
        ax.plot(sq["square_bond_grid"], curve, color=BLUE_RAMP[i], linewidth=2, label=f"L = {int(L)}")
    ax.axvline(0.5, color=INK, linewidth=1, linestyle=(0, (2, 3)))
    ax.axhline(0.521058290, color=MUTED, linewidth=1, linestyle=(0, (5, 4)))
    ax.text(0.5015, 0.06, "exact p_c = 1/2", color=INK, fontsize=9)
    ax.text(0.443, 0.545, "R_h = 0.5211 (universal)", color=MUTED, fontsize=9)
    ax.set_xlim(0.44, 0.56)
    ax.set_xlabel("bond occupation p", color=MUTED)
    ax.set_ylabel("probability a cluster wraps the torus", color=MUTED)
    ax.set_title("Square lattice, bonds: curves for 5 sizes", fontsize=11, loc="left")
    ax.legend(frameon=False, fontsize=9, loc="lower right")
    style(ax)

    # (b) finite-size extrapolation, bond and site, as p_L - p_c against L
    # (log axis), with the fitted p_c + a L^-11/4 and its limit at the right.
    ax = axes[1]
    inf_x = 1600.0
    for kind, pc, color, name, nudge in (("bond", 0.5, BLUE, "bond", 0.97), ("site", 0.59274605079210, ORANGE, "site", 1.03)):
        Ls = sq[f"square_{kind}_sizes"]
        y = [(p - pc) * 1e5 for p in sq[f"square_{kind}_pL"]]
        e = [s * 1e5 for s in sq[f"square_{kind}_se"]]
        fit = sq[f"square_{kind}_fit"]
        ax.errorbar([L * nudge for L in Ls], y, yerr=e, fmt="o", color=color, markersize=6, capsize=3, linewidth=1.5,
                    label=f"{name}: p_L, L = 32..512")
        xs = [28 * 1.05 ** i for i in range(80) if 28 * 1.05 ** i < 1100]
        ax.plot(xs, [((fit[0] - pc) + fit[1] * L ** -2.75) * 1e5 for L in xs], color=color, linewidth=1.5, alpha=0.8)
        ax.errorbar([inf_x * nudge], [(fit[0] - pc) * 1e5], yerr=[fit[2] * 1e5], fmt="D", color=color, markersize=7, capsize=4,
                    markeredgecolor="white", label=f"{name}: L -> infinity, {(fit[0] - pc) * 1e5:+.1f} +- {fit[2] * 1e5:.1f}")
    ax.axhline(0, color=INK, linewidth=1, linestyle=(0, (2, 3)))
    ax.text(34, -1.6, "exact / published p_c", color=INK, fontsize=9)
    ax.set_xscale("log", base=2)
    ticks = [32, 64, 128, 256, 512, inf_x]
    ax.set_xticks(ticks)
    ax.set_xticklabels(["32", "64", "128", "256", "512", "inf"])
    ax.minorticks_off()
    ax.set_xlim(26, 2000)
    ax.set_xlabel("lattice size L  (fit p_c + a L^(-11/4))", color=MUTED)
    ax.set_ylabel("p_L - p_c   (units of 1e-5)", color=MUTED)
    ax.set_title("Extrapolation to the infinite lattice", fontsize=11, loc="left")
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    style(ax)

    # (c) Random networks: crossings of S1 / N^(2/3), relative to the exact
    # threshold (c = 1 for Erdos-Renyi, p = 1/2 for random 3-regular).
    ax = axes[2]
    for key, xc, color, name in (("erdos_renyi", 1.0, ORANGE, "Erdos-Renyi (c* - 1)"), ("random", 0.5, BLUE, "random 3-regular (p*/0.5 - 1)")):
        N = nw[f"{key}_cross_N"]
        x = [n ** (-2 / 3) for n in N]
        y = [100 * (v / xc - 1) for v in nw[f"{key}_cross"]]
        e = [100 * s / xc for s in nw[f"{key}_cross_se"]]
        fit = nw[f"{key}_cross_fit"]
        ax.errorbar(x, y, yerr=e, fmt="o", color=color, markersize=6, capsize=3, linewidth=1.5, label=name)
        xs = [0, max(x) * 1.05]
        ax.plot(xs, [100 * ((fit[0] + fit[1] * t) / xc - 1) for t in xs], color=color, linewidth=1.5, alpha=0.8)
        ax.errorbar([0], [100 * (fit[0] / xc - 1)], yerr=[100 * fit[2] / xc], fmt="D", color=color, markersize=7, capsize=4,
                    markeredgecolor="white", label=f"  extrapolated: {100 * (fit[0] / xc - 1):+.2f} +- {100 * fit[2] / xc:.2f} %")
    ax.axhline(0, color=INK, linewidth=1, linestyle=(0, (2, 3)))
    ax.set_xlabel("N^(-2/3) of the smaller graph  (infinite network at 0)", color=MUTED)
    ax.set_ylabel("threshold estimate minus exact  (%)", color=MUTED)
    ax.set_title("Random networks: where they connect", fontsize=11, loc="left")
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    style(ax)

    fig.tight_layout()
    fig.savefig(out, dpi=110, facecolor="white")


if __name__ == "__main__":
    main(*sys.argv[1:4])
