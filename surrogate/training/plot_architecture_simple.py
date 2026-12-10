"""Simplified schematic of the incremental kinetics surrogate (one row: inputs -> CNN -> physics update).
    python plot_architecture_simple.py [--width 48] [--depth 6] [--density] [--output figures/increment_architecture_simple]
--density draws the version-3+ density input (rho / rho_ref). Writes <output>.pdf and <output>.png (300 dpi).
The detailed figure is plot_architecture.py.
"""
import argparse
import os

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 10})

C_IN, C_IN_E = "#e8eef7", "#4a6fa5"
C_NN, C_NN_E = "#fdf0e0", "#c97a1e"
C_PHYS, C_PHYS_E = "#e5f3ea", "#2f8a57"
C_OUT, C_OUT_E = "#fbe7e6", "#b8433c"
INK, GREY = "#222222", "#555555"


def box(ax, x, y, w, h, face, edge, text=None, size=10, weight="normal", ty=None):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.0",
                                fc=face, ec=edge, lw=1.3, zorder=2))
    if text:
        ax.text(x + w / 2, ty if ty is not None else y + h / 2, text, ha="center", va="center",
                fontsize=size, weight=weight, color=INK, zorder=3, linespacing=1.4)


def arrow(ax, p, q, color=INK, lw=1.3, ls="-", style="-|>"):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle=style, mutation_scale=11, color=color, lw=lw, ls=ls,
                                 shrinkA=0, shrinkB=0, zorder=4))


def fields(ax, x, y, s, n_maps):
    """Stacked cartoon maps of the cell-average fields, with a coarse grid on the front one."""
    n = 48
    i, j = np.meshgrid(np.linspace(-1, 1, n), np.linspace(-1, 1, n), indexing="ij")
    front = 1 / (1 + np.exp((np.hypot(i + 0.15, j - 0.1) - 0.45) / 0.06))
    maps = [0.15 + 0.85 * front, front, 1 - front, 0.6 + 0.3 * np.sin(2.5 * i) * np.cos(2 * j)]
    cmaps = ["inferno", "Greens", "Blues", "Greys"]
    step = 0.16 * s
    for k in range(n_maps - 1, -1, -1):
        x0, y0 = x + k * step, y + k * step
        ax.imshow(np.clip(maps[k], 0, 1).T, origin="lower", extent=(x0, x0 + s, y0, y0 + s), cmap=cmaps[k],
                  vmin=0, vmax=1, zorder=2 + 0.1 * (4 - k), interpolation="bilinear")
        ax.add_patch(Rectangle((x0, y0), s, s, fill=False, ec=GREY, lw=0.8, zorder=2.05 + 0.1 * (4 - k)))
        if k == 0:
            for g in np.linspace(0, s, 7)[1:-1]:
                ax.plot([x0 + g, x0 + g], [y0, y0 + s], color="white", lw=0.35, alpha=0.7, zorder=2.5)
                ax.plot([x0, x0 + s], [y0 + g, y0 + g], color="white", lw=0.35, alpha=0.7, zorder=2.5)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--width", type=int, default=48)
    p.add_argument("--depth", type=int, default=6)
    p.add_argument("--film-hidden", type=int, default=64)
    p.add_argument("--density", action="store_true", help="draw the density input (versions 3 and later)")
    p.add_argument("--output", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures",
                                                    "increment_architecture_simple"))
    args = p.parse_args()
    W, D, H = args.width, args.depth, args.film_hidden
    n_in, n_cond, n_head = (5 if args.density else 4), 5, 5
    total = ((n_in + n_cond) * W * 9 + W + (D - 1) * (W * W * 9 + W)
             + n_cond * H + H + H * 2 * W * D + 2 * W * D + W * n_head + n_head)

    fig, ax = plt.subplots(figsize=(12.6, 3.9))
    ax.set_xlim(0, 131)
    ax.set_ylim(-3, 37)
    ax.set_aspect("equal")
    ax.axis("off")

    # inputs
    fields(ax, 2.5, 13, 10.5, 4 if args.density else 3)
    label = (r"$\bar Y_1,\bar Y_2,\bar Y_3,\bar T,\ \rho$" if args.density else r"$\bar Y_1,\bar Y_2,\bar Y_3,\bar T$")
    ax.text(9.5, 31.5, "cell averages", ha="center", fontsize=10, color=INK)
    ax.text(9.5, 9.8, label, ha="center", va="top", fontsize=10, color=INK)
    box(ax, 2.5, -0.5, 14, 6, C_IN, C_IN_E, r"$\Delta t,\ h_x,\ h_y$", size=10)

    # CNN
    cx, cw = 24, 34
    box(ax, cx, 9, cw, 18, C_NN, C_NN_E)
    ax.text(cx + cw / 2, 23.2, "convolutional network", ha="center", va="center", fontsize=10.5, weight="bold",
            color=INK, zorder=3)
    for k in range(D):  # one thin slab per layer
        xb = cx + 3 + k * (cw - 6) / D
        ax.add_patch(Rectangle((xb, 13.2), (cw - 6) / D - 0.8, 6.5, fc="white", ec=C_NN_E, lw=0.9, zorder=3))
    ax.text(cx + cw / 2, 11.0, f"{D} layers of 3×3 conv, {W} channels", ha="center", va="center", fontsize=9,
            color=GREY, zorder=3)
    arrow(ax, (16.5, 18), (cx, 18))
    arrow(ax, (16.5, 2.5), (cx + cw / 2, 2.5), color=C_IN_E)
    arrow(ax, (cx + cw / 2, 2.5), (cx + cw / 2, 9), color=C_IN_E)
    ax.text(cx + cw / 2 + 1, 5.3, "conditions every layer", ha="left", va="center", fontsize=8.5, color=C_IN_E)

    # learned quantities
    arrow(ax, (cx + cw, 18), (cx + cw + 6.5, 18))
    ax.text(cx + cw + 3.2, 20.0, "per cell", ha="center", fontsize=8.5, color=GREY)

    # physics update
    px, pw = 65, 47
    box(ax, px, 2, pw, 30, C_PHYS, C_PHYS_E)
    ax.text(px + pw / 2, 29, "physics-constrained update", ha="center", va="center", fontsize=10.5,
            weight="bold", color=C_PHYS_E, zorder=3)
    rows = [("reaction", "burns a learned fraction of " r"$\bar Y_1, \bar Y_2$" "\n(bounded, species conserved)"),
            ("conduction", "learned fluxes between cells\n(conservative, monotone)"),
            ("heat", r"$\Delta\bar T$ = released heat / $c_v$")]
    for k, (head, txt) in enumerate(rows):
        yy = 22.0 - 7.6 * k
        ax.text(px + 2.5, yy, head, ha="left", va="center", fontsize=9.5, weight="bold", color=INK, zorder=3)
        ax.text(px + 16, yy, txt, ha="left", va="center", fontsize=9.5, color=INK, zorder=3, linespacing=1.35)

    # output and loop
    box(ax, 117, 12, 13, 12, C_OUT, C_OUT_E, r"$\mathbf{U}(t+\Delta t)$", size=10.5)
    arrow(ax, (px + pw, 18), (117, 18))
    lc = dict(color=C_OUT_E, lw=1.2, ls=(0, (5, 3)), style="-")
    arrow(ax, (123.5, 24), (123.5, 35), **lc)
    arrow(ax, (123.5, 35), (1.0, 35), **lc)
    arrow(ax, (1.0, 35), (1.0, 18), **lc)
    arrow(ax, (1.0, 18), (2.5, 18), color=C_OUT_E, lw=1.2)
    ax.text(62, 35.9, "next step", ha="center", va="bottom", fontsize=9, color=C_OUT_E)

    ax.text(cx + cw / 2, -2.6, f"{total:,} learned parameters", ha="center", va="center", fontsize=9, color=GREY)

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    fig.savefig(f"{args.output}.pdf", bbox_inches="tight")
    fig.savefig(f"{args.output}.png", dpi=300, bbox_inches="tight")
    print(f"saved {args.output}.pdf and .png ({total:,} parameters)")


if __name__ == "__main__":
    main()
