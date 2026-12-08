"""Schematic of the incremental kinetics surrogate (train_increment.Stepper, version 2).

    python ml/plot_architecture.py [--width 48] [--depth 6] [--output ml/figures/increment_architecture]

Writes <output>.pdf (vector, for papers) and <output>.png (300 dpi).
"""
import argparse
import os

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 10})

# palette: inputs / learned / physics / output
C_IN, C_IN_E = "#e8eef7", "#4a6fa5"
C_NN, C_NN_E = "#fdf0e0", "#c97a1e"
C_FILM, C_FILM_E = "#f3e6f5", "#8e4a9e"
C_PHYS, C_PHYS_E = "#e5f3ea", "#2f8a57"
C_OUT, C_OUT_E = "#fbe7e6", "#b8433c"
INK = "#222222"


def box(ax, x, y, w, h, face, edge, text=None, size=10, weight="normal", lw=1.3, ls="-", radius=1.2,
        va="center", ty=None):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={radius}",
                                fc=face, ec=edge, lw=lw, ls=ls, zorder=2))
    if text:
        ax.text(x + w / 2, ty if ty is not None else y + h / 2, text, ha="center", va=va, fontsize=size,
                weight=weight, color=INK, zorder=3, linespacing=1.35)


def arrow(ax, p, q, color=INK, lw=1.3, style="-|>", rad=0.0, ls="-", z=4):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle=style, mutation_scale=11, color=color, lw=lw, ls=ls,
                                 connectionstyle=f"arc3,rad={rad}", shrinkA=0, shrinkB=0, zorder=z))


def field_stack(ax, x, y, s, labels, cmaps, title):
    """Four offset channel maps with a hotspot (a cartoon of the cell-average fields)."""
    n = 64
    i, j = np.meshgrid(np.linspace(-1, 1, n), np.linspace(-1, 1, n), indexing="ij")
    r = np.hypot(i + 0.15, j - 0.1)
    front = 1 / (1 + np.exp((r - 0.45) / 0.06))
    ring = np.exp(-((r - 0.45) / 0.08) ** 2)
    maps = [0.15 + 0.85 * front, front, ring, 1 - front]  # front to back: T, Y3, Y2, Y1
    step = 0.17 * s
    for k in range(len(labels) - 1, -1, -1):
        x0, y0 = x + k * step, y + k * step
        ax.imshow(np.clip(maps[k], 0, 1).T, origin="lower", extent=(x0, x0 + s, y0, y0 + s), cmap=cmaps[k],
                  vmin=0, vmax=1, zorder=2 + 0.1 * (4 - k), interpolation="bilinear")
        ax.add_patch(Rectangle((x0, y0), s, s, fill=False, ec="#555555", lw=0.8, zorder=2.05 + 0.1 * (4 - k)))
        # coarse cell grid on the front map
        if k == 0:  # front map
            for g in np.linspace(x0, x0 + s, 9)[1:-1]:
                ax.plot([g, g], [y0, y0 + s], color="white", lw=0.35, alpha=0.7, zorder=2.5)
            for g in np.linspace(y0, y0 + s, 9)[1:-1]:
                ax.plot([x0, x0 + s], [g, g], color="white", lw=0.35, alpha=0.7, zorder=2.5)
        ax.text(x0 - 0.4, y0 + s - 0.3, labels[k], fontsize=9.5, va="center", ha="right", color=INK, zorder=6)
    ax.text(x + s / 2 + 1.5 * step, y - 2.2, title, ha="center", va="top", fontsize=10.5, color=INK)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--width", type=int, default=48)
    p.add_argument("--depth", type=int, default=6)
    p.add_argument("--film-hidden", type=int, default=64)
    p.add_argument("--output", default=os.path.join(os.path.dirname(__file__), "figures", "increment_architecture"))
    args = p.parse_args()
    W, D, H = args.width, args.depth, args.film_hidden
    n_in, n_cond, n_head = 4, 5, 5
    convs = (n_in + n_cond) * W * 9 + W + (D - 1) * (W * W * 9 + W)
    film = n_cond * H + H + H * 2 * W * D + 2 * W * D
    head = W * n_head + n_head
    total = convs + film + head

    fig, ax = plt.subplots(figsize=(15, 7.6))
    ax.set_xlim(-2, 153)
    ax.set_ylim(0, 76)
    ax.set_aspect("equal")
    ax.axis("off")

    # ------------------------------------------------------------ inputs
    field_stack(ax, 3.5, 45, 13, [r"$\bar T$", r"$\bar Y_3$", r"$\bar Y_2$", r"$\bar Y_1$"],
                ["inferno", "Greens", "Purples", "Blues"], "")
    ax.text(12, 70.5, r"Cell averages $\mathbf{U}^n=(\bar Y_1,\bar Y_2,\bar Y_3,\bar T)$", ha="center",
            fontsize=10.5, color=INK)
    ax.text(12, 42.2, r"any grid $n_x\times n_y$, cell $h_x\times h_y$", ha="center", va="top", fontsize=9,
            color="#555555")

    box(ax, 2, 15, 22, 17, C_IN, C_IN_E,
        "Step and cell size\n" r"$\Delta t,\ h_x,\ h_y$" "\n\n"
        r"$\mathbf{c}=[\ln\frac{\Delta t}{\Delta t_{\rm ref}},\ \ln\frac{S\Delta t}{h_x},\ \ln\frac{S\Delta t}{h_y},$"
        "\n" r"$\frac{\delta}{h_x},\ \frac{\delta}{h_y}]\in\mathbb{R}^5$", size=9.5)
    ax.text(13, 13.6, r"$S=75$ m/s, $\delta=\alpha/S\approx1.1$ nm", ha="center", va="top", fontsize=8.5,
            color="#555555")

    # normalise + concatenate
    box(ax, 29, 47, 12, 10, C_IN, C_IN_E, "normalise\n" r"$\frac{\bar T-300}{1000}$", size=9)
    arrow(ax, (24.5, 52), (29, 52))
    ax.text(45.5, 52, r"$\oplus$", fontsize=22, ha="center", va="center", color=INK, zorder=5)
    arrow(ax, (41, 52), (44.0, 52))
    arrow(ax, (24, 27), (45.5, 50.3), rad=0.0)
    ax.text(37.5, 36.0, "broadcast\nto every cell", fontsize=8.5, ha="left", color="#555555")

    # ------------------------------------------------------------ conv stack
    x0, bw, gap = 50, 6.2, 1.6
    ytop, hblk = 60, 16
    ax.text(x0 - 0.5, 63.5, f"{n_in + n_cond} ch", fontsize=8.5, color="#555555", ha="center")
    arrow(ax, (47, 52), (x0, 52))
    for k in range(D):
        xb = x0 + k * (bw + gap)
        ax.add_patch(FancyBboxPatch((xb, 44), bw, hblk, boxstyle="round,pad=0,rounding_size=0.8",
                                    fc=C_NN, ec=C_NN_E, lw=1.3, zorder=2))
        ax.text(xb + bw / 2, 56.5, "Conv\n3×3", ha="center", va="center", fontsize=8.5, zorder=3)
        ax.add_patch(Rectangle((xb + 0.5, 49.2), bw - 1.0, 3.6, fc=C_FILM, ec=C_FILM_E, lw=0.9, zorder=3))
        ax.text(xb + bw / 2, 51.0, "FiLM", ha="center", va="center", fontsize=8, zorder=4)
        ax.text(xb + bw / 2, 46.3, "GELU", ha="center", va="center", fontsize=8, zorder=3)
        if k < D - 1:
            arrow(ax, (xb + bw, 52), (xb + bw + gap, 52))
        # FiLM modulation from below
        arrow(ax, (xb + bw / 2, 37.5), (xb + bw / 2, 44), color=C_FILM_E, lw=1.1)
    xend = x0 + D * bw + (D - 1) * gap
    ax.annotate("", xy=(x0, 62.2), xytext=(xend, 62.2),
                arrowprops=dict(arrowstyle="<->", color="#777777", lw=0.9))
    ax.text((x0 + xend) / 2, 63.2, f"{D} layers × {W} channels, replicate padding\n"
            r"$\mathbf{h}_{k}=\mathrm{GELU}(\mathrm{Conv}(\mathbf{h}_{k-1})(1+\gamma_k)+\beta_k)$",
            ha="center", va="bottom", fontsize=9)
    ax.text(xend + 0.8, 40.5, r"$\gamma_k,\ \beta_k\in\mathbb{R}^{%d}$" % W, ha="left", fontsize=9,
            color=C_FILM_E)

    box(ax, x0 + 4, 26, xend - x0 - 8, 11, C_FILM, C_FILM_E,
        f"FiLM MLP\n{n_cond} → {H} → GELU → {2 * W * D}\n(identity at initialisation)", size=9)
    arrow(ax, (24, 23.5), (x0 + 4, 31.5))

    # head
    xh = xend + 3.5
    box(ax, xh, 44, 9, 16, C_NN, C_NN_E, "Conv\n1×1", size=8.5, ty=56.8)
    arrow(ax, (xend, 52), (xh, 52))
    ax.text(xh + 4.5, 48.8, r"$g_1,g_2$" "\n" r"$g_x,g_y,g_q$", ha="center", va="center", fontsize=8.5,
            color=C_NN_E, zorder=3, linespacing=1.5)
    ax.text((x0 + xend) / 2, 21.0, f"learned: {total:,} parameters "
            f"(conv {convs:,}, FiLM {film:,}, head {head:,})", ha="center", fontsize=9, color="#555555")

    # ------------------------------------------------------------ physics layer
    px, pw = 112, 39
    ax.add_patch(FancyBboxPatch((px - 1.5, 9), pw + 3, 61, boxstyle="round,pad=0,rounding_size=1.5",
                                fc="none", ec=C_PHYS_E, lw=1.3, ls=(0, (4, 3)), zorder=1))
    ax.text(px + pw / 2, 71.2, "Physics-constrained finite-volume update", ha="center", fontsize=10.5,
            weight="bold", color=C_PHYS_E)
    arrow(ax, (xh + 9, 52), (px, 52), lw=1.3)

    box(ax, px, 53, pw, 15, C_PHYS, C_PHYS_E,
        r"Reaction (bounded, exact zero)" "\n"
        r"$f_i=\max\!(\sigma(g_i)-0.01,0)/0.99$" "\n"
        r"$\xi_1=f_1\bar Y_1,\quad \xi_2=f_2(\bar Y_2+\xi_1)$" "\n"
        r"$\bar Y^{n+1}=(\bar Y_1-\xi_1,\ \bar Y_2+\xi_1-\xi_2,\ \bar Y_3+\xi_2)$", size=9)
    box(ax, px, 33.0, pw, 18.5, C_PHYS, C_PHYS_E)
    for yy, txt in [(49.0, r"Conduction (conservative, monotone)"),
                    (45.2, r"$\lambda_f=\frac{\alpha\Delta t}{h^2}+\frac{1}{4}\,\mathrm{softplus}(\bar g_f)\geq0$"),
                    (40.6, r"$F_f=\frac{\lambda_f}{1+4\lambda_f}\,(\bar T_i-\bar T_{i+1}),"
                           r"\quad\frac{\lambda_f}{1+4\lambda_f}\leq\frac{1}{4}$"),
                    (36.2, r"$\Delta T_{\rm cond}=\Sigma_f\,(\pm F_f)$")]:
        ax.text(px + pw / 2, yy, txt, ha="center", va="center", fontsize=9, color=INK, zorder=3)
    box(ax, px, 18.5, pw, 13, C_PHYS, C_PHYS_E,
        r"Heat release" "\n"
        r"$\Delta T_{\rm rxn}=\frac{Q_1(\bar T)\,\xi_1+Q_2(\bar T)\,\xi_2}{c_v}$" "\n"
        r"$\times(1+0.2\tanh g_q)$", size=9)
    ax.text(px + pw / 2, 13.5, r"$\bar T^{n+1}=\bar T+\Delta T_{\rm cond}+\Delta T_{\rm rxn}$", ha="center",
            fontsize=10, color=INK)

    # ------------------------------------------------------------ output and recurrence
    box(ax, 115, 0.6, 33, 6.4, C_OUT, C_OUT_E, r"$\mathbf{U}^{n+1}=\mathbf{U}(t+\Delta t)$", size=10.5)
    arrow(ax, (px + pw / 2, 12), (px + pw / 2, 7.0))
    arrow(ax, (115, 3.8), (-0.5, 3.8), color=C_OUT_E, lw=1.2, ls=(0, (5, 3)), style="-")
    arrow(ax, (-0.5, 3.8), (-0.5, 51.5), color=C_OUT_E, lw=1.2, ls=(0, (5, 3)), style="-")
    ax.text(60, 5.0, r"march: next step (sub-steps when $S\Delta t/h>2$ or $\Delta t>\Delta t_{\max}$)",
            ha="center", fontsize=9, color=C_OUT_E)
    arrow(ax, (-0.5, 51.5), (2, 51.5), color=C_OUT_E, lw=1.2)

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    fig.savefig(f"{args.output}.pdf", bbox_inches="tight")
    fig.savefig(f"{args.output}.png", dpi=300, bbox_inches="tight")
    print(f"saved {args.output}.pdf and .png ({total:,} parameters)")


if __name__ == "__main__":
    main()
