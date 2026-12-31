"""Draws figure.png: the phase plane for g = 2, and the equilibria for all g."""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["STIXGeneral"], "mathtext.fontset": "stix",
    "font.size": 10, "axes.labelsize": 10, "axes.titlesize": 10, "legend.fontsize": 9,
    "xtick.labelsize": 9, "ytick.labelsize": 9, "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.8, "legend.frameon": False, "savefig.dpi": 300, "savefig.facecolor": "white"})
GRAY, NAVY, BRICK = "#9b9b9b", "#1f3a5f", "#a63d2f"

import fhn_equilibria as fe


def draw():
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.3), layout="constrained")
    f = lambda x, y: x * (x - 5) * (1 - x) - y
    X, Y = np.meshgrid(np.linspace(-1.2, 6.2, 19), np.linspace(-8, 15, 15))
    U, V = f(X, Y), X - 2 * Y
    # arrows of equal length on the page
    sx, sy = 7.4 / 2.6, 23 / 2.4
    n = np.hypot(U / sx, V / sy)
    a.quiver(X, Y, U / n / sx, V / n / sy, color="#b9b9b9", angles="uv", scale=30, width=0.0035, zorder=0)
    x = np.linspace(-1.2, 6.2, 400)
    a.plot(x, f(x, 0), color=NAVY, lw=1.7, label="$\\dot x=0$")
    a.plot(x, x / 2, color="#6f6f6f", lw=1.4, ls=(0, (5, 2)), label="$\\dot y=0$")
    e = np.array([0, 3 - np.sqrt(3.5), 3 + np.sqrt(3.5)])
    a.plot(e, e / 2, "o", color=BRICK, ms=5.5, label="equilibria")
    a.set(xlabel="$x$", ylabel="$y$", xlim=(-1.2, 6.2), ylim=(-8, 15))
    a.set_title("Phase plane for $g=2$", loc="left")
    g = np.linspace(0.25, 2.1, 600)
    r = np.sqrt(4 - 1 / g)
    b.plot(g, 3 + r, color=NAVY, lw=1.7, label="stable")
    b.plot([0, 2.1], [0, 0], color=NAVY, lw=1.7)
    b.plot(g, 3 - r, color="#8a8a8a", lw=1.6, ls=(0, (4, 2)), label="unstable")
    u, G, Q = np.array([1.0, 0.0]), np.round(np.arange(2.0, 0.26, -0.05), 2), []
    for q in G:
        u = fe.newton(u, q)
        assert fe.prove(u, q)
        Q.append(u[0])
    b.plot(G, Q, "o", color=BRICK, ms=3.6, label="proved")
    b.set(xlabel="parameter $g$", ylabel="coordinate $x$ of the equilibria", xlim=(0, 2.1), ylim=(-0.3, 5.3))
    b.set_title("Equilibria for all $g$", loc="left")
    for ax in (a, b):
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncols=3, handlelength=1.6, columnspacing=1.1)
    return fig


if __name__ == "__main__":
    draw().savefig("figure.png", bbox_inches="tight")
