"""Draws figure.png: the phase plane for g = 2, and the equilibria for all g with their stability."""

from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from plotstyle import *
import fhn_equilibria as fe

g0 = 2.0
f = lambda x: x * (x - 5) * (1 - x)
slope = lambda x: -3 * x**2 + 12 * x - 5                # derivative of f
field = lambda t, u: [f(u[0]) - u[1], u[0] - g0 * u[1]]


def flow(start, time, box=(-3, 9, -30, 30)):
    leave = lambda t, u: min(u[0] - box[0], box[1] - u[0], u[1] - box[2], box[3] - u[1])
    leave.terminal = True
    return solve_ivp(field, (0, time), start, rtol=1e-9, atol=1e-11, max_step=0.01, events=leave).y


def arrow_on(ax, x, y, part, color):
    """A small arrow head on a path, at the given part of its length on the page."""
    q = ax.transData.transform(np.column_stack([x, y]))
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]
    i = min(np.searchsorted(s, part * s[-1]), len(x) - 2)
    ax.annotate("", (x[i + 1], y[i + 1]), xytext=(x[i], y[i]), arrowprops=dict(arrowstyle="-|>,head_length=0.5,head_width=0.22", mutation_scale=12, color=color, lw=0, shrinkA=0, shrinkB=0))


def draw():
    fig = plt.figure(figsize=(7.0, 9.95))
    a, b = axes(fig, 0.75, 5.6, 6.05, 4.0), axes(fig, 0.75, 1.15, 6.05, 2.95)
    a.set(xlim=(-1.2, 6.2), ylim=(-8, 16), xlabel="$x$", ylabel="$y$")
    X, Y = np.meshgrid(np.linspace(-1.0, 6.0, 19), np.linspace(-7, 15, 14))
    U, V = f(X) - Y, X - g0 * Y
    sx, sy = 7.4 / 6.05, 24 / 4.0
    n = np.hypot(U / sx, V / sy)
    a.quiver(X, Y, U / n / sx, V / n / sy, color="#C6CDD3", angles="uv", scale=34, width=0.0032, headwidth=4, headlength=5, zorder=0)
    x = np.linspace(-1.2, 6.2, 500)
    a.plot(x, f(x), color=BLUE, lw=2.4, zorder=3)
    a.plot(x, x / g0, color=ORANGE, lw=2.4, zorder=3)
    e = np.array([0, 3 - np.sqrt(3.5), 3 + np.sqrt(3.5)])
    # the separatrix: the two paths that end in the saddle, followed backward in time
    J = np.array([[slope(e[1]), -1], [1, -g0]])
    w, v = np.linalg.eig(J)
    v = v[:, w.real.argmin()].real
    back = [solve_ivp(lambda t, u: [-c for c in field(t, u)], (0, 14), [e[1] + s * v[0], e[1] / g0 + s * v[1]], rtol=1e-9, atol=1e-11, max_step=0.005,
                      events=[type("E", (), {"terminal": True, "__call__": lambda self, t, u: 40 - abs(u[1])})()]).y for s in (1e-5, -1e-5)]
    line_s = np.hstack([back[0][:, ::-1], back[1]])
    a.plot(*line_s, color=BRICK, lw=2.0, ls=DASH, zorder=4)
    for start in ((0.2, 14), (5.9, 14.5), (2.2, -6.5), (-0.9, -5), (6.0, -6.5), (1.35, 0.4), (0.95, 0.75), (3.2, 15.2)):
        p = flow(start, 12)
        a.plot(*p, color="#4D4D4D", lw=1.1, zorder=2)
        arrow_on(a, *p, 0.32, "#4D4D4D")
    for i, c in enumerate(e):
        a.plot(c, c / g0, "o", ms=8, mfc="white" if i == 1 else "black", mec="black", mew=1.4, zorder=6)
    a.set_title("(a) the phase plane for $g=2$", loc="left")
    callout(a, "stable", (0.52, 4.3), ([0], [0]), (0, 0), "black", 5)
    callout(a, f"saddle, $x={e[1]:.3f}$", (2.75, 4.0), ([e[1]], [e[1] / g0]), (e[1], e[1] / g0), "black", 5)
    callout(a, f"stable, $x={e[2]:.3f}$", (5.36, 8.3), ([e[2]], [e[2] / g0]), (e[2], e[2] / g0), "black", 5)
    inside = line_s[:, (np.abs(line_s[1] - 4) < 12)]
    callout(a, "separatrix", (2.75, -4.4), inside, (1.05, -2.6), BRICK, 1.2)
    key(fig, [line(BLUE, r"$\dot x=0$", 2.4), line(ORANGE, r"$\dot y=0$", 2.4), line(BRICK, "separatrix", 2.0, DASH), line("#4D4D4D", "paths", 1.1)], 4, 3.77, 4.97)

    g = np.r_[np.geomspace(0.25, 0.3, 300), np.linspace(0.3, 2.1, 400)[1:]]
    r = np.sqrt(np.maximum(4 - 1 / g, 0))
    # the upper equilibrium is stable when the trace f'(x) - g is negative
    hopf = brentq(lambda q: slope(3 + np.sqrt(4 - 1 / q)) - q, 0.2501, 0.4)
    up = 3 + r
    zoom = axes(fig, 3.0, 2.36, 2.9, 1.02)
    u, G, Q = np.array([1.0, 0.0]), np.round(np.arange(2.0, 0.26, -0.05), 2), []
    for q in G:
        u = fe.newton(u, q)
        assert fe.prove(u, q)
        Q.append(u[0])
    for ax, ms in ((b, 5.0), (zoom, 6.5)):
        ax.plot(g[g >= hopf], up[g >= hopf], color=NAVY, lw=2.4)
        ax.plot(g[g <= hopf], up[g <= hopf], color=ORANGE, lw=2.0, ls=DASH)
        ax.plot(g, 3 - r, color=ORANGE, lw=2.0, ls=DASH)
        ax.plot([0, 2.1], [0, 0], color=NAVY, lw=2.4)
        ax.plot(G, Q, "o", color=BRICK, ms=ms, zorder=5)
        ax.plot([0.25], [3], "s", color="black", ms=ms + 0.5, zorder=6)
        ax.plot([hopf], [3 + np.sqrt(4 - 1 / hopf)], "D", color="black", ms=ms, zorder=6)
    b.set(xlim=(0, 2.1), ylim=(-0.4, 5.6), xlabel="parameter $g$", ylabel="coordinate $x$ of the equilibria")
    b.set_title("(b) the equilibria for all $g$", loc="left")
    zoom.set(xlim=(0.245, 0.285), ylim=(2.2, 3.95), xticks=[0.25, 0.26, 0.27, 0.28], yticks=[2.5, 3.0, 3.5])
    magnify(b, zoom)
    callout(zoom, "fold, $g=1/4$", (0.2605, 2.93), ([0.25], [3]), (0.25, 3), "black", 4)
    callout(zoom, f"Hopf, $g={hopf:.4f}$", (0.2765, 3.12), ([hopf], [3 + np.sqrt(4 - 1 / hopf)]), (hopf, 3.5), "black", 4)
    key(fig, [line(NAVY, "stable", 2.4), line(ORANGE, "unstable", 2.0, DASH), line(BRICK, "proved", 0, marker="o", ms=5.5), line("black", "fold", 0, marker="s", ms=5.5), line("black", "Hopf bifurcation", 0, marker="D", ms=5)], 5, 3.6, 0.52,
        columnspacing=1.0, handletextpad=0.4)
    return fig


if __name__ == "__main__":
    draw().savefig("figure.png")
