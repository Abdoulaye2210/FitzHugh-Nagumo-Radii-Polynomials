"""Proof of the equilibria of the FitzHugh-Nagumo equations with radii polynomials.

    x' = x (x - a)(1 - x) - y,   y' = eps (x - g y),   a = 5, eps = 1.

Newton's method gives an approximate equilibrium u. The program then checks,
with rigorous interval arithmetic (Arb), that the two polynomials

    p_i(rho) = Z3_i rho^3 + Z2_i rho^2 + (Z1_i - 1) rho + Y_i,   i = 1, 2,

are negative at a radius rho. This proves that the equations have exactly one
equilibrium at a distance less than rho from u, in the maximum norm. It is the
method of int_Radii.m and int_Radii_bis.m, which need MATLAB and INTLAB.

Needs numpy and python-flint.   Run:  python fhn_equilibria.py
"""

import numpy as np
from flint import arb, arb_mat, ctx

ctx.prec = 100
A0, EPS = 5, 1


def newton(u, g, steps=60):
    """Approximate equilibrium in floating point numbers."""
    u = np.array(u, float)
    for _ in range(steps):
        x, y = u
        F = np.array([x * (x - A0) * (1 - x) - y, EPS * (x - g * y)])
        J = np.array([[-3 * x**2 + (2 + 2 * A0) * x - A0, -1], [EPS, -EPS * g]])
        du = np.linalg.solve(J, F)
        u = u - du
        if np.abs(du).max() < 1e-15:
            break
    return u


def bounds(u, g):
    """Y, Z1, Z2, Z3 as rigorous intervals."""
    x, y, gg, a, e = arb(float(u[0])), arb(float(u[1])), arb(float(g)), arb(A0), arb(EPS)
    F = arb_mat([[x * (x - a) * (1 - x) - y], [e * (x - gg * y)]])
    J = [[-3 * x**2 + (2 + 2 * a) * x - a, arb(-1)], [e, -e * gg]]
    inv = np.linalg.inv(np.array([[float(c.mid()) for c in row] for row in J]))
    A = arb_mat([[arb(float(c)) for c in row] for row in inv])       # exact copy of a float matrix
    E = arb_mat(2, 2, [1, 0, 0, 1]) - A * arb_mat(J)
    AF = A * F
    Y = [abs(AF[i, 0]) for i in range(2)]
    Z1 = [abs(E[i, 0]) + abs(E[i, 1]) for i in range(2)]
    # only the first equation is not linear: its second derivative is 2 + 2a - 6x, its third is -6
    Z2 = [abs(A[i, 0]) * abs(2 + 2 * a - 6 * x) for i in range(2)]
    Z3 = [abs(A[i, 0]) * 3 for i in range(2)]
    return Y, Z1, Z2, Z3


def prove(u, g):
    """Smallest and largest radius for which the proof works, or None."""
    Y, Z1, Z2, Z3 = bounds(u, g)
    up = lambda c: float(c.mid()) + float(c.rad())
    lo, hi = 0.0, np.inf
    for y, z1, z2, z3 in zip(map(up, Y), map(up, Z1), map(up, Z2), map(up, Z3)):
        roots = np.roots([z3, z2, z1 - 1, max(y, 1e-300)])
        roots = np.sort(roots[np.abs(roots.imag) < 1e-12].real)
        roots = roots[roots > 0]
        if len(roots) < 2:
            return None
        # the small root is computed again from the linear part, which is more precise
        small = y / (1 - z1)
        for _ in range(20):
            small = (y + z2 * small**2 + z3 * small**3) / (1 - z1)
        lo, hi = max(lo, small), min(hi, roots[-1])
    lo, hi = lo * 1.01 + 1e-18, hi * 0.99                            # room for the final check
    for rho in (arb(lo), arb(hi)):
        if not all(z3 * rho**3 + z2 * rho**2 + (z1 - 1) * rho + y < 0
                   for y, z1, z2, z3 in zip(Y, Z1, Z2, Z3)):
            return None
    return lo, hi


def distance_to_exact(u, g):
    """Upper bound of the distance to (x, x/g), x = 3 - sqrt(4 - 1/g), for g > 1/4."""
    gg = arb(float(g))
    x = 3 - (4 - 1 / gg).sqrt()
    d = [abs(arb(float(a)) - b) for a, b in zip(u, (x, x / gg))]
    return max(float(q.mid()) + float(q.rad()) for q in d)


if __name__ == "__main__":
    print("Equilibrium that starts at g = 2, followed while g decreases by 0.05")
    print("    g        x                    y                    smallest radius   largest radius   distance to exact value")
    u, count = np.array([1.0, 0.0]), 0
    for g in np.round(np.arange(2.0, 0.26, -0.05), 2):
        u = newton(u, g)
        res = prove(u, g)
        if res is None:
            print(f"{g:6.2f}   no proof")
            continue
        count += 1
        if round(g * 100) % 25 == 0 or g < 0.35:
            print(f"{g:6.2f}   {u[0]:.15f}   {u[1]:.15f}   {res[0]:.2e}          {res[1]:.4f}"
                  f"           {distance_to_exact(u, g):.2e}")
    print(f"\n{count} equilibria proved. The branch ends at g = 1/4, where two equilibria meet.")
