"""Continuum limit of the recursion for Lambda (Section 9.7) with all primes below Q.

Model (heuristic, not proved): with y = Q^u,
    Lambda(y; primes < Q) ~ (y / log y) * G(u),
    Phi(y, q) = #{n <= y : no prime factor < q} ~ (y / log y) * F(log y / log q),  F(v) = v*omega(v)
(omega = Buchstab's function), and n_q = pi(q) - 1 negligible against y'/log y' when v > 1.
Then G solves
    G(u) = B(u) + u * int_0^1 dbeta / (beta (u - beta)) * int_{v >= max(1, u/beta - 2)} min(F(v), G(v)) dv / v,
    B(u) = ln(1 / (u - 1)) for 1 < u <= 2 (pairs q < p with y/(qp) < q, each contributing 1), else 0.
Here q = Q^alpha, p = Q^beta, v = (u - alpha - beta)/alpha. Solved by monotone iteration from G = B.

The bound of Theorem D holds at L = x^u (asymptotically) iff G(u) < F(u) (F = 1 on (1, 2]).
  python lambda_limit.py [du] [Umax]
"""
from __future__ import annotations

import math
import sys

import numpy as np


def buchstab_F(v, dv):
    """F(v) = v*omega(v) on the grid v (starting at 1)."""
    F = np.empty_like(v)
    om = np.empty_like(v)
    for i, t in enumerate(v):
        if t <= 2.0 + 1e-12:
            F[i] = 1.0
            om[i] = 1.0 / t
        else:
            # F'(t) = omega(t - 1); trapezoid on the grid
            j = int(round((t - 1.0 - v[0]) / dv))
            jp = int(round((t - dv - 1.0 - v[0]) / dv))
            F[i] = F[i - 1] + 0.5 * dv * (om[j] + om[jp])
            om[i] = F[i] / t
    return F


def solve(du=0.002, Umax=14.0, iters=200, tol=1e-9):
    u = np.arange(1.0, Umax + du / 2, du)
    n = len(u)
    F = buchstab_F(u, du)
    B = np.zeros(n)
    m = (u > 1.0) & (u <= 2.0)
    B[m] = np.log(1.0 / (u[m] - 1.0))
    B[0] = 50.0  # u = 1: divergent; only enters through min(F, G) = F there
    G = B.copy()
    # beta grid (log-spaced), shared
    betas = np.exp(np.linspace(math.log(1e-4), 0.0, 4001))
    wb = np.gradient(betas)
    for it in range(iters):
        h = np.minimum(F, G)
        # Hcum[i] = int_{u[i]}^{Umax} h(v)/v dv
        g = h / u
        Hcum = np.zeros(n)
        Hcum[:-1] = np.cumsum((0.5 * (g[:-1] + g[1:]) * du)[::-1])[::-1]
        Gn = np.empty(n)
        for i in range(n):
            ui = u[i]
            lower = np.maximum(1.0, ui / betas - 2.0)
            idx = np.clip(np.rint((lower - 1.0) / du).astype(int), 0, n - 1)
            vals = np.where(lower >= Umax, 0.0, Hcum[idx])
            ok = betas < ui
            integrand = np.where(ok, vals / (betas * np.maximum(ui - betas, 1e-12)), 0.0)
            Gn[i] = B[i] + ui * float(np.sum(integrand * wb))
        Gn[0] = 50.0
        diff = float(np.max(np.abs(Gn[1:] - G[1:])))
        G = Gn
        if diff < tol:
            break
    return u, F, G, it, diff


def main():
    du = float(sys.argv[1]) if len(sys.argv) > 1 else 0.004
    Umax = float(sys.argv[2]) if len(sys.argv) > 2 else 14.0
    u, F, G, it, diff = solve(du, Umax)
    print("iterations %d, last change %.2e, du=%g, Umax=%g" % (it + 1, diff, du, Umax))
    for t in (1.2, 1.4, 1.5, 1.6, 1.7, 1.75, 1.8, 1.85, 1.9, 1.95, 2.0, 2.5, 3.0, 4.0, 6.0):
        i = int(round((t - 1.0) / du))
        print("u=%.2f  G=%.4f  F=%.4f  G/F=%.4f" % (t, G[i], F[i], G[i] / F[i]))
    # crossing: first u > 1 with G(u) < F(u)
    cross = None
    for i in range(1, len(u)):
        if G[i] < F[i]:
            cross = u[i]
            break
    print("crossing u* (first u with G < F): %s" % (("%.4f" % cross) if cross else "none"))


if __name__ == "__main__":
    main()
