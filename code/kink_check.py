"""Finite-density check of the kinked-face extension (Theorem 2 of the manuscript).

Metric ds^2 = -2 f du dv with f = 1 + u v. Two lenses on 0 <= u <= 1 share the
lower face l(u) = 1 - u - u(1-u)/2. The smooth upper face is
r_s(u) = 1 - u + u(1-u)/2; the kinked upper face is r_k(u) = 1 - u + min(u, 1-u)/2,
with a kink at u = 1/2. Both upper faces have slopes -1/2 at u = 0 and -3/2 at
u = 1, so both lenses have the same joint sum coth(theta_a) + coth(theta_b) = 4.
The theorem predicts E S -> (1/2) int R dV + 4 for both lenses: the kink adds
nothing. The script evaluates the exact two-point Poisson integral for E S by
Gauss-Legendre quadrature (floating point, not interval-certified) and prints
the error E S - limit at several densities. Run: python kink_check.py [--order N]
"""
import argparse
import math

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.optimize import brentq

LO = lambda x: 1 - x - .5*x*(1-x)
FACES = {
    "smooth": (lambda x: 1 - x + .5*x*(1-x), []),
    "kinked": (lambda x: 1 - x + .5*np.minimum(x, 1-x), [.5]),
}


def limit(name):
    hi, kinks = FACES[name]
    # (1/2) int R dV = int d_u d_v log f du dv = int_u [d_u log f]_{v=l}^{v=r} du for f = 1+uv
    bulk = quad(lambda u: (hi(u)-LO(u))/((1+u*LO(u))*(1+u*hi(u))), 0, 1, points=kinks or None)[0]
    return bulk + 4.0


def mean(name, density, order):
    hi, kinks = FACES[name]
    G, W = leggauss(order)
    G, W = (1+G)/2, W/2
    volume = quad(lambda u: (hi(u)-LO(u))*(1+.5*u*(hi(u)+LO(u))), 0, 1, points=kinks or None)[0]
    edges_u = {0., 1.} | set(kinks)
    d = 1/density
    while d < .5:
        edges_u.update([d, 1-d] + [kk+e for kk in kinks for e in (-d, d)])
        d *= 4
    ue = sorted(edges_u)
    nodes_u = [(a+(b-a)*g, (b-a)*w) for a, b in zip(ue, ue[1:]) for g, w in zip(G, W)]
    contributions = []
    for u, wu in nodes_u:
        g = lambda h: hi(u+h) - LO(u)
        hmax = brentq(g, 0., 1.-u) if g(1.-u) < 0 else 1.-u
        edges = {0., hmax} | {kk-u for kk in kinks if 0 < kk-u < hmax}
        x = 1/density
        while x < hmax:
            edges.update([x, hmax-x])
            x *= 4
        edges = sorted(e for e in edges if 0 <= e <= hmax)
        for left, right in zip(edges, edges[1:]):
            H = (left+(right-left)*G)[:, None, None]
            wh = ((right-left)*W)[:, None, None]
            high = hi(u+H)
            kmax = np.minimum(high-LO(u), 65/(density*H))
            breaks = [0*H, kmax] + [np.minimum(kmax, z/(density*H)) for z in [3., 12., 32.]]
            breaks = np.sort(np.stack(breaks), axis=0)
            for ka, kb in zip(breaks, breaks[1:]):
                if np.all(kb == ka):
                    continue
                K = ka+(kb-ka)*G[None, :, None]
                wk = (kb-ka)*W[None, :, None]
                lower = np.maximum(LO(u), LO(u+H)-K)
                upper = np.minimum(hi(u), high-K)
                width = np.maximum(upper-lower, 0.)
                V = lower+width*G[None, None, :]
                weight = wu*wh*wk*width*W[None, None, :]
                m = 1+(u+H/2)*(V+K/2)
                z = density*H*K*m
                fpair = (1+u*V)*(1+(u+H)*(V+K))
                contributions.append(np.sum(weight*fpair*np.exp(-z)*(-2+4*z-z*z)))
    return 2*density*(volume+density*math.fsum(contributions))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--order", type=int, default=28)
    ap.add_argument("--densities", type=int, nargs="+", default=[256, 1024, 4096, 16384])
    a = ap.parse_args()
    print("lens density mean limit error density*error/log(density)")
    for name in ["smooth", "kinked"]:
        L = limit(name)
        for lam in a.densities:
            e = mean(name, lam, a.order)
            print(name, lam, f"{e:.7f}", f"{L:.7f}", f"{e-L:+.7f}", f"{lam*(e-L)/math.log(lam):+.4f}")
