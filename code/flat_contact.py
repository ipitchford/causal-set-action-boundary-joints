"""Flat infinite-contact lens. Densities are specified by T = log(sqrt(lambda)).

Quadrature of the finite-density Dawson formula after the exact inverse-map
substitution is compared with integration in the original spatial coordinate.
All reported values are the mean divided by its predicted leading asymptote.
"""
from math import exp, log, pi, sqrt
from scipy.integrate import quad
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tangency_check import real_kernel  # noqa: E402


def inverse_map(w, order):
    """Left spatial coordinate given w = -log F, with kappa = 1."""
    v = w ** (-1 / order)
    return 2 * v / (1 + sqrt(max(0, 1 - 4 * v)))


def inverse_integral(log_scale, order):
    """Use y = log(sqrt(lambda) F). T>=100 for the cases reported."""
    exponent = 1 + 1 / order
    normalisation = 4 / pi ** 1.5

    def integrand(y):
        w = log_scale - y
        return (real_kernel(exp(y)) * (log_scale / w) ** exponent
                / sqrt(1 - 4 * w ** (-1/order)))

    # All tabulated T satisfy T-4**order >= 84. For y < -50, |H(exp y)|
    # is <= C exp(y). For y > 35 it is <= C exp(-3y), and the endpoint
    # singularity is integrable. Omitted terms are below displayed accuracy.
    return normalisation * sum(quad(integrand, a, b, epsabs=1e-13,
                                    epsrel=1e-12)[0] for a, b in
                               [(-50, -4), (-4, 0), (0, 4), (4, 35)])


def spatial_integral(log_scale, order):
    """Original spatial coordinate. Insert known breakpoints for narrow peaks."""
    exponent = 1 + 1 / order

    def integrand(u):
        if u == 0:
            return 0
        y = log_scale - (u * (1-u)) ** (-order)
        if y < -740 or y > 240:
            return 0
        return real_kernel(exp(y))

    left = [inverse_map(log_scale - y, order) for y in (-50,-12,-3,0,2,5,12,35)
            if log_scale - y > 4 ** order]
    intervals = left
    # The same exponentially small tails as in inverse_integral are omitted.
    integral = sum(quad(integrand, a, b, epsabs=1e-24, epsrel=2e-11,
                        limit=150)[0] for a,b in zip(intervals, intervals[1:]))
    return 4 * order * log_scale ** exponent * integral / pi ** 1.5


if __name__ == "__main__":
    print("order,log_sqrt_density,inverse_map_ratio,spatial_ratio")
    for order in (1,2):
        for t in (100,1000,10000,1000000):
            r1, r2 = inverse_integral(t,order), spatial_integral(t,order)
            print(f"{order},{t},{r1:.10f},{r2:.10f}")
            if not abs(r1-r2) < 3e-9:
                raise SystemExit('flat_contact: representations disagree')
