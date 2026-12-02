"""Finite-density check for a flat polynomial lens with two tangential joints.

The Mellin calculation uses a contour before the predicted tangency pole.
The direct calculation integrates the Poisson layer kernel in gap coordinates.
Run with Python and SciPy. All densities and coordinates use fixed area units.
"""
from cmath import exp as cexp
from math import exp, pi, sqrt
from scipy.integrate import quad
from scipy.special import beta, dawsn, gamma, loggamma


def symmetric_beta(z):
    return cexp(2 * loggamma(z) - loggamma(2 * z))


def mellin_mean(density, order=2):
    c = 1.6 if order == 2 else 1.5 + 0.2 / order

    def integrand(t):
        s = complex(c, t)
        kernel = -(s - 1) * (s - 2) * gamma(s)
        z = (symmetric_beta(1 - s) * symmetric_beta(1 + order * (3 - 2 * s))
             / ((2 - 2 * s) * (3 - 2 * s)))
        return (density ** (2 - s) * kernel * z).real

    return (2 / pi) * sum(quad(integrand, a, a + 2, epsabs=1e-10,
                                 epsrel=1e-12)[0] for a in range(0, 52, 2))


def direct_mean(density):
    def angular(t, q):
        z = density * q * q * t * (1 - t)
        return (-2 + 4 * z - z * z) * exp(-z)

    def radial(q):
        d = sqrt(max(0.0, 0.25 - sqrt(q)))
        overlap = (2 / 3) * d ** 3 - (8 / 5) * d ** 5
        inner = 2 * quad(angular, 0, 0.5, args=(q,), epsabs=2e-13,
                         epsrel=2e-12)[0]
        return q * overlap * inner

    return 2 * (density / 30 + density ** 2 * quad(radial, 0, 1 / 16,
                epsabs=3e-20, epsrel=4e-13, limit=300)[0])


def coefficient(order):
    s = (3 + 1 / order) / 2
    return (2 * order / (order + 1)
            * (-(s - 1) * (s - 2) * gamma(s)) * beta(1 - s, 1 - s))


def real_kernel(z):
    if z < 38:
        return z / 2 + (1 - z ** 2 / 2) * dawsn(z / 2)
    # Differentiate z D(z/2) term by term; large z would cancel in the formula above.
    if z > 1e75:
        return 0.0
    inv_z_sq = 1 / z ** 2
    coefficient = 1.0
    total = 0.0
    for k in range(1, 8):
        coefficient *= 2 * (2 * k - 1)
        total -= 2 * k * coefficient * inv_z_sq ** k / z
    return total


def crossover(eta, order=2):
    return 4 * quad(lambda y: real_kernel(eta*y + y**order),
                    0, float("inf"), epsabs=2e-12, epsrel=2e-12)[0]


def rescaled_dawson_mean(density, eta, order=2):
    # Evaluate in the boundary layer to resolve densities well above 10^6.
    scaling = density ** (1/(2*order))
    def integrand(y):
        t = y * (1-y/scaling)
        return real_kernel(eta*t + t**order)
    return 4 * quad(integrand, 0, scaling/2, epsabs=2e-11,
                    epsrel=2e-11, limit=300)[0]


if __name__ == "__main__":
    print(f"quadratic limit coefficient = {coefficient(2):.12f}")
    print("density,mellin_mean,mean_over_density_quarter,direct_mean")
    for n in [100, 1000, 10000, 100000, 10**6, 10**8, 10**12]:
        value = mellin_mean(n)
        direct = f"{direct_mean(n):.10f}" if n <= 100000 else ""
        print(f"{n},{value:.10f},{value/n**0.25:.10f},{direct}")
    print("eta,crossover,rescaled_dawson_1e8,rescaled_dawson_1e12")
    for eta in (0, 1, 4, 16):
        limit = crossover(eta)
        print(f"{eta},{limit:.10f},{rescaled_dawson_mean(10**8, eta):.10f},"
              f"{rescaled_dawson_mean(10**12, eta):.10f}")
    if not abs(crossover(0) - coefficient(2)) < 1e-10:
        raise SystemExit('tangency_check: crossover(0) != coefficient(2)')
    if not abs(rescaled_dawson_mean(10**8, 0) - mellin_mean(10**8)/100) < 1e-9:
        raise SystemExit('tangency_check: Dawson and Mellin representations disagree')
