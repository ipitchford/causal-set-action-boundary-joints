"""Interval (Arb) and exact-rational certification of the closed-form constants
quoted in the manuscript.

Every value is computed with ball arithmetic (python-flint / Arb) or exact
fractions. Each printed ball contains the true value; the check fails (exit 1,
no `assert`, so it also fails under python -O) if a ball does not contain the
decimal quoted in the manuscript to the stated number of digits.

Run: python certify_constants.py [--output constants.json]
"""
import argparse
import json
import sys
from fractions import Fraction

from flint import acb, arb, ctx

ctx.prec = 200
FAIL = []
OUT = {}


def record(name, ball, quoted=None, digits=None):
    """Store a ball; if `quoted` is given, require |ball - quoted| < 10^-digits."""
    s = ball.str(25, radius=True)
    OUT[name] = s
    status = ""
    if quoted is not None:
        q = arb(quoted)
        tol = arb(10) ** (-digits)
        ok = bool(abs(ball - q) < tol)
        status = "ok" if ok else "MISMATCH"
        if not ok:
            FAIL.append(name)
    print(f"{name:42s} {s}  {('quoted ' + quoted + ' ' + status) if quoted else ''}")


def W_hat(s):
    return -(s - 1) * (s - 2) * s.gamma()


# 1. Mellin transform of the kernel W(z) = (-2 + 4z - z^2) e^{-z}.
pi = arb.pi()
s = acb(arb(3) / 2)
record("W_hat(3/2) - sqrt(pi)/8", (W_hat(s) - acb(pi.sqrt() / 8)).real)
s = acb(arb(5) / 2)
record("W_hat(5/2) + 9 sqrt(pi)/16", (W_hat(s) + acb(9 * pi.sqrt() / 16)).real)
record("W_hat(3)", W_hat(acb(3)).real, "-4", 30)
# derivative: W_hat'(s) = -(2s-3) Gamma(s) - (s-1)(s-2) Gamma(s) psi(s)
s3 = arb(3)
dW3 = -(2 * s3 - 3) * s3.gamma() - (s3 - 1) * (s3 - 2) * s3.gamma() * s3.digamma()
record("W_hat'(3) - (4 gamma - 12)", dW3 - (4 * arb.const_euler() - 12))
# Direct check of the Mellin transform at s = 3/2: integrate z^{1/2} W(z) on [eps, 60] with Arb and
# enclose the two omitted pieces rigorously:
#   |int_0^eps| <= int_0^eps 3 z^{1/2} dz = 2 eps^{3/2}          (|W| <= 2+4z+z^2 <= 3 for z <= eps)
#   |int_60^inf| <= int_60^inf 2 z^{5/2} e^{-z} dz = 2 Gamma(7/2, 60) <= 2*60^{5/2} e^{-60}/(1 - 5/120)
#   (since z^2+4z+2 <= 2 z^2 for z >= 60, and Gamma(s,x) <= x^{s-1} e^{-x}/(1-(s-1)/x) for x > s-1).
eps = arb(10) ** -30
f = lambda z, a: z.sqrt(analytic=a) * (-2 + 4 * z - z * z) * (-z).exp()
I = acb.integral(f, acb(eps), 60).real
omitted = 2 * eps ** arb(1.5) + 2 * arb(60) ** arb(2.5) * (-arb(60)).exp() / (1 - arb(5) / 120)
mellin_diff = I + arb(0, omitted.upper()) - pi.sqrt() / 8
record("Mellin integral at 3/2 minus sqrt(pi)/8 (ball)", mellin_diff)
if not mellin_diff.contains(0):
    FAIL.append("Mellin integral at 3/2")

# 2. Tangential joint coefficient, Eq. (cusplimit), flat family c = p = f_j = 1, two joints.
for m in (2, 3, 4):
    sstar = (2 + (1 + arb(1) / m)) / 2
    Kj = arb(m) / (m + 1) * W_hat(acb(sstar)).real * (1 - sstar).gamma() ** 2 / (2 - 2 * sstar).gamma()
    quoted = {2: "2.27201407718"}.get(m)
    record(f"2 K_j, m={m}", 2 * Kj, quoted, 10 if quoted else None)
    if not bool(Kj > 0):
        FAIL.append(f"K_j positive m={m}")


# 3. Crossover function Phi_2(eta) = 4 int_0^inf H(eta y + y^2) dy at eta = 0, 1.
# H(z) = d/dz [z D(z/2)], D = Dawson.  With g = eta y + y^2 and integration by parts,
# Phi_2(eta) = 4 int_0^inf 2 g D(g/2) / (eta + 2y)^2 dy   (boundary terms vanish for eta > 0).
# Tail bound for y > Y (g/2 >= sqrt 3): 1 <= g D(g/2) <= 1 + 4/g^2 by the lemma below,
# so the tail lies in [4/(eta+2Y), 4/(eta+2Y) + 8/(5 Y^5)] (using g >= y^2, eta + 2y >= 2y).
def dawson(x, a):
    # Dawson's integral D(x) = x 1F1(1; 3/2; -x^2), evaluated by Arb with rigorous bounds
    return x * acb.hypgeom_1f1(-(x * x), 1, arb(3) / 2)


def phi2_ibp(eta, Y):
    eta = arb(eta)
    g = lambda y: eta * y + y * y
    F = lambda y, a: 8 * g(y) * dawson(g(y) / 2, a) / (eta + 2 * y) ** 2
    main = acb.integral(F, 0, Y).real
    tail_lo = 4 / (eta + 2 * arb(Y))
    tail_hi = tail_lo + arb(8) / (5 * arb(Y) ** 5)
    mid = (tail_lo + tail_hi) / 2
    rad = (tail_hi - tail_lo) / 2
    return main + mid + arb(0, rad.upper())


# Lemma behind the tail bound: for x >= sqrt(3), 1/(2x) <= D(x) <= 1/(2x) + 1/(2x^3).
# Proof. Let E(x) = int_0^x e^{t^2} dt, so D(x) = e^{-x^2} E(x).
#  Lower: phi(x) = e^{x^2}/(2x) - E(x) has phi'(x) = -e^{x^2}/(2x^2) < 0, so phi(x) <= phi(1) < 0
#  for x >= 1, i.e. D(x) > 1/(2x).
#  Upper: psi(x) = e^{x^2}(1/(2x) + 1/(2x^3)) - E(x) has psi'(x) = e^{x^2}(1/(2x^2) - 3/(2x^4)) >= 0
#  for x >= sqrt(3), so psi(x) >= psi(sqrt 3) > 0, i.e. D(x) < 1/(2x) + 1/(2x^3).
# The two signs phi(1) < 0 and psi(sqrt 3) > 0 are certified here.
x1 = arb(1)
x3 = arb(3).sqrt()
E = lambda x: acb.integral(lambda t, a: (t * t).exp(), 0, x).real
lower_sign = (x1 * x1).exp() / (2 * x1) - E(x1)            # must be <= 0
upper_sign = (x3 * x3).exp() * (1 / (2 * x3) + 1 / (2 * x3 ** 3)) - E(x3)  # must be >= 0
record("tail lemma: e/2 - int_0^1 e^{t^2} (<0)", lower_sign)
record("tail lemma: upper sign at sqrt3 (>0)", upper_sign)
if not (bool(lower_sign < 0) and bool(upper_sign > 0)):
    FAIL.append("tail lemma signs")

Y = 100  # g(Y)/2 >= sqrt(3) for eta in {0,1}
record("Phi_2(1)", phi2_ibp(1, Y), "1.9473759834", 9)
# eta = 0: Phi_2(0) equals the two-joint coefficient 2 K_j (m = 2) certified above.

# 4. Infinitely flat contact: I_0 = int_0^inf H(z)/z dz = pi^{3/2}/4; coefficient pi^{3/2}/a.
nu = arb(0)
I0 = (1 - nu) * arb(2) ** (nu - 2) * ((1 + nu) / 2).gamma() * (arb(1) / 2).gamma() * ((1 - nu) / 2).gamma() / (1 - nu / 2).gamma()
record("I_0 - pi^{3/2}/4", I0 - pi ** arb(1.5) / 4)

# 5. Accelerating wall example: int_0^1 (g')^2 du = 2/105 exactly for g = 1 + u^2(1-u)^2.
def poly_mul(p, q):
    r = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r
gp = poly_mul(poly_mul([Fraction(0), Fraction(2)], [Fraction(1), Fraction(-1)]), [Fraction(1), Fraction(-2)])  # 2u(1-u)(1-2u)
sq = poly_mul(gp, gp)
integral = sum(c / (i + 1) for i, c in enumerate(sq))
OUT["int (g')^2 (exact)"] = str(integral)
print('int_0^1 (dg/du)^2 du (exact rational)'.ljust(42), integral)
if integral != Fraction(2, 105):
    FAIL.append("2/105")
# sum C[d] = -(3 sqrt(pi)/4) * (1/32) * 2 walls * 16 * 2/105
sumC = -(3 * pi.sqrt() / 4) * (arb(1) / 32) * 2 * 16 * arb(2) / 105
record("sum C[d]", sumC, "-0.02532077", 8)
record("sum C[d] + sqrt(pi)/70", sumC + pi.sqrt() / 70)

# 6. Continuum limits used in the numerical table (metric f = 1 + u v).
def bulk(lo, hi, pieces):
    tot = arb(0)
    for a, b in pieces:
        tot += acb.integral(lambda u, an: (hi(u) - lo(u)) / ((1 + u * lo(u)) * (1 + u * hi(u))), a, b).real
    return tot
one = arb(1)
record("diamond limit 2 + log 2", 2 + arb(2).log(), "2.693147", 6)
lens = bulk(lambda u: 1 - u - u * (1 - u) / 2, lambda u: 1 - u + u * (1 - u) / 2, [(0, 1)]) + 4
record("curved lens limit", lens, "4.116719", 6)
kink = (bulk(lambda u: 1 - u - u * (1 - u) / 2, lambda u: 1 - u + u / 2, [(0, arb(1) / 2)])
        + bulk(lambda u: 1 - u - u * (1 - u) / 2, lambda u: 1 - u + (1 - u) / 2, [(arb(1) / 2, 1)]) + 4)
record("kinked lens limit", kink, "4.1415164", 7)
strip = bulk(lambda u: arb(3) / 10 * u + u * u / 20, lambda u: arb(14) / 10 + arb(4) / 10 * u + u * u / 10, [(0, 1)])
record("strip curvature term H_D", strip, "0.794771", 6)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--output")
    args = ap.parse_args()
    if args.output:
        with open(args.output, "w") as fh:
            json.dump(OUT, fh, indent=1, sort_keys=True)
            fh.write("\n")
    if FAIL:
        print("FAILED:", FAIL)
        sys.exit(1)
    print("certify_constants: ALL CHECKS PASSED")
