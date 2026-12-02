"""Exact flat strip with null caps (Remark on corners): D = {0<=u<=1, u<=v<=u+2}, f = 1.
(1/2) E S = 2 lam + lam^2 int_0^1 (1-h)[2h^2 e^{-lam h^2} - (h+2)^2 e^{-lam h(h+2)}] dh.
Prints lam*(E S - sqrt(pi*lam)), which tends to -3/2 (no constant term). mpmath, 40 digits
(adaptive quadrature; not interval-certified). Exit 1 if the value is not within 1e-2 of -3/2 at lam=1e5.
"""
import sys
import mpmath as mp

mp.mp.dps = 40
last = None
for e in (3, 4, 5):
    lam = mp.mpf(10) ** e
    f = lambda h: (1 - h) * (2 * h * h * mp.e ** (-lam * h * h) - (h + 2) ** 2 * mp.e ** (-lam * h * (h + 2)))
    I = mp.quad(f, [0, 1 / mp.sqrt(lam), 10 / mp.sqrt(lam), mp.mpf(1) / 2, 1])
    ES = 2 * (2 * lam + lam ** 2 * I)
    last = (ES - mp.sqrt(mp.pi * lam)) * lam
    print(f"lambda=1e{e}  E S - sqrt(pi lambda) = {mp.nstr(ES - mp.sqrt(mp.pi*lam), 12)}  times lambda = {mp.nstr(last, 12)}")
if abs(last + mp.mpf(3) / 2) > 1e-2:
    print("strip_check: FAILED"); sys.exit(1)
print("strip_check: PASSED (constant term zero; next term -3/(2 lambda))")
