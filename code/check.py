"""Deterministic checks for the curved causal-set action manuscript.
Run Python 3 with NumPy and SciPy. Pass --order 32 for the higher-order audit.
"""
import argparse
from itertools import combinations
import math

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad

def geometry(name):
    if name == "strip":
        return (lambda x: .3*x+.05*x*x, lambda x: 1.4+.4*x+.10*x*x)
    if name == "lens":
        return (lambda x: 1-x-.5*x*(1-x), lambda x: 1-x+.5*x*(1-x))
    return (lambda x: 0*x, lambda x: 1+0*x)

def reference(name, coupling):
    lo, hi = geometry(name)
    # Integral of d_u d_v log(1+coupling*u*v), with v integrated exactly.
    bulk = quad(lambda u: coupling*(hi(u)-lo(u)) /
                ((1+coupling*u*lo(u))*(1+coupling*u*hi(u))), 0, 1)[0]
    if name == "strip":
        length = sum(quad(lambda u: math.sqrt(2*(1+coupling*u*b(u))*db(u)),0,1)[0]
                     for b, db in [(lo, lambda u:.3+.1*u), (hi, lambda u:.4+.2*u)])
        return bulk, math.sqrt(math.pi/8)*length
    return bulk + (4 if name=="lens" else 2), 0.

def mean(name, density, coupling, order):
    lo, hi = geometry(name)
    G,W = leggauss(order)
    G,W = (1+G)/2, W/2
    volume = quad(lambda u:(hi(u)-lo(u))*(1+.5*coupling*u*(hi(u)+lo(u))),0,1)[0]
    contributions = []
    # Endpoint coordinates are (u,v) and (u+h,v+k). Truncate only where
    # exp(-density*h*k*m) <= exp(-65); the test metrics all have m >= 1.
    edges_u = {0., .5, 1.}
    d = 1/density
    while d < .5:
        edges_u.update([d,1-d])
        d *= 4
    ue = sorted(edges_u)
    nodes_u = [(a+(b-a)*g,(b-a)*w) for a,b in zip(ue,ue[1:]) for g,w in zip(G,W)]
    for u, wu in nodes_u:
        if name == "lens":
            root = (-1+math.sqrt(9-8*lo(u)))/2
            hmax = root-u
        else:
            hmax = 1-u
        edges = [0., hmax]
        x = 1/density
        while x < hmax:
            edges.extend([x,hmax-x])
            x *= 4
        edges = sorted(set(edges))
        for left, right in zip(edges,edges[1:]):
            H = (left+(right-left)*G)[:,None,None]
            wh = ((right-left)*W)[:,None,None]
            high = hi(u+H)
            kmax = np.minimum(high-lo(u), 65/(density*H))
            breaks = [0*H, kmax]
            if name == "strip":
                breaks = [0*H, np.minimum(kmax,lo(u+H)-lo(u)),
                          np.minimum(kmax,hi(u+H)-hi(u)), kmax]
            breaks.extend(np.minimum(kmax,z/(density*H)) for z in [3.,12.,32.])
            breaks = np.sort(np.stack(breaks),axis=0)
            for ka,kb in zip(breaks,breaks[1:]):
                if np.all(kb==ka):
                    continue
                K = ka+(kb-ka)*G[None,:,None]
                wk = (kb-ka)*W[None,:,None]
                lower = np.maximum(lo(u),lo(u+H)-K)
                upper = np.minimum(hi(u),high-K)
                width = np.maximum(upper-lower,0.)
                V = lower+width*G[None,None,:]
                weight = wu*wh*wk*width*W[None,None,:]
                m = 1+coupling*(u+H/2)*(V+K/2)
                z = density*H*K*m
                fpair = (1+coupling*u*V)*(1+coupling*(u+H)*(V+K))
                contributions.append(np.sum(weight*fpair*np.exp(-z)*(-2+4*z-z*z)))
    return 2*density*(volume+density*math.fsum(contributions))

def check_thinning():
    points = [(0,0),(1,3),(2,1),(3,5),(4,2),(5,4),(6,6)]
    def precedes(x,y):
        return x[0]<y[0] and x[1]<y[1]
    def counts(ps):
        return [sum(precedes(x,z) and precedes(z,y) for z in ps)
                for x in ps for y in ps if precedes(x,y)]
    coeff = [-2,4,-2]
    def raw(ps):
        return 2*(len(ps)+sum(coeff[k] for k in counts(ps) if k<3))
    for p in [.125,.5,1.]:
        direct = sum(p**r*(1-p)**(len(points)-r)*raw(sub)
                     for r in range(len(points)+1) for sub in combinations(points,r))
        analytic = 2*p*len(points)
        for n in counts(points):
            analytic += 2*p*p*sum(coeff[j]*math.comb(n,j)*p**j*(1-p)**(n-j)
                                      for j in range(min(n,2)+1))
        if not abs(direct-analytic)<1e-12:
            raise SystemExit(f'thinning check failed: {direct} {analytic}')
    print("Thinning check: all 128 subsets, three retention probabilities.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--order",type=int,default=24)
    parser.add_argument("--densities", type=int, nargs="+", default=[16,64,256,1024])
    parser.add_argument("--case", choices=["diamond","lens","strip"])
    args = parser.parse_args()
    check_thinning()
    print("case coupling density mean residual target error")
    for name,a in [("diamond",0.),("diamond",1.),("lens",1.),("strip",0.),("strip",1.)]:
        if args.case and name != args.case:
            continue
        target,lead = reference(name,a)
        for density in args.densities:
            result = mean(name,density,a,args.order)
            residual = result - lead*math.sqrt(density)
            print(name,a,density,*(f"{x:.9f}" for x in [result,residual,target,residual-target]))
            if name=="diamond" and not a:
                if not abs(result-2*(1-math.exp(-density)))<1e-6:
                    raise SystemExit('flat diamond check failed')
