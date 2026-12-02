"""Seeded sampling check for conditional thinning on a flat unit diamond."""
import numpy as np

def action(rank, p):
    n = len(rank)
    if n == 0:
        return 0.
    ids = np.arange(n)
    # Prefix counts give the number in every open coordinate rectangle.
    grid = np.zeros((n+1,n+1),dtype=np.int32)
    grid[ids+1,rank+1]=1
    np.cumsum(grid,axis=0,out=grid)
    np.cumsum(grid,axis=1,out=grid)
    i,j=np.nonzero((ids[:,None]<ids)&(rank[:,None]<rank))
    k = grid[j,rank[j]]-grid[i+1,rank[j]]-grid[j,rank[i]+1]+grid[i+1,rank[i]+1]
    if p == 1:
        return 2*(n-2*np.count_nonzero(k==0)+4*np.count_nonzero(k==1)-2*np.count_nonzero(k==2))
    q=1-p
    weights=q**k*(-2+4*k*p/q-k*(k-1)*(p/q)**2)
    return 2*p*n+2*p*p*weights.sum()

if __name__=="__main__":
    rng=np.random.default_rng(75321)
    reps=900
    K=8
    print("rho effective_density replicates sample_mean sample_sd mean_se z_from_exact_mean")
    for rho in [32,64,128,256]:
        results=np.empty(reps)
        for rep in range(reps):
            n=rng.poisson(rho)
            rank=rng.permutation(n)
            results[rep]=action(rank,K/rho)
        sd=results.std(ddof=1)
        se=sd/np.sqrt(reps)
        exact=2*(1-np.exp(-K))
        print(rho,K,reps, *(f"{v:.6f}" for v in [results.mean(),sd,se,(results.mean()-exact)/se]))
