"""Integer witnesses to isolated moment obstructions on the full primes.
From the repository root run python -B check_isolation.py. Requires NumPy.
The named failures are outside the official order-two problem's range.
"""
import os
import sys
for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[name] = "1"

import itertools
import json
import math
from pathlib import Path
from functools import lru_cache

import numpy as np
from check_pairs import table

@lru_cache(maxsize=1)
def datasets(k,t):
 b=k-2
 n0=2**k
 sieve=np.frombuffer(table(n0*2+1),np.uint8)
 values=2*np.arange(n0//4)+1
 p=values[sieve[values]>0]
 u=np.array([1-2*((p>>(j+1))&1) for j in range(b)],dtype=np.int64)
 V=np.vstack([np.ones((1,len(p)),dtype=np.int64)]+[np.prod(u[list(I)],axis=0) for r in range(1,t+1)for I in itertools.combinations(range(b),r)])
 return sieve,p,V
def data(n,t):
 sieve,p,V=datasets(n.bit_length()-1,t)
 ok=sieve[n-p]>0
 return p[ok], V[:,ok]

def proposal(n,t,limit=900,slack=0.00005):
    """Douglas-Rachford iterations on the affine equations and a lower bound.
    None of the termination criteria here are accepted as proof.
    """
    _,M=data(n,t)
    d,m=M.shape
    V=M.astype(float)
    inv=np.linalg.inv(V@V.T)
    H=V.T@inv
    z=H[:,0]*m
    for _ in range(limit):
        y=np.maximum(z,slack)
        a=2*y-z
        r=V@a
        r[0]-=m
        c=H@r
        w=a-c
        if w.min()>=.000001:
            return inv,w
        z=y-c
    raise ArithmeticError("search exhausted, no conclusion")

def mag(x):
    return max(abs(int(x.min())),abs(int(x.max())))

def positive(n,t):
    inv,w=proposal(n,t)
    assert np.all(np.isfinite(w)) and np.all(np.isfinite(inv))
    assert mag(inv)<100 and mag(w)<10000
    scale=2**35
    T=np.rint(scale*inv).astype(np.int64)
    W=np.rint(scale*w).astype(np.int64)
    _,V=data(n,t)
    d,m=V.shape
    assert V.dtype==T.dtype==W.dtype==np.int64 and mag(V)==1
    assert T.shape==(d,d) and W.shape==(m,)
    assert d*(d*m*mag(T)+scale)<2**63
    assert d*m*(mag(W)+scale)<2**63
    # Character products are indexed by symmetric difference.
    b=n.bit_length()-3
    masks=np.array([sum(1<<j for j in S) for r in range(t+1)
                    for S in itertools.combinations(range(b),r)])
    x=(data(n,t)[0]-1)//2
    h=np.zeros(1<<b,dtype=np.int64)
    h[x]=1
    gap=1
    while gap<len(h):
        a=h.reshape(-1,2*gap)
        tmp=a[:,:gap].copy()
        a[:,:gap]+=a[:,gap:]
        a[:,gap:]=tmp-a[:,gap:]
        gap*=2
    G=h[np.bitwise_xor.outer(masks,masks)]
    assert mag(G)==m
    R=G@np.asfortranarray(T)
    R[np.diag_indices(d)]-=scale
    rho=int(np.abs(R).sum(axis=0).max())
    K=int(np.abs(T).sum(axis=0).max())
    error=V@W
    error[0]-=m*scale
    E=int(np.abs(error).sum())
    low=int(W.min())
    assert rho<scale and low*(scale-rho)>K*E, (n,t,low,rho,K,E)
    return m

def prime(x):
    return x>1 and all(x%p for p in range(2,math.isqrt(x)+1))

def negative(case):
    # No fitting or floating-point arithmetic. Check even the support with
    # independent trial division and rebuild each polynomial from the bits.
    n=case["n"]
    t=case["t"]
    b=n.bit_length()-3
    masks=[S for r in range(1,t+1) for S in itertools.combinations(range(b),r)]
    coeff=case["coefficients"]
    assert len(coeff)==len(masks) and all(type(c)==int for c in coeff)
    values=[]
    for x in range(1<<b):
        if prime(2*x+1) and prime(n-2*x-1):
            bits=[1-2*((x>>i)&1) for i in range(b)]
            values.append(sum(c*math.prod(bits[j] for j in S)
                              for c,S in zip(coeff,masks)))
    assert (len(values),min(values),max(values))==(case["points"],1,case["max_value"])
    assert len(values)==len(data(n,t)[0])

def main():
    if not __debug__:raise RuntimeError("Enable assertions")
    rows=json.loads(Path(__file__).with_name('separators.json').read_bytes())
    assert [(c["n"],c["t"],c["left"],c["right"]) for c in rows]==[(24476,2,8,8),(268904,3,10,14)]
    for c in rows:
        n,t=c["n"],c["t"]
        negative(c)
        assert positive(n,t-1)==c["points"]
        neighbors=[(n+2*j,positive(n+2*j,t)) for j in range(-c['left'],c['right']+1) if j]
        assert len(neighbors)==c["left"]+c["right"]
        print(n, 'fails at', t, 'passes at', t-1, 'neighbors certified',len(neighbors),flush=True)

if __name__=="__main__":main()
