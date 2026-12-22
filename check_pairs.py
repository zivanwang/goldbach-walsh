"""Positive moment certificates on actual Goldbach supports, using integer verification.
Float64 is used only to propose an approximate inverse and approximate weights.
Run with python -B check_pairs.py. Requires numpy, no network.
"""
import os, sys
for env in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[env]='1'
import numpy as np
import math

def guard():
    # This standalone script has no service or data-file dependencies.
    if not __debug__: raise RuntimeError('Assertions are required')

def table(N):
    a=bytearray([1])*N
    a[:3]=b'\x00\x00\x00'
    a[4::2]=bytes((N-3)//2)
    for p in range(3,math.isqrt(N-1)+1,2):
        if a[p]: a[p*p::2*p]=bytes(1+(N-1-p*p)//(2*p))
    return a


from itertools import combinations
def fwht(a):
    x=a.copy()
    h=1
    while h<x.size:
        y=x.reshape(-1,h*2)
        u=y[:,:h].copy()
        y[:,:h]+=y[:,h:]
        y[:,h:]=u-y[:,h:]
        h*=2
    return x
def input_data(n,t):
    b=n.bit_length()-3
    prime=np.frombuffer(table(n+1),np.uint8)
    p=2*np.arange(1<<b)+1
    a=(prime[p]*prime[n-p]).astype(np.int64)
    masks=np.array([sum(1<<i for i in j)for d in range(t+1)for j in combinations(range(b),d)])
    u=fwht(a)
    G=u[np.bitwise_xor.outer(masks,masks)]
    return a,masks,G

H=1<<36

def propose(a,m,G):
    inv=np.linalg.inv(G.astype(np.float64))
    A=np.rint(H*inv)
    w=a.astype(np.float64)
    for step in range(16):
        e=fwht(w)[m]
        e[0]-=int(a.sum())
        z=np.zeros(len(a))
        z[m]=inv@e
        w=(w-fwht(z))*a
        if w[a>0].min()>.01:break
        w=np.maximum(.04,w)*a
    else:raise ArithmeticError('no positive candidate')
    assert np.all(np.isfinite(A)) and np.all(np.isfinite(w))
    assert np.abs(A).max()<2**49 and np.abs(w).max()<1024
    W=np.rint(H*w).astype(np.int64)
    return A.astype(np.int64),W,step

def maxabs(Z):
    return max(abs(int(Z.min())),abs(int(Z.max())))

def check(n,t,A,W):
    # Rebuild the supports and all data used in the proof.
    assert 65536<=n<=2**21 and n%2==0 and t in (2,3)
    a,m,G=input_data(n,t)
    size=int(a.sum())
    d=len(m)
    assert W.dtype==A.dtype==G.dtype==np.int64
    assert W.shape==a.shape and A.shape==G.shape==(d,d)
    assert maxabs(G)==size and np.all(W[a==0]==0)
    assert d*(d*size*maxabs(A)+H)<2**63
    # Bounds apply to all partial sums in the matrix product and column norms.
    E=G@np.asfortranarray(A)
    E[np.diag_indices(d)]-=H
    rho=int(np.abs(E).sum(axis=0).max())
    K=int(np.abs(A).sum(axis=0).max())
    assert d*(size*maxabs(W)+size*H)<2**63
    r=fwht(W)[m]
    r[0]-=size*H
    residual=int(np.abs(r).sum())
    low=int(W[a>0].min())
    assert rho<H and low*(H-rho)>K*residual
    # Stable integer thresholds for replay with different numerical libraries.
    assert 4*rho<=H and K<=H and residual<=10**6 and low>=H//100
    print('n, t, rho, K, residual, min =',n,t,rho,K,residual,low,flush=True)
    return dict(n=n,t=t,b=n.bit_length()-3,points=size,equations=d,
                H=H,rho_at_most=H//4,K_at_most=H,residual_at_most=10**6,
                min_at_least=H//100)

def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    if sys.argv[1:]: raise ValueError('Run python check_pairs.py without arguments')
    out=[]
    for n,t in [(65536,2),(262144,2),(1048576,2),(1048576,3),(1048740,3)]:
        guard()
        a,m,G=input_data(n,t)
        A,W,steps=propose(a,m,G)
        print('repairs',steps,flush=True)
        out.append(check(n,t,A,W))
    print('All five certificates passed.')
if __name__=='__main__':main()
