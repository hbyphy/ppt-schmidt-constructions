"""Rational PPT states with prescribed support and Schmidt numbers.
Python 3 standard library. No algebra package, optimizer or external data.
Use --write only to create or refresh a certificate.
"""
from pathlib import Path
from itertools import product
from math import comb, isqrt
import argparse
import json
import random
import sys
if not __debug__:raise ValueError("do not use -O")
if hasattr(sys,'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
BASE=Path(__file__).resolve().parent

def prime(x):
    return x>1 and all(x%j for j in range(2,isqrt(x)+1))

def products(P,Q):
    m,n=len(P[0]),len(Q[0])
    polys=[]
    for a,b in product(P,Q):
        z=[0]*(m+n-1)
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b):
                    z[i+j]+=x*y
        polys.append(z)
    return polys

def pivots(rows,p):
    """Indices of independent rows over the indicated prime field."""
    basis={}
    sel=[]
    for i,z in enumerate(rows):
        v=[x%p for x in z]
        for j,a in enumerate(v):
            if not a:continue
            if j in basis:
                v=[(x-a*y)%p for x,y in zip(v,basis[j])]
            else:
                u=pow(a,-1,p)
                basis[j]=[u*x%p for x in v]
                sel.append(i)
                break
    return sel

def choose(m,n,k,seed=1703):
    a,b=m-k+1,n-k+1
    L=m+n-1
    assert min(m,n)>=k>=2 and a*b>=L
    rng=random.Random(seed)
    def grid(l):
        return [[rng.randint(-l,l) for _ in range(m)] for _ in range(a)],[
            [rng.randint(-l,l) for _ in range(n)] for _ in range(b)]
    # Practical accelerator only. Completeness uses a deterministic finite
    # grid and a prime not dividing a nonzero maximal minor, as in the proof.
    for case in range(400):
        p=max(m,n)+1
        while not prime(p):p+=1
        P,Q=grid(1+case//50)
        if len(pivots(products(P,Q),p))==L:return P,Q,p
    import itertools
    for case in itertools.product(range(L+1),repeat=m*a+n*b):
        P=[case[i:i+m] for i in range(0,m*a,m)]
        Q=[case[i:i+n] for i in range(m*a,m*a+n*b,n)]
        d=products(P,Q)
        # The number of tested primes is bounded by a Hadamard bound.
        p=max(m,n)
        bound=(L**4)**L
        seen=1
        while seen<=bound:
            p+=1
            if prime(p):
                seen*=p
                if len(pivots(d,p))==L:return P,Q,p
    raise AssertionError("spanning lemma violated")

def prepare(m,n,k,s,P,Q,p):
    assert min(m,n)>=k>=2
    r=k-1
    a,b=m-r,n-r
    L=m+n-1
    assert L<=s<=a*b and prime(p) and p>max(m,n)
    assert len(P)==a and len(Q)==b
    assert all(len(v)==d and all(type(z)==int for z in v)
               for Y,d in [(P,m),(Q,n)] for v in Y)
    PQ=products(P,Q)
    J=pivots(PQ,p)
    assert len(J)==L
    extra=[i for i in range(a*b) if i not in J][:s-L]
    # D_j(h) = D_j(0) + h E_j + h^2 H_j.
    d=m*n
    C=[[0]*d for _ in range(s)]
    E=[[0]*d for _ in range(s)]
    H=[[0]*d for _ in range(s)]
    for v,row in enumerate(PQ):
        i,j=divmod(v,b)
        for l in range(k):
            w=(-1)**l*comb(r,l)
            idx=(r-l+i)*n+j+l
            for t,val in enumerate(row):C[t][idx]+=w*val
            if v in extra:C[L+extra.index(v)][idx]+=w
    for i in range(m):
        for j in range(n):
            idx=i*n+j
            H[i+j][idx]=1
            if j<b:
                for t,val in enumerate(Q[j]):E[i+t][idx]+=val
            if i>=r:
                for t,val in enumerate(P[i-r]):E[j+t][idx]+=val
    assert len(pivots(C,p))==s
    return C,E,H

def columns(m,n,k,s,P,Q,p,h):
    assert h>0 and h%p==0
    C,E,H=prepare(m,n,k,s,P,Q,p)
    return [[c+h*(e+h*a) for c,e,a in zip(row,re,rh)]
            for row,re,rh in zip(C,E,H)]

def scale_exps(m,n,k,s):
    center=(m+n-2)//2
    return [(j-center)**2 if j<m+n-1 else 0 for j in range(s)],[
        (i+j-center)**2 for i in range(m) for j in range(n)]

def density(m,n,k,s,P,Q,p,h):
    A=columns(m,n,k,s,P,Q,p,h)
    w,z=scale_exps(m,n,k,s)
    T=list(zip(*[[x<<e for x in y] for e,y in zip(w,A)]))
    def dot(v,u):return sum(x*y for x,y in zip(v,u))
    return [[dot(v,u) for u in T] for v in T]

def certify(m,n,k,s,P,Q,p,h):
    # Check D R^Gamma D strictly diagonally dominant, using a common
    # power of two to clear all denominators.
    R=density(m,n,k,s,P,Q,p,h)
    w,z=scale_exps(m,n,k,s)
    D=[1<<(max(z)-x) for x in z]
    min_margin=None
    tr=0
    for i,j in product(range(m),range(n)):
        q=i*n+j
        t=R[q][q]
        tr+=t
        gap=t*D[q]
        for u,v in product(range(m),range(n)):
            if u!=i or v!=j:
                gap-=abs(R[i*n+v][u*n+j])*D[u*n+v]
        if gap<=0:return None
        diff=D[q]*gap
        if min_margin is None or min_margin>diff:min_margin=diff
    return dict(trace=tr,min_margin=min_margin,diagonal_exponent=max(z))

def run(m,n,k,s=None,seed=1703):
    s=s or m+n-1
    P,Q,p=choose(m,n,k,seed)
    kw=dict(m=m,n=n,k=k,s=s,P=P,Q=Q,p=p)
    w,z=scale_exps(m,n,k,s)
    # h=p*2^a tends to zero in inverse scale while staying zero mod p.
    high=max(w)+10
    while not certify(**kw,h=p<<high):high=2*high+1
    lo=-1
    while lo+1<high:
        mid=(lo+high)//2
        if certify(**kw,h=p<<mid):high=mid
        else:lo=mid
    return dict(**kw,h=p<<high)

def summarize(kw,write=False):
    data=certify(**kw)
    assert data and data['min_margin']>0 and data['trace']>0
    kw=dict(kw,checks=data)
    m,n,k,s,p,h=[kw[j] for j in ("m","n","k","s","p","h")]
    name=f"state-{m}-{n}-k{k}-s{s}.json"
    assert m+n-1<=s<=(m-k+1)*(n-k+1)
    print(name,"mod",p,"h",h,"trace bits",data['trace'].bit_length(),
          "PT SDD: PASS, birank",(s,m*n),"min SR",k,"pair",(k,2),flush=True)
    if write:
        (BASE/'certificates').mkdir(exist_ok=True)
        (BASE/'certificates'/name).write_text(json.dumps(kw,indent=1)+'\n')
    return kw
def read(path):
    kw=json.loads(Path(path).read_text())
    checks=kw.pop("checks")
    assert summarize(kw)['checks']==checks

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("dimensions",nargs="*",type=int)
    parser.add_argument("--write",action="store_true")
    parser.add_argument("--verify",action="store_true")
    opt=parser.parse_args()
    if opt.verify:
        files=sorted((BASE/'certificates').glob("state-*.json"))
        assert files
        for f in files:read(f)
    elif opt.dimensions:
        summarize(run(*opt.dimensions),opt.write)
    else:
        for dims in [(3,4,2),(4,7,3),(5,5,3),(5,6,3,12),(5,10,4),
                     (6,6,3,16),(6,13,5),(8,8,5),(13,13,9)]:
            summarize(run(*dims),opt.write)
