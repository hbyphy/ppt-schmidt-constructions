"""A quantitative certificate for the Hankel completion obstruction.
Only Python 3.9+ standard library. Every pivot and norm bound is rational.
"""
from itertools import combinations, combinations_with_replacement, product
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache
import argparse, json
if not __debug__:raise RuntimeError('Enable assertions')
BASE=Path(__file__).resolve().parent
SUPPORT={9: [(1,3),(2,0),(3,5),(6,4)],
         10:[(2,0),(2,7),(3,2),(4,6),(5,3),(7,1)]}

@lru_cache(None)
def C(p,a):
    return tuple(combinations(range(p),a))

def idx_sign(I):
    if len(set(I))<len(I):return None,0
    return tuple(sorted(I)),(-1)**sum(a>b for a,b in combinations(I,2))

def equations(p,S):
    # e_i denote the coefficient forms. First exterior square J,
    # then all coefficients of the alternating divided difference T_l.
    B={I:j for j,I in enumerate(C(p,4))}
    R=[]
    def add(terms,k):
        for U in C(p,4-k):
            w=[0]*len(B)
            for I in terms:
                J,z=idx_sign(I+U)
                if z:w[B[J]]+=z
            R.append(w)
    add(S,2)
    for l in range(p-1):
        terms=[(i,j+1+v,l-v) for i,j in S for v in range(l+1) if j+1+v<p]
        add(terms,3)
    return R

def rref(A):
    # Exact row operations, with a separate record of each combination.
    r=len(A); n=len(A[0])
    M=[[Q(v) for v in row]+[Q(i==j) for j in range(r)] for i,row in enumerate(A)]
    piv=[]
    for j in range(n):
        k=len(piv)
        idx=next((i for i in range(k,r) if M[i][j]),None)
        if idx is None:continue
        M[k],M[idx]=M[idx],M[k]
        z=M[k][j]; M[k]=[x/z for x in M[k]]
        for i,row in enumerate(M):
            if i!=k and row[j]:
                M[i]=[x-row[j]*w for x,w in zip(row,M[k])]
        piv.append(j)
    D=M[:len(piv)]
    assert all(not any(row[:n]) for row in M[len(piv):])
    return piv,[row[:n] for row in D],[row[n:] for row in D]

def norm(M):
    return max([Q(0)]+[sum(abs(v) for v in row) for row in M])

def kernel(R):
    piv,M,T=rref(R)
    n=len(R[0]); free=[j for j in range(n) if j not in piv]
    K=[[Q(i==j) for j in free] for i in range(n)]
    for i,row in zip(piv,M):
        K[i]=[-row[j] for j in free]
    assert all(sum(x*K[j][l] for j,x in enumerate(row) if x)==0
               for row in R for l in range(len(free)))
    return K,free,norm(T)

def pluecker(p,K):
    # Coordinates x = K w. Each equation is the coefficient list of
    # sum_j (-1)^j x_{I,j} x_{J\j} after expansion in w_i w_j, i <= j.
    B={I:j for j,I in enumerate(C(p,4))}
    d=len(K[0])
    MON={I:j for j,I in enumerate(combinations_with_replacement(range(d),2))}
    for I,J in product(C(p,3),C(p,5)):
        w=[Q(0)]*len(MON)
        for j,u in enumerate(J):
            U,z=idx_sign(I+(u,))
            if not z:continue
            a,b=K[B[U]],K[B[J[:j]+J[j+1:]]]
            for s,v in enumerate(a):
                if v:
                    for t,r in enumerate(b):
                        if r:w[MON[min(s,t),max(s,t)]]+=z*(-1)**j*v*r
        yield w

def select(rows):
    # Find independent equations efficiently. The selected rows are
    # subsequently inverted over Q, so selection is not part of the proof.
    q=10007;chosen=[];pivs={}
    for i,row in enumerate(rows):
        if any(x.denominator%q==0 for x in row):continue
        v=[x.numerator*pow(x.denominator,-1,q)%q for x in row]
        for j,w in pivs.items():
            if v[j]:v=[(x-v[j]*t)%q for x,t in zip(v,w)]
        if not any(v):continue
        j=next(j for j,t in enumerate(v) if t)
        u=pow(v[j],-1,q)
        pivs[j]=[t*u%q for t in v]
        chosen.append((i,row))
        if len(pivs)==len(row):break
    return chosen

def check(d):
    p=d-2;S=SUPPORT[d]
    assert len({i for i,j in S})==d-5 and len(S)<=6
    R=equations(p,S)
    # Compression of the larger equations to the trailing axes:
    # every small row is present, thanks to the two-place shift.
    full=equations(d,[(i+2,j+2) for i,j in S])
    J=[j for j,I in enumerate(C(d,4)) if min(I)>=2]
    restricted=[[row[j] for j in J] for row in full]
    assert all(r in restricted for r in R)
    assert norm(full)<=60
    K,F,M=kernel(R)
    assert M<=36
    print(f'd={d}, row count {len(R)}, columns {len(R[0])}, rank {len(R[0])-len(F)}, inverse row sum <= {M}')
    data={"d":d,"A":S,"linear_row_sum":str(M),"free_indices":F}
    if F:
        assert norm(K)==8
        data["kernel_row_sum"]=str(norm(K))
        E=select(pluecker(p,K))
        h=len(F)*(len(F)+1)//2
        assert len(E)==h
        piv,_,T=rref([row for _,row in E])
        assert piv==list(range(h))
        B=norm(T)
        print(f'quadratic rank {h}, inverse row sum < 2^{(B.numerator//B.denominator).bit_length()}')
        assert B<2048
        data['quadratic_rows']=[i for i,_ in E]
        data['quadratic_row_sum']=str(B)
    return json.loads(json.dumps(data))

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument('--write',action='store_true')
    opt=ap.parse_args()
    for d in (9,10):
        data=check(d)
        file=BASE/f"exterior-{d}.json"
        if opt.write:file.write_text(json.dumps(data,indent=2)+'\n')
        assert data==json.loads(file.read_text())
    print("Exact linear and Pluecker obstruction on both trailing spaces: PASS")
