"""A second exact check of TRACE101.md using python-flint and NumPy.

Reads the printed word table. Over two other primes this uses independent
polarization of cubic determinants and elimination from degree three up.
Jacobian entries are evaluated by cofactors, inverse via ball arithmetic.
"""
from collections import Counter
from itertools import combinations, combinations_with_replacement as mon, permutations
from math import factorial, prod
from pathlib import Path
import json
import numpy as np
from flint import arb_mat, arb, nmod_mat, fmpz_mat, ctx
if not __debug__:
    raise RuntimeError("Please enable assertions")
path = Path(__file__).parent
data = json.loads((path/"trace101.json").read_text())
word = (path/'TRACE101.md').read_text().split('~~~')[1].split()
S = np.array([['-0+2'.index(x)-1 for x in a] for a in word],np.int64).reshape(9,5,5)
assert data['Z'] == S.tolist()
typeset=path/'trace101.tex'
if typeset.exists():
    import re
    assert re.findall(r'\\texttt\{([-+02]{5})\}',typeset.read_text().replace('{}',''))==word
R = S.reshape(9,-1).T @ S.reshape(9,-1)
assert fmpz_mat(R.tolist()).rank() == 9 and R.trace() == 101
assert np.array_equal(R.reshape(5,5,5,5),R.reshape(5,5,5,5).transpose(0,3,2,1))

def mono(k):
    return list(mon(range(9),k))


def coeff():
    val = {}
    I = np.array(list(combinations(range(5),3)))
    for k in (1,2,3):
        for t in mono(k):
            Z = S[list(t)].sum(axis=0)
            B = Z[I[:,None,:,None],I[None,:,None,:]]
            a,b,c = B.reshape(-1,3,3).transpose(1,0,2)
            val[t] = np.sum(a*np.cross(b,c),axis=-1)
    out = []
    for t in mono(3):
        z = prod(factorial(m) for m in Counter(t).values())
        W = val[t]-sum(val[q] for q in combinations(t,2))+sum(val[(k,)] for k in t)
        assert np.all(W%z==0)
        out.append(W//z)
    return np.array(out).T


def ker(M,p):
    A = nmod_mat((M%p).tolist(),p)
    V,d=A.nullspace()
    return np.array(V.tolist(),np.int64)[:,:d]


def test(p):
    K=ker(coeff(),p)
    assert K.shape==(165,65)
    dims = [65]
    for d in range(3,7):
        idx = {m:j for j,m in enumerate(mono(d))}
        order = mono(d+1)
        # Symmetry is enforced by alternating a pair of marked variables.
        e = [(a,b,idx[(tuple(sorted((b,)+v)))],idx[(tuple(sorted((a,)+v)))])
             for a,b in combinations(range(9),2) for v in mono(d-1)]
        z = K.shape[1]
        H=np.zeros((len(e),9,z),dtype=np.int64)
        a,b,j,k = np.array(e).T
        H[np.arange(len(e)),a]=K[j]
        H[np.arange(len(e)),b]=-K[k]
        V = ker(H.reshape(len(e),-1),p)
        dims.append(V.shape[1])
        if not V.shape[1]:
            break
        Q=V.reshape(9,z,-1)
        K=np.array([K[idx[t[:-1]]]@Q[t[-1]] for t in order])%p
    print('Prime',p,'kernel dimensions from degree 3',dims,flush=True)
    assert dims==[65,45,9,1,0]


def frame():
    ctx.prec = 224
    X = arb_mat(data['frame'])/(1<<data['bits'])
    H = X.transpose()*X
    assert H.trace()<16
    C = arb_mat(S.reshape(9,25).tolist())
    Y = X*C
    rows=[]
    residual=[]
    for k in range(9):
        u,v=data["U"][k],data["V"][k]
        def get(R,C):
            return arb_mat([[Y[k,5*i+j] for j in C]for i in R])
        assert abs(get(u,v).det())>arb(1)/4
        for i in sorted(set(range(5))-set(u)):
            for j in sorted(set(range(5))-set(v)):
                P,T=u+[i],v+[j]
                A=get(P,T)
                residual.append(A.det())
                cofac=arb_mat([[(-1)**(a+b)*get(P[:a]+P[a+1:],T[:b]+T[b+1:]).det()
                                for b in range(4)] for a in range(4)])
                row=[0]*81
                for n in range(9):
                    row[9*k+n]=sum(cofac[a,b]*int(S[n,h,l]) for a,h in enumerate(P) for b,l in enumerate(T))
                rows.append(row)
    for i,j in mon(range(9),2):
        residual.append(H[i,j]-int(i==j))
        rows.append([X[k,i]*int(t==j)+X[k,j]*int(t==i) for k in range(9) for t in range(9)])
    assert sum(x*x for x in residual)<arb(2)**-120
    J=arb_mat(rows)
    B=J.inv()
    b=(B.transpose()*B).trace()
    assert b<256**2
    print("Inverse Jacobian squared Frobenius norm",b.str(16))
    print("Frame residual and all pivot enclosures PASS")


if __name__=='__main__':
    for prime in 11,101:
        test(prime)
    frame()
