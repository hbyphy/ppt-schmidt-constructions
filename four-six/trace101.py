"""Exact checker for the real 5 by 5 state of trace 101.

Only the Python standard library is needed. The support certificate
works over F_5 and the rank-three ensemble uses a contraction.
The numerical inverse is merely a proposal, checked using integers.
"""
from itertools import combinations, combinations_with_replacement as multi
from itertools import permutations, product
from math import prod, isqrt
import json
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Use an interpreter with assertions enabled")

root = Path(__file__).resolve().parent
P = 5
N = range(9)
M = range(5)
raw = json.loads((root/"trace101.json").read_text())
Z = raw["Z"]
U, V = raw["U"], raw["V"]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def affine(x):
    return [[dot(x,[z[i][j] for z in Z]) for j in M] for i in M]


def matrix():
    assert len(Z) == 9
    for z in Z:
        assert len(z) == 5 and all(len(row) == 5 for row in z)
        assert all(type(t) is int and abs(t)<=2 for row in z for t in row)
    A = [[z[i][j] for z in Z] for i in M for j in M]
    R = [[dot(u,v) for v in A] for u in A]
    assert sum(R[i][i] for i in range(25)) == 101
    for i,j,k,l in product(M,repeat=4):
        assert R[5*i+j][5*k+l] == R[5*i+l][5*k+j]
    print("Nine integer columns, trace 101 and partial transpose invariance PASS")


def mon(d):
    return list(multi(N,d))


def minor(M0,rows,cols):
    return [[M0[i][j] for j in cols] for i in rows]


def sign(p):
    return (-1)**sum(i>j for i,j in combinations(p,2))


def det(A):
    return sum(sign(q)*prod(row[j] for row,j in zip(A,q))
               for q in permutations(range(len(A))))


def cubics():
    indices = {t:i for i,t in enumerate(mon(3))}
    triples = [(a,b,c,indices[tuple(sorted((a,b,c)))]) for a,b,c in product(N,repeat=3)]
    for (i,j,k),J in product(combinations(M,3),repeat=2):
        row = [0]*165
        for x,y,z in permutations(J):
            s = sign((x,y,z))
            for a,b,c,d in triples:
                row[d] += s*Z[a][i][x]*Z[b][j][y]*Z[c][k][z]
        yield [t % P for t in row]


def kernel(rows,n):
    """Right kernel, one vector per free column. Little-endian base 256
    encodes each row. Nonnegative lane sums are <= P*(P-1), hence <256.
    Python ints have no word-size truncation. Reduction acts on bytes.
    """
    assert P == 5
    reduce = bytes(i%P for i in range(256))
    piv = {}
    for row in rows:
        assert len(row)==n and all(0<=v<P for v in row)
        b = bytes(row)
        while True:
            j = n - len(b.lstrip(b'\x00'))
            if j==n:
                break
            a = int.from_bytes(b,'little')
            if j in piv:
                b = (a+(P-b[j])*piv[j]).to_bytes(n,'little').translate(reduce)
            else:
                b = (pow(b[j],-1,P)*a).to_bytes(n,'little').translate(reduce)
                assert b[j] == 1
                piv[j] = int.from_bytes(b,'little')
                break
        if len(piv)==n:
            break
    eq = [(j,piv[j].to_bytes(n,'little')) for j in sorted(piv,reverse=True)]
    for i in range(n):
        if i in piv:
            continue
        v = [0]*n
        v[i] = 1
        for j,row in eq:
            v[j] = -dot(row,v)%P
        yield v


def fourth():
    inv = {t:i for i,t in enumerate(mon(4))}
    for c in cubics():
        for j in N:
            v = [0]*len(inv)
            for t,x in zip(mon(3),c):
                v[inv[tuple(sorted(t+(j,)))]] = x
            yield v


def step(K,d):
    """Multiplication by a variable, computed on the dual quotient."""
    idx = {t:i for i,t in enumerate(mon(d))}
    order = mon(d+1)
    w = len(K)

    def rows():
        for t in order:
            for j in range(1,d+1):
                if t[j]==t[j-1]:
                    continue
                s = idx[t[1:]]
                h = idx[t[:j]+t[j+1:]]
                v = [0]*(9*w)
                for a,k in enumerate(K):
                    v[w*t[0]+a]=k[s]
                    v[w*t[j]+a]=(-k[h])%P
                yield v

    for coeff in kernel(rows(),9*w):
        out = [sum(coeff[t[0]*w+a]*k[idx[t[1:]]] for a,k in enumerate(K))%P
               for t in order]
        assert any(out)
        yield out


def support():
    K = list(kernel(fourth(),len(mon(4))))
    dims = [len(K)]
    for d in range(4,7):
        K = list(step(K,d))
        dims.append(len(K))
    assert dims == [45,9,1,0]
    print("Dual quotient dimensions in degrees 4..7 over F_5",dims)
    print("All nonzero complex range vectors have rank at least three.")


def system(Y,D):
    F, J = [], []
    for k,(c,P0,Q0) in enumerate(zip(Y,U,V,strict=True)):
        assert len(P0)==len(Q0)==3
        assert len(set(P0)&set(M))==len(set(Q0)&set(M))==3
        A = affine(c)
        assert 4*abs(det(minor(A,P0,Q0))) > D**3
        for i in sorted(set(M)-set(P0)):
            for j in sorted(set(M)-set(Q0)):
                R,C = P0+[i],Q0+[j]
                B = minor(A,R,C)
                F.append(det(B))
                row = [0]*81
                for a,z in enumerate(Z):
                    W = minor(z,R,C)
                    row[9*k+a] = sum(det(B[:q]+[W[q]]+B[q+1:]) for q in range(4))
                J.append(row)
    T = list(zip(*Y))
    for i,j in multi(N,2):
        F.append((dot(T[i],T[j])-int(i==j)*D*D)*D*D)
        row = [0]*81
        for k in N:
            row[9*k+i]+=Y[k][j]*D**2
            row[9*k+j]+=Y[k][i]*D**2
        J.append(row)
    assert len(F)==len(J)==81
    return F,J  # denominators D^4 and D^3


def propose(J,D):
    # Gaussian elimination in floating point. No test relies on accuracy.
    n = 81
    T = [[x/D**3 for x in row]+[float(i==j) for j in range(n)]
         for i,row in enumerate(J)]
    for k in range(n):
        p = max(range(k,n),key=lambda i:abs(T[i][k]))
        T[k],T[p]=T[p],T[k]
        a = T[k][k]
        T[k]=[x/a for x in T[k]]
        for i in range(n):
            if i!=k:
                v = T[i][k]
                T[i]=[x-v*y for x,y in zip(T[i],T[k])]
    return [[round(x*2**36) for x in row[n:]] for row in T]


def exact_bounds(Y,D,verbose=True):
    F,J=system(Y,D)
    B=propose(J,D)
    L=2**36*D**3
    norm=sum(dot(row,row) for row in B)
    err=sum((dot(row,col)-int(i==j)*L)**2
            for i,row in enumerate(J) for j,col in enumerate(zip(*B)))
    assert norm < (128*2**36)**2 and 4*err < L**2
    if verbose:
        print("Nine pivot determinants above 1/4 in modulus, inverse multiplier norm below",
              isqrt(norm)//2**36+1)
        print("Squared residual of Jacobian times multiplier below 1/4")
    return F,B


def refine():
    # Optional. Reconstruct the short dyadic frame from a binary64 seed.
    D0 = 1<<raw['bits']
    D1 = 1<<90
    Y = [[x*(D1//D0) for x in y] for y in raw['frame']]
    for _ in range(3):
        F,B=exact_bounds(Y,D1,False)
        s=D1**3 * 2**36
        for a,row in enumerate(B):
            Y[a//9][a%9] -= (dot(row,F)+s//2)//s
    raw['bits']=90
    raw['frame']=Y
    (root/"trace101.json").write_text(json.dumps(raw,separators=(',',':'))+'\n')


def ensemble():
    D=1<<raw['bits']
    Y=raw['frame']
    assert len(Y)==9 and all(len(row)==9 and all(type(u) is int for u in row) for row in Y)
    assert sum(dot(row,row) for row in Y) < 16*D**2
    F,B=exact_bounds(Y,D)
    assert dot(F,F)*2**120 < D**8
    assert 6*12*11**2*55**2+2<2**25
    assert 256*(2**24+2**25)<2**42
    assert 256*2**25<2**42 and 8*3*11*55**2<2**42
    print("Polynomial residual below 2^-60. Contraction at radius 2^-42 PASS.")
    print("A nine-term real rank-three ensemble exists by the stated contraction.")


if __name__=="__main__":
    if sys.argv[1:]==["--refine"]:
        refine()
    else:
        assert not sys.argv[1:]
    matrix()
    support()
    ensemble()
