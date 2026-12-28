"""Second proof check using validated complex balls. Python 3 and python-flint.
No NumPy. No routines shared with verify.py. See PROOF.md for constants.
The inverse of a positive Gram matrix encloses the sum of reciprocals
of squared singular values via its trace. Every inequality must be strict.
"""
from pathlib import Path
from itertools import combinations, combinations_with_replacement, product
from collections import Counter
from math import prod, factorial
from time import perf_counter
import json
import sys
import flint as f

if not __debug__:
    raise RuntimeError("Checks require assertions enabled")

f.ctx.prec = 176
f.ctx.threads = 3
Q, T = f.acb, f.acb_mat
if sys.argv[1:] not in ([],["--real"]):
    raise SystemExit("Usage: crosscheck.py [--real]")
REAL = bool(sys.argv[1:])
D = json.loads(Path(__file__).with_name("real.json" if REAL else "example.json").read_text())
assert D["binary_exponent"] == 52
start = perf_counter()


def read(name):
    return [[Q(x, y)/2**52 for x, y in row] for row in D[name]]


def adj(M):
    return M.transpose().conjugate()


def dot2(v):
    return sum(z.real*z.real + z.imag*z.imag for z in v)


def fro2(M):
    return dot2(M.entries())


def bob(i, j):
    # swap the second indices only
    return i-i%6+j%6, j-j%6+i%6


def partial(M):
    return T(24, 24, [M[bob(i,j)] for i in range(24) for j in range(24)])


def check_gram(H, label):
    # H is the Gram matrix of the tall operator. An enclosure of the
    # inverse exists only for an invertible matrix. Bound the inverse
    # of the operator itself by the Frobenius norm of its pseudoinverse.
    b = H.inv().trace().real
    assert b > 0 and b < 256**2, (label, b)
    if label:
        print(label, 'squared pseudoinverse norm', b.str(12),
              f'({perf_counter()-start:.1f} s)', flush=True)


def check(M, label=None):
    check_gram(adj(M)*M, label)


def col(v):
    return T(len(v), 1, v)


def tensor(u,v):
    return col([x*y for x in u for y in v])


def basis(n, k):
    return [Q(int(j == k)) for j in range(n)]


def eye(n):
    return T([basis(n,j) for j in range(n)])


def conj(v):
    return [z.conjugate() for z in v]


def chart(Z,u,v):
    psi = tensor(u,v)
    assert fro2(Z*psi) < f.arb(2)**-78
    columns = []
    for first, s in [(True,u),(False,v)]:
        # largest component by exact comparison on the binary inputs
        k = max(range(len(s)), key=lambda i:dot2([s[i]]))
        assert all(j == k or dot2([s[k]]) > dot2([s[j]]) for j in range(len(s)))
        for j in range(len(s)):
            if j == k:
                continue
            e = basis(len(s), j)
            w = tensor(e,v) if first else tensor(u,e)
            columns.append((Z*w).entries())
    check(T(columns).transpose())


def packed(M):
    # Moving the off-diagonal coordinates before the diagonal and
    # switching to lower entries is a signed coordinate permutation.
    return [x for i in range(24) for j in range(i) for x in
            (M[i,j].real, M[i,j].imag)] + [M[i,i].real for i in range(24)]


def augmented(X,Y,ps):
    # General directional products via actual matrix multiplication.
    rows = []
    for Z, first in [(X,True),(Y,False)]:
        for k,j in product(range(8),range(24)):
            for c in [Q(1),Q(0,1)]:
                U = T(8,24)
                U[k,j] = c
                W = adj(Z)*U + adj(U)*Z
                rows.append(packed(partial(W) if first else -W))
    rows.extend(packed(-v*adj(v)) for v in ps)
    assert len(rows) == 824 and len(rows[0]) == 576
    A = f.arb_mat(rows)
    check_gram(A.transpose()*A, 'augmented derivative')


def uniqueness(Z, pairs, name):
    rows = [eye(8).entries()]
    for u,v in pairs[:8]:
        first = [(Z*tensor(basis(4,j), v)).entries() for j in range(4)]
        last = [(Z*tensor(u, basis(6,j))).entries() for j in range(6)]
        for x,y in product(first,last):
            rows.append([a.conjugate()*b for a in x for b in y])
    assert len(rows) == 193
    check(T(rows), name+' uniqueness')


def support(Z, name):
    # Independent polarization, no determinant coefficient convolution.
    # Repeated forward differences recover the coefficient times
    # product of factorials of repeated indices.
    keys = lambda d:list(combinations_with_replacement(range(8),d))
    ev = {():[Q(0)]*80}
    minors = [[6*i+j for i in P for j in S]
              for P in combinations(range(4),3) for S in combinations(range(6),3)]
    for d in (1,2,3):
        for t in keys(d):
            V = [sum(Z[i,j] for i in t) for j in range(24)]
            ev[t] = [T(3,3,[V[j] for j in idx]).det() for idx in minors]
    coeff = []
    for t in keys(3):
        z = prod(factorial(h) for h in Counter(t).values())
        coeff.append([(ev[t][i]
                     -sum(ev[p][i] for p in combinations(t,2))
                     +sum(ev[(p,)][i] for p in t))/z for i in range(80)])
    # Compose the Gram matrix by shifting cubic degrees. Each block of
    # 80 rows has just 120 distinct monomial positions.
    C = T(coeff).transpose()
    assert C.nrows() == 80 and C.ncols() == 120
    W = adj(C)*C
    fifth = {k:i for i,k in enumerate(keys(5))}
    H = T(len(fifth),len(fifth))
    for q in keys(2):
        dest = [fifth[tuple(sorted(q+v))] for v in keys(3)]
        for (i,I),(j,J) in product(enumerate(dest),repeat=2):
            H[I,J] = H[I,J] + W[i,j]
    check_gram(H, name+' quintic minors')


def main():
    print('python-flint', f.__version__, 'working bits', f.ctx.prec)
    X, Y = T(read("X")), T(read("Y"))
    pairs = list(zip(read("a"), read("b"), strict=True))
    assert len(pairs) == 56
    if REAL:
        assert all(z.imag==0 for z in X.entries()+Y.entries())
        perm=[]
        for u,v in pairs:
            perm.append(pairs.index((conj(u),conj(v))))
        assert sum(i==v for i,v in enumerate(perm))==8
        assert all(perm[perm[i]]==i for i in range(56))
        print("Real Gram factors, conjugation involution with 8 fixed indices PASS")
    jp = [(u,conj(v)) for u,v in pairs]
    for Z, label in [(X,'X'),(Y,'Y')]:
        assert Z.nrows() == 8 and Z.ncols() == 24
        assert 7 < fro2(Z) < 9 and fro2(Z*adj(Z)-eye(8)) < f.arb(1)/64
        check(adj(Z), label+' adjoint')
    assert fro2(partial(adj(X)*X)-adj(Y)*Y) < f.arb(2)**-90
    for u,v in pairs:
        assert len(u) == 4 and len(v) == 6
        for z in [u,v]:
            assert 4*dot2(z) > 1 and 64*dot2(z) < 81
        chart(X,u,v)
        chart(Y,u,conj(v))
    print('Gram residual, 112 product residuals and chart inverses PASS', flush=True)
    ps = [tensor(u,v) for u,v in jp]
    check(T([[fro2(adj(a)*b) for b in ps] for a in ps]), 'product Gram')
    augmented(X,Y,ps)
    for Z,P,label in [(X,pairs,'X'),(Y,jp,'Y')]:
        uniqueness(Z,P,label)
        support(Z,label)
    print('All ball enclosures PASS.')


if __name__ == "__main__":
    main()
