"""Two finite-field differentials for the real five-by-five deformation.

No libraries outside the standard library. A nonzero maximal minor
modulo a prime proves full row rank over the rationals and reals.
A and B have two distinguished coordinate rows to make the quotient
the bottom right three-square block. See FIVE.md.
"""
from itertools import combinations, product
from math import isqrt
if not __debug__:
    raise RuntimeError("Assertions are required")

A = [[1,0,0,0,0],[0,1,0,0,0],[-2,2,-2,3,1],[-1,3,3,2,-1],[2,-2,0,3,1],
     [-3,3,1,2,3],[-1,2,1,2,2],[-1,-2,-2,-3,1],[-3,-1,0,1,2]]
B = [[1,0,0,0,0],[0,1,0,0,0],[3,1,0,-2,-2],[0,-1,3,-1,2],[-2,0,-3,0,0],
     [-1,3,-3,2,2],[3,0,3,1,-3],[0,-3,3,3,-3],[-1,2,1,2,0]]


def verify(rows, p, label):
    assert all(p % d for d in range(2, isqrt(p)+1)) and p > 1
    a = [[x % p for x in row] for row in rows]
    r, c = len(a), len(a[0])
    assert all(len(row) == c for row in a)
    k, det, cols = 0, 1, []
    for j in range(c):
        i = next((i for i in range(k, r) if a[i][j]), None)
        if i is None:
            continue
        cols.append(j)
        if i != k:
            a[k],a[i] = a[i],a[k]
            det = -det
        det = det * a[k][j] % p
        inv = pow(a[k][j],-1,p)
        for i in range(k+1,r):
            t = a[i][j]*inv % p
            if t:
                a[i] = [(u-t*v) % p for u,v in zip(a[i],a[k])]
        k += 1
        if k == r:
            break
    assert k == r and det % p
    print(label, r, 'by', c, 'rank', k, 'mod', p, 'minor', det % p)
    print('column indices from zero', *cols)


def tests():
    z = [[a*b for a in x for b in y] for x,y in zip(A,B)]
    deriv = []
    for (i,k),(j,l) in product(combinations(range(5),2),repeat=2):
        t = []
        for x in z:
            h = [0]*25
            a,b,c,d = 5*i+j,5*k+l,5*i+l,5*k+j
            h[a],h[b],h[c],h[d] = x[b],x[a],-x[d],-x[c]
            assert x[a]*x[b] == x[c]*x[d]
            t += h
        deriv.append(t)
    one = [v[25:] for v in deriv]
    tail = [5*i+j for i in range(2,5) for j in range(2,5)]
    both = list(deriv)
    for u in [0,1]:
        for a in tail:
            v = [0]*225
            v[25*u+a] = 1
            both.append(v)
    assert len(one) == 100 and len(both) == 118
    for p in (101,1009):
        verify(one,p,'delete first summand')
        verify(both,p,'two quotients')


if __name__ == "__main__":
    tests()
