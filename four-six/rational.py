"""Reconstruct the *different* rational full-rank example, standard library.

Each entry is Gaussian rational. State numerator and trace are written
to a JSON file only with --write. The two witnesses are specified by
the center arrays and W=(1-2^-25)I-Z^*(ZZ^*)^-1 Z in PROOF.md.
This checker proves strict PPT and the needed trace estimates. The
Schmidt assertions also require the polynomial tests and the proof.
"""
from pathlib import Path
from fractions import Fraction as Q
import json
import sys
if not __debug__:
    raise RuntimeError("Assertions must be enabled")
path = Path(__file__).parent
data = json.loads((path / "example.json").read_text())
assert data['binary_exponent'] == 52
S = 1 << 52
D = S*S
T = D >> 27
N = 24


def conj(z):
    return z[0], -z[1]


def mul(z,w):
    return (z[0]*w[0]-z[1]*w[1], z[0]*w[1]+z[1]*w[0])


def sub(z,w):
    return (z[0]-w[0], z[1]-w[1])


def gram(Z):
    V = list(zip(*Z))
    def dot(u,v):
        d = [mul(conj(x),y) for x,y in zip(u,v)]
        return tuple(map(sum,zip(*d)))
    return [[dot(u,v) for v in V] for u in V]


def pt(H):
    return [[H[i-i%6+j%6][j-j%6+i%6] for j in range(N)] for i in range(N)]


def herm(H):
    return all(H[i][j] == conj(H[j][i]) for i in range(N) for j in range(N))


def exact_ldl(A):
    # Bareiss on Gaussian integers. With the same leading rows and
    # columns every pivot is a real integer and a principal minor.
    H = [list(row) for row in A]
    prev = 1
    for k in range(N):
        p,y = H[k][k]
        assert p > 0 and y == 0
        for i in range(k+1,N):
            for j in range(k+1,N):
                a,b = sub(mul((p,0),H[i][j]),mul(H[i][k],H[k][j]))
                assert a%prev == b%prev == 0
                H[i][j] = (a//prev,b//prev)
        prev = p
    return prev


def main():
    A,B = [gram(data[k]) for k in ('X','Y')]
    H = [[(x+(i == j)*T, y) for j,(x,y) in enumerate(row)]
          for i,row in enumerate(A)]
    P = pt(H)
    for M in H,P:
        assert herm(M)
        print('24 positive leading minors, determinant bit length',exact_ldl(M).bit_length())
    trace = sum(H[i][i][0] for i in range(N))
    assert trace == sum(P[i][i][0] for i in range(N)) > 0
    print("Integer trace",trace)
    R = pt(A)
    err = sum(z**2 for i in range(N) for j in range(N)
              for z in sub(R[i][j],B[i][j]))
    assert err*2**90 < D**2
    assert all(sum(M[i][i][0] for i in range(N)) > 7*D for M in (A,B))
    assert 16*T+5*(D>>45)-7*(D>>25) < 0
    assert (9**6)*256**2*120 < 8**6 * 2**24
    assert 24*Q(1,2**32) < Q(1,2**27)
    print("Exact trace margin, norm and separable-noise estimates PASS")
    J = dict(dims=[4,6],ordering="6*i+j",denominator=trace,
             real_imag_numerator=H,pt_real_imag_numerator=P)
    file = path/"full-rank.json"
    if sys.argv[1:] == ["--write"]:
        file.write_text(json.dumps(J, separators=(',',':'))+'\n')
    else:
        assert not sys.argv[1:]
    assert json.loads(file.read_text()) == json.loads(json.dumps(J))
    print("Normalized full-rank file matches. This file is not the rank-eight limit.")


if __name__ == "__main__":
    main()
