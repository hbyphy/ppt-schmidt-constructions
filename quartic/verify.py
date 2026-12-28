"""Exact quartic witnesses. Only the Python standard library is required.
Run with --emit to regenerate the rational matrices, without it to check.
Input integer states are read from the immutable sibling packages.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from pathlib import Path
import csv
import sys

if not __debug__:
    raise RuntimeError("Do not turn off assertions")
ROOT = Path(__file__).resolve().parent
BOUND = {"rank14": (4500000, Q(1043, 1458), 37, 148),
         "dyadic": (1, Q(1), 19, 76),
         "rank11": (512, Q(1, 8), 114, 402)}
# (signed coefficient times TWO, row set, column set).
TERMS = {
    "ae-cc": [(-2,"0123","0235"),(-2,"0123","1234"),(2,"0124","0135"),(-2,"0125","0134")],
    "ac-bb": [(2,"0123","0125"),(-2,"0123","0134")],
    "bd-cc": [(-1,"0123","0145"),(-2,"0123","1234"),(1,"0124","0135"),(-1,"0125","0134")],
    "ce-dd": [(2,"0123","0345"),(-2,"0123","1245")],
    "be-cd": [(-2,"0123","1235"),(2,"0134","0135")],
    "ad-bc": [(-2,"0123","0234"),(2,"0124","0125")]}


def mat(v):
    t,u,f,g,vv,a,i,b,c,d,e,j,l,r,x,y = v
    return [[t,u+x,f,g,a,b],[u,vv,g-y,i,b,c],[f,g-y,a,b,c,d],
            [g,i,b,c,d,e],[a,b,c,d,j,l],[b,c,d,e,l,r]]


def expand(i, j, poly, scale):
    rows, cols = list(map(int,i)), list(map(int,j))
    # Each matrix entry is a list of characters. Upper case denotes a minus.
    X = ["tUfgab","uvGi" + "bc","fGabcd","gi" + "bcde","abcdjl","bcdelr"]
    entries = {"U": "ux", "G": "gY"}
    for perm in permutations(cols):
        s = (-1)**sum(p > q for k,p in enumerate(perm) for q in perm[k+1:])
        factors = [entries.get(X[r][c], X[r][c]) for r,c in zip(rows,perm)]
        for w in product(*factors):
            key = ''.join(sorted(c.lower() for c in w))
            poly[key] += scale*s*(-1)**w.count("Y")


def check_forms():
    for label, terms in TERMS.items():
        poly = Counter()
        for c,i,j in terms:
            expand(i,j,poly,c)
            expand(j,i,poly,-c)
        p, m = label.split('-')
        assert {k:v for k,v in poly.items() if v} == {p+"xy": 2, m+"xy": -2}, (label,poly)
    for labels, norm in [([("ae-cc",1)],8),([("ac-bb",-1),("bd-cc",6),("ce-dd",-9)],454)]:
        co = Counter()
        for label,u in labels:
            for c,i,j in TERMS[label]:
                co[i,j] += c*u
                co[j,i] -= c*u
        assert sum(x*x for x in co.values()) == 4*norm
    # 250000 sqrt(454/27) < 2**20.
    assert 250000**2*454 < 27*(2**40)
    # 27 e4 <= t-2 t^3+t^4 for group-balanced squared singular values.
    for z in range(5):  # degree four, five nodes suffice
        e27 = z*(1-z)**3 + 3*z**2*(1-z)**2 + z**3*(1-z)
        assert e27 == z - 2*z**3 + z**4
    print("Six signed-minor identities verified over Z. Squared coefficient norms 8 and 454.")


def trans(A):
    return [list(r) for r in zip(*A)]


def dot(x,y):
    return sum((a*b for a,b in zip(x,y) if a and b), Q(0))


def mul(A,B):
    B = trans(B)
    return [[dot(x,y) for y in B] for x in A]


def eye(n):
    return [[Q(i==j) for j in range(n)] for i in range(n)]


def inv(A):
    n=len(A)
    mat=[x+y for x,y in zip(A,eye(n))]
    for i in range(n):
        assert mat[i][i] > 0  # positive definite input
        r=mat[i]=[a/mat[i][i] for a in mat[i]]
        for j in range(n):
            if j != i and mat[j][i]:
                mat[j]=[b-mat[j][i]*a for a,b in zip(r,mat[j])]
    assert [x[:n] for x in mat] == eye(n)
    return [x[n:] for x in mat]


def tr(A):
    return sum(x[i] for i,x in enumerate(A))


def read_matrix(path):
    with path.open() as stream:
        rows = [list(map(Q,x)) for x in csv.reader(stream)]
    assert len(rows)==36 and all(len(x)==36 for x in rows)
    return rows


def basis(which):
    labels = "tufgvaibcdejlr" if which!="rank11" else "tufgabcdelr"
    columns = []
    for vec in eye(len(labels)):
        D=dict(zip(labels,vec))
        if which=="rank11":
            D.update(v=D["f"]/8,i=D["a"]/8,j=D["e"]/8)
        if which=="rank14":
            x=(D["b"]+3*D["d"])/500
            y=-x
        else:
            x=y=D["a"]/(8 if which=="rank11" else 5)
        columns.append(sum(mat([D[c] for c in "tufgvaibcdejlr"]+[x,y]), []))
    return trans(columns), labels


def check(which,emit):
    scale, gap, eta_exp, penalty_exp = BOUND[which]
    W=read_matrix(ROOT.parent/("six-"+which)/"numerator.csv")
    assert W==trans(W) and all(x.denominator==1 for row in W for x in row)
    F,lab = basis(which)
    J = mul(inv(mul(trans(F),F)),trans(F))
    P = mul(F,J)
    assert P==trans(P) and mul(J,F)==eye(len(lab))
    assert mul(P,W)==W
    # V positive definite certifies that the range test is exact.
    V = mul(mul(J,W),trans(J))
    inv(V)
    a,b,c,d,e = [J[lab.index(key)] for key in "abcde"]
    eta = Q(1,2**eta_exp)
    L = 2**penalty_exp
    if which=="rank14":
        z = [b[j]+3*d[j] for j in range(36)]
        G = [a[j]+6*c[j]+9*e[j] for j in range(36)]
        def h(i,j): return z[i]*z[j]-G[i]*G[j]/162-Q(81,2)*c[i]*c[j]
        mu=Q(0)
        assert L*eta**3 > Q(27,256)*2**40
    else:
        def h(i,j): return (a[i]*e[j]+e[i]*a[j])/2-c[i]*c[j]
        N = 5 if which=="dyadic" else 8
        mu = Q(1,800) if which=="dyadic" else Q(1,2**29)
        assert 432*L*eta**3*mu**2 > Q(8*N**4,27)
    assert sum(W[i][j]*h(i,j) for i in range(36) for j in range(36)) == gap*scale
    T = [[eta*(i==j)+mu*e[i]*e[j]+L*((i==j)-P[i][j])-h(i,j)
          for j in range(36)] for i in range(36)]
    assert all(isinstance(t,Q) for row in T for t in row)
    assert T==trans(T)
    cost = tr(mul(T,W))/tr(W)
    e2=V[lab.index("e")][lab.index("e")]
    assert cost == eta+(mu*e2-gap*scale)/tr(W) < 0 and tr(T)>0
    r = -cost/(tr(T)/36-cost)
    k = r.denominator.bit_length()-r.numerator.bit_length()
    while Q(1,2**k) >= r:
        k+=1
    assert Q(1,2**k) < r <= Q(1,2**(k-1))
    path=ROOT/("witness-six-"+which+".csv")
    if emit:
        with path.open("w") as f:
            csv.writer(f,lineterminator="\n").writerows(T)
    assert read_matrix(path)==T
    print(which, "rank", len(lab), "trace of integer state", tr(W))
    print("  eta = 2^-%d, mu = %s, penalty = 2^%d" % (eta_exp,mu,penalty_exp))
    print("  normalized expectation",cost)
    print("  critical white-noise fraction for this witness",r)
    print("  detects through 2^-%d inclusive" % k)


if __name__=="__main__":
    assert sys.argv[1:] in ([],["--emit"])
    check_forms()
    for key in BOUND:
        check(key,len(sys.argv)>1)
    print("All rational tests passed. See PROOF.md for the universal inequality.")
