"""Shortest simultaneous ensembles for the four-by-six centers.

All verification uses integers. Each real-imaginary input pair stores a
Gaussian integer, with a common denominator 2**52. Dependence on the
corrected factors is covered in PROOF.md, not by treating the centers
themselves as exactly PPT.
"""
import json
from pathlib import Path
from itertools import combinations, permutations, product
from verify import right_inverse

if not __debug__:
    raise RuntimeError("Enable assertions.")
root=Path(__file__).resolve().parent
q=1<<52
zero=(0,0)


def add(z,w):
    return (z[0]+w[0],z[1]+w[1])


def mul(z,w):
    a,b=z
    x,y=w
    return a*x-b*y,a*y+b*x


def conj(z):
    return z[0],-z[1]


def norm(z):
    return z[0]**2+z[1]**2


def sumc(seq):
    v=zero
    for z in seq:v=add(v,z)
    return v


def prodc(seq):
    v=(1,0)
    for z in seq:v=mul(v,z)
    return v


def det(A):
    n=len(A)
    return sumc(mul(((-1)**sum(i>j for i,j in combinations(p,2)),0),
                     prodc(A[i][j] for i,j in enumerate(p)))
                for p in permutations(range(n)))


def gram(U):
    return [[add(sumc(mul(conj(r[i]),r[j])for r in U),(-int(i==j)*q*q,0))
             for j in range(8)]for i in range(8)]


def load(d,N):
    n=len(d)
    assert n==8 and all(len(r)==N for r in d)
    assert all(len(z)==2 and all(type(v)is int for v in z) for r in d for z in r)
    return [list(map(tuple,r))for r in d]


def verify(label,key,data):
    S=load(json.loads((root.parent/'four-six'/(label+'.json')).read_text())[key],24)
    U=load(data['frame'],8)
    P=data['pivot']
    if label=='real':
        assert all(v==0 for line in U+S for u,v in line)
    assert len(P)==8
    assert sum(norm(z) for r in gram([list(map(conj,t)) for t in zip(*S)])for z in r)*64<q**4
    G=gram(U)
    e=sum(norm(z)for row in G for z in row)
    assert e*(1<<80)<q**4
    W=[[sumc(mul(a,b)for a,b in zip(row,col,strict=True)) for col in zip(*S)]for row in U]
    # The denominator in W is q^2. Determinant derivatives have denominator q^7.
    J=[]
    residual=e*q**12
    for h,(I,L) in enumerate(P):
        assert len(I)==len(set(I))==len(L)==len(set(L))==3
        assert set(I)<=set(range(4)) and set(L)<=set(range(6))
        def at(w,I,L):
            return [[w[6*i+j]for j in L]for i in I]
        assert norm(det(at(W[h],I,L)))*(1<<10)>q**12
        for i,j in product(sorted(set(range(4))-set(I)),sorted(set(range(6))-set(L))):
            M=at(W[h],I+[i],L+[j])
            residual+=norm(det(M))
            H=[zero]*64
            for b in range(8):
                N=at(S[b],I+[i],L+[j])
                H[h*8+b]=sumc(det(M[:a]+[N[a]]+M[a+1:])for a in range(4))
            J.append([z[0]for z in H]+[-z[1]for z in H])
            J.append([z[1]for z in H]+[z[0]for z in H])
    assert residual*(1<<80)<q**16
    assert len(J)==48
    for i in range(8):
        for j in range(i,8):
            vals=[]
            for w in [(1,0),(0,1)]:
                for a,b in product(range(8),repeat=2):
                    z=zero
                    if b==i:z=mul(conj(w),U[a][j])
                    if b==j:z=add(z,mul(w,conj(U[a][i])))
                    vals.append(z)
            J.append([z[0]*q**6 for z in vals])
            if i<j:J.append([z[1]*q**6 for z in vals])
    assert len(J)==112
    print(label,key,"third pivots > 2^-5, residual < 2^-40, full real derivative")
    right_inverse(J,q**7,'complex',9)


if __name__=='__main__':
    data=json.loads((root/'paired.json').read_text())
    for label,key in product(('real','example'),('X','Y')):
        verify(label,key,data[label][key])
    assert 9*17*4 < 5*8*16
    assert 4*4*3*5**6 < 14**2*4**6 and 12**2*3*5**4 < 33**2*4**4
    assert 33*4+2*14+2 < 256
    assert 512*256*((1<<16)+1) < (1<<34)
    assert 512*((1<<5)*16+1) < (1<<(40-20))
    print('PASS. The contraction in PROOF.md allows the full 2^-35 change of either factor.')
