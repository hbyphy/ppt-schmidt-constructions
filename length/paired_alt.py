"""A separate enclosure proof for the four complex-linearization tests.
Uses python-flint. Splits the unitary equation into real coordinates.
The minor derivatives are contracted from a cofactor expansion.
"""
from itertools import product
import flint as f
import json
from pathlib import Path

if not __debug__:raise RuntimeError("Enable assertions")
f.ctx.prec=192
root=Path(__file__).resolve().parent
Mat=f.acb_mat
A=f.arb
C=f.acb

def read(a):
    return Mat([[C(x,y)for x,y in row]for row in a])/(1<<52)


def adj(a):
    return a.transpose().conjugate()


def sq(a):
    return sum(abs(v)**2 for v in a.entries())


def sub(a,i,R,S):
    return Mat([[a[i,6*r+s]for s in S]for r in R])


def check(label,key,d):
    X=read(json.loads((root.parent/'four-six'/(label+'.json')).read_text())[key])
    U=read(d['frame'])
    if label=='real':
        assert all(t.imag==0 for t in X.entries()+U.entries())
    eye=Mat([[int(i==j) for j in range(8)]for i in range(8)])
    assert sq(X*adj(X)-eye)<A(1)/64
    W=U*X
    e=sq(adj(U)*U-eye)
    J=[]
    assert len(d['pivot'])==8
    for k,(I,L) in enumerate(d['pivot']):
        assert abs(sub(W,k,I,L).det())>A(1)/32
        for i,j in product(sorted(set(range(4))-set(I)),sorted(set(range(6))-set(L))):
            R=I+[i]
            S=L+[j]
            e+=abs(sub(W,k,R,S).det())**2
            g=[C(0)]*128
            for r,s in product(range(4),repeat=2):
                t=sub(W,k,R[:r]+R[r+1:],S[:s]+S[s+1:]).det()*((-1)**(r+s))
                for p in range(8):
                    g[k*8+p]+=t*X[p,6*R[r]+S[s]]
            for p in range(64):g[p+64]=C(0,1)*g[p]
            J.extend([[z.real for z in g],[z.imag for z in g]])
    assert e<A(2)**-80
    columns=[]
    for z,i,j in product([C(1),C(0,1)],range(8),range(8)):
        H=Mat(8,8)
        H[i,j]=z
        M=adj(H)*U+adj(U)*H
        columns.append([M[r,s].real for r in range(8)for s in range(r,8)]
                       +[M[r,s].imag for r in range(8)for s in range(r+1,8)])
    M=f.arb_mat(J+list(map(list,zip(*columns))))
    assert M.nrows()==112 and M.ncols()==128
    tr=(M*M.transpose()).inv().trace()
    assert 0<tr and tr<A(2)**18
    print(label,key,"inverse Gram trace",tr.str(15))


if __name__=="__main__":
    print("python-flint",f.__version__,"precision",f.ctx.prec)
    d=json.loads((root/'paired.json').read_text())
    for a,b in product(['real','example'],['X','Y']):check(a,b,d[a][b])
    print("Independent four-by-six frame checks PASS.")
