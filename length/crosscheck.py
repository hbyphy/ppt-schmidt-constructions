"""Independent 512-bit interval check of frame regularity, using python-flint.

Determinants are differentiated by replacing a row (primary checker uses
cofactors). Instead of rounding down Gram Schur complements we enclose the
trace of the inverse using complex balls. No local routines are imported.
"""
import csv
from itertools import combinations_with_replacement,product
from pathlib import Path
import json
import flint as f
if not __debug__:
    raise RuntimeError("Enable assertions")
root=Path(__file__).resolve().parent
f.ctx.prec=512
f.ctx.threads=3
Mat=f.arb_mat

def sq(A):return sum(s*s for s in A.entries())


def read(key):
    if key=='trace101':
        d=json.loads((root.parent/'four-six'/'trace101.json').read_text())
        vectors=Mat([[a for row in z for a in row]for z in d['Z']])
        assert sq(vectors)==101
        Gram=Mat([[int(i==j)for j in range(9)] for i in range(9)])
        return 5,vectors,Gram,Mat(d['frame'])/(1<<d['bits']),list(zip(d['U'],d['V']))
    d=json.loads((root/('frm-'+key+'.json')).read_text())
    n=len(d['T'])
    assert n==len(d['center'])
    M=Mat(d['F'])
    V=Mat(d['T'])
    with (root.parent/key/'numerator.csv').open()as stream:
        W=Mat([[int(x) for x in r] for r in csv.reader(stream)])
    assert M*V*M.transpose()==W*{'six-rank14':2,'six-rank11':1,'six-dyadic':25}[key]
    g=d['local']
    for j,a in enumerate(d['cols']):
        for i in range(36):
            M[i,j]=M[i,j]*2**a/(2**(d['exponent']+g[i%6]+g[i//6]))
        for i in range(n):
            V[i,j]=V[i,j]/(2**a)
            V[j,i]=V[j,i]/(2**a)
    assert sq(M)<4
    return 6,M.transpose(),V,Mat(d['center'])/(1<<d['bits']),d['pivot']


def check(key):
    dim,A,V,Z,piv=read(key)
    n=Z.nrows()
    b=8 if dim==5 else 101
    q=60 if dim==5 else 235
    t=2 if dim==5 else 26
    assert sq(Z)<(4 if dim==5 else 6)**2
    L=Z*A
    H=Z.transpose()*Z-V
    err=0
    jac=[]
    for j,(I,J) in enumerate(piv):
        def at(A,j,i,k):
            return Mat([[A[j,dim*r+c]for c in k] for r in i])
        assert abs(at(L,j,I,J).det())>f.arb(2)**-t
        for i,k in product(sorted(set(range(dim))-set(I)),sorted(set(range(dim))-set(J))):
            cols=J+[k]
            rows=I+[i]
            X=at(L,j,rows,cols)
            err+=X.det()**2
            g=[0]*(n*n)
            for h in range(n):
                E=at(A,h,rows,cols)
                for p in range(dim-1):
                    R=Mat(X)
                    for l in range(dim-1):
                        R[p,l]=E[p,l]
                    g[n*j+h]+=R.det()
            jac.append(g)
    real=jac.copy()
    imag=jac.copy()
    assert len(jac)==4*n
    for i,j in combinations_with_replacement(range(n),2):
        err+=H[i,j]*H[i,j]
        for sign,which in [(1,real),(-1,imag)]:
            if i==j and sign==-1:continue
            which.append([Z[u,j]*int(v==i)+Z[u,i]*int(v==j)*sign
                          for u,v in product(range(n),repeat=2)])
    assert err < f.arb(2)**(-2*q)
    for label,test in [('real',real),('imag',imag)]:
        K=Mat(test)
        tr=(K*K.transpose()).inv().trace()
        assert tr>0 and tr < f.arb(2)**(2*b)
        print(key,label,K.nrows(),K.ncols(),"inverse Gram trace",tr.str(14),flush=True)

if __name__=="__main__":
    print("python-flint",f.__version__,"precision",f.ctx.prec)
    for key in ['six-rank14','six-rank11','six-dyadic','trace101']:check(key)
    print("All enclosure checks PASS.")
