"""Exact check for the nested 6 by 6 extension in skew/nested.tex.

Pass --write to save the independent rational certificate.  All vectors use
row-major order. The two square roots often used to normalize a pure vector
and its probability are both absorbed in a positive weight.
"""
import json
from pathlib import Path
import sys
import sympy as s
if not __debug__:
    raise RuntimeError("Run without -O")
q=s.Rational
def make(y,d=q(1,1000),t=q(1,1000)):
    a,b,c,h,e,f,g,i,j,l,m,n,p,u=y
    z=b+3*h
    A=s.Matrix([[f,g+d*z],[g-d*z,i]])
    B=s.Matrix([[a,b],[b,c]])
    C=s.Matrix([[c,h],[h,e]])
    D=s.Matrix([[j,l],[l,m]])
    T=s.Matrix([[n,p+t*z],[p-t*z,u]])
    return s.Matrix.vstack(s.Matrix.hstack(T,A.T,B),s.Matrix.hstack(A,B,C),s.Matrix.hstack(B,C,D))
def build(a=1000,b=100000,c=10**10,d=q(1,1000),t=q(1,1000)):
    F=s.Matrix.hstack(*[make(s.eye(14)[:,j],d,t).reshape(36,1) for j in range(14)])
    V=s.diag(q(10,9),1,1,9,q(730,9),2*a,a,2*a,2*b,b,2*b,2*c,c,2*c)
    return F,V,F*V*F.T
def gamma(R,n):
    return s.Matrix(R.rows,R.cols,lambda i,j:R[n*(j//n)+i%n,n*(i//n)+j%n])
def sylv(P):
    assert P.H==P
    diag=[]
    while P.rows:
        r=P[0,0]
        assert r.is_Rational and r>0,r
        diag.append(r)
        P=P[1:,1:]-P[1:,:1]*P[:1,1:]/r
    return diag
def quadratic():
    """Singh, arXiv:2612.20617, eqs. (15)--(18)."""
    b=s.eye(5)
    def proj(y):return y*y.H
    H=(proj(b[:,0]+q(81,10)*b[:,2])+proj(b[:,4]+q(9,10)*b[:,2])
       +q(7511,450)*proj(b[:,2])+q(80,9)*proj(b[:,3])-3*proj(b[:,1]+3*b[:,3]))
    u,v=s.symbols('u v',real=True)
    r=u+s.I*v
    y=s.Matrix([r**i for i in range(5)])
    t=u*u+v*v
    bound=(t-1)**2+(t*(t-9))**2+2*(t-1)*(t-9)*(q(9,10)*(u*u-v*v)-t/18)
    assert ((y.H*H*y)[0]-bound).expand()==0
    assert q(9,10)+q(1,18)==q(43,45)<1 and H[4,4]==1
    return H

def ensemble():
    F,V,R=build()
    U=s.eye(14)
    def row(j):return U[:,j]
    rem=V
    terms=[]
    for z in (1,-1,s.I,-s.I):
        a=3*s.sympify(z)
        for sign in [-1,1]:
            g=(1/a+sign*q(1,1000)*(1+3*a)).expand()
            y=row(1)+a*row(3)+g*row(6)+a*a*row(9)
            assert make(y).rank()==4
            rem=(rem-y*y.H/8).expand()
            terms.append((q(1,8),y))
        y=row(2)+z*row(10)+s.conjugate(z)*row(13)
        assert make(y).rank()==4
        rem=(rem-y*y.H/4).expand()
        terms.append((q(1,4),y))
    assert rem.is_diagonal()
    for i,w in enumerate(rem.diagonal()):
        if w:
            assert w.is_Rational and w>0 and make(row(i)).rank()<=4
            terms.append((w,row(i)))
    assert len(terms)==23
    assert sum((w*y*y.H for w,y in terms),s.zeros(14)).expand()==V
    assert sum((w*(F*y)*(F*y).H for w,y in terms),s.zeros(36)).expand()==R
    print('Rank-4 ensemble, total pure columns:',len(terms))
    print('Remaining diagonal weights:',list(rem.diagonal()))
    return terms

def store(F,V,R,H,p,terms):
    def real(x):
        assert x.is_Rational
        return str(x)
    def mat(x):return [[real(z) for z in row] for row in x.tolist()]
    data=dict(dimension=[6,6],order="row-major",trace=real(R.trace()),
              columns=mat(F),weights=[real(x) for x in V.diagonal()],
              quadratic_on_first_five=mat(H),partial_transpose_pivots=list(map(real,p)),
              ensemble=[dict(weight=real(w),coordinates=[
                  [real(s.re(z)),real(s.im(z))] for z in y]) for w,y in terms])
    path=Path(__file__).resolve().parent/'certificates'/'nested-six.json'
    path.parent.mkdir(exist_ok=True)
    raw=json.dumps(data,separators=(',',':'))+'\n'
    if '--write' in sys.argv:path.write_text(raw)
    assert path.read_text()==raw

if __name__=='__main__':
    F,V,R=build()
    assert F.rank()==14 and all(x>0 for x in V.diagonal())
    print('rank',F.rank(),'trace',s.trace(R))
    p=sylv(gamma(R,6));print('PT positive pivots:',len(p),'min',min(p))
    assert s.trace(R/R.trace())==1
    H=quadratic()
    val=s.trace(H*V[:5,:5])
    assert val==-q(2,3)
    print('quadratic expectation',val)
    store(F,V,R,H,p,ensemble())
    print('Exact checks passed.')
