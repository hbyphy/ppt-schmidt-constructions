"""Exact small symbolic tests for the crop theorem. Read CROPS.md for the proof."""
from sympy import Matrix, Rational, symbols, simplify, expand, factor, zeros, I, eye, Poly

if not __debug__:
    raise RuntimeError("Do not turn off assertions")
a,b,c,d,e,z=symbols("a b c d e z")
s0,s1,t0,t1=symbols("s0 s1 t0 t1")
s=Matrix([s0,s1]); t=Matrix([t0,t1])
free=(a,b,c,d,e)
B=Matrix([[a,b],[b,c]])
C=Matrix([[c,d],[d,e]])
R=B.inv()*C
U=B*C.inv()*B
P=e*(a*c-b*b)-8*(c**3-2*b*c*d+a*d*d)
Q=a*(c*e-d*d)-8*(b*b*e-2*b*c*d+c**3)
h=a/8-U[1,1]
j=e/8-(C*R)[0,0]
beta=t-R.T*s
gamma=B*C.inv()*t-s
assert Poly(P,*free).is_irreducible and Poly(Q,*free).is_irreducible
assert factor(j*8*B.det()-P)==0 and factor(h*8*C.det()-Q)==0
assert simplify(beta-R.T*gamma)==zeros(2,1) and simplify(U*R)==B
assert factor(B.det()*beta[0]-
              ((a*c-b*b)*t0-(c*c-b*d)*s0-(a*d-b*c)*s1))==0
assert factor(C.det()*gamma[1]-
              ((b*e-c*d)*t0+(c*c-b*d)*t1-(c*e-d*d)*s1))==0
v=dict(zip(free,[8,0,1,0,1]))
v.update({s1:0,t0:0,t1:0})
assert P.subs(v)==Q.subs(v)==j.subs(v)==0
assert gamma[0].subs(v)==-s0 and beta[0].subs(v)==-s0/8
print("Exceptional divisors and the pole test passed.")


def root_test(vals,alpha0,beta0):
    D=dict(zip(free,vals))
    h0=h.subs(D)
    j0=j.subs(D)
    A=U.subs(D)+Matrix([z,h0])*Matrix([[(z+D[a]*Rational(1,8))/h0,1]])
    vec=R.subs(D).T*Matrix([z/h0,1])
    alpha=A[0,0]/8-(A.T*B.subs(D).inv()*A)[1,1]-h0**2*vec[0]**2/j0
    assert expand(alpha-alpha0)==expand(vec[0]-beta0)==0
    assert Poly(alpha,z).gcd(Poly(vec[0],z)).degree()==0
    assert Poly(vec[0],z).degree()==1 and Poly(alpha,z).degree()>0
    print("Top-only test",vals,factor(alpha),factor(vec[0]))


root_test((1,0,1,0,1),(49-8*z)/448,-8*z/7)
root_test((0,1,1,0,2),7*(4*z*z-48*z-51)/240,(2*z+3)/3)
for X,y in [(P,8+8*d*d),(Q,8+d*d)]:
    assert expand(X.subs({a:1,b:0,c:1,e:y}))==0
    assert expand(X.subs({b:0,d:0,e:8*c*c/a}))==0
    assert X.subs({c:0,d:0,e:0})==0

V=zeros(5)
for sigma,weight,root in [(1,73,1),(-1,55,I)]:
    for sign in (-1,1):
        column=Matrix([64,0,sign*root,0,Rational(sigma,8)])
        vals=dict(zip(free,column))
        assert P.subs(vals)==Q.subs(vals)==0
        V+=column*column.H*Rational(weight,256)
for idx,amount in [(1,1),(3,64),(4,8**8-Rational(1,64))]:
    vals=dict(zip(free,eye(5)[:,idx]))
    assert P.subs(vals)==Q.subs(vals)==0
    V[idx,idx]+=amount
assert V.diagonal().tolist()[0]==[4096,1,1,64,8**8]
V[0,4]-=Rational(9,8)
V[4,0]-=Rational(9,8)
assert V.is_diagonal()
print("All band covariance tests passed.")


def one(vals,w,case,sgn):
    """Exercise the Schur construction with both signs of the outer skew."""
    D0=dict(zip(free,vals))
    p=Matrix(w[:2]); s=Matrix(w[2:4]); t=Matrix(w[4:])
    M,N=B.subs(D0),C.subs(D0)
    y=D0[a]*Rational(1,8)
    x=sgn*y
    R=M.inv()*N
    U=M*N.inv()*M
    j0=j.subs(D0)
    h0=h.subs(D0)
    beta=t-R.T*s
    gamma=R.T.inv()*beta
    if case=='P':
        assert not beta[0] and not j0
        zeta=2
    else:
        zeta=j0/beta[0]**2
    if case=='Q':
        assert not gamma[1] and not h0
        k=Matrix([3,y/gamma[0]])
    else:
        k1=-h0/gamma[1]
        k=Matrix([(gamma[0]*k1-y)/gamma[1],k1])
    A=U-gamma*k.T
    D=N*R+zeta*beta*beta.T
    u=p-A.T*M.inv()*s-k/zeta
    T=A.T*M.inv()*A+k*k.T/zeta
    v1=(A[0,0]/8-T[1,1])/u[1]
    T+=u*Matrix([[(u[0]*v1-x)/u[1],v1]])
    X=Matrix.vstack(Matrix.hstack(T,A.T,M),Matrix.hstack(A,M,N),Matrix.hstack(M,N,D)).applyfunc(simplify)
    assert u[1]!=0 and beta!=zeros(2,1)
    assert X[1,1]==X[0,2]/8 and X[1,3]==y and X[4,4]==X[3,5]/8
    assert X[0,1]-X[1,0]==x and X[0,3]-X[1,2]==y
    assert X.rank()==X.row_join(Matrix(w)).rank()==4


for sign in (-1,1):
    one([2,1,1,-1,4],[1,I,4,2,1,2],"generic",sign)
    one([1,0,1,1,16],[1,0,0,0,0,1],"P",sign)
    one([1,0,1,1,9],[1,0,1,0,0,0],"Q",sign)
print("Six exact rank-four completions passed, including complex and exceptional directions.")
