"""Check symbolic identities and the limiting corner without the generator."""
import sympy as s
if not __debug__: raise RuntimeError("Use assertions")
Q=s.Matrix([[0,0,-72,0,27],[0,144,0,-24,0],[-72,0,-6,0,4],
            [0,-24,0,8,0],[27,0,4,0,0]])
x,y,r=s.symbols('x y r',real=True)
w=x+s.I*y
u=s.Matrix([w**j for j in range(5)])
p=x*x*(x*x+y*y)**2+6*y**4-21*x*x*y*y+18*y*y
assert ((u.H*Q*u)[0]-16*p).expand()==0
assert s.factor((2*r**2-21*r+18)**2-4*r**3*(r+6))==-27*(r-2)**2*(4*r-3)
assert (2*r**2-21*r+18).subs(r,s.Rational(3,4))>0
B=s.eye(5)[:,1:];B[0,1]=-s.Rational(4,27)
assert B.T*Q*B==s.Matrix([[144,0,-24,0],[0,s.Rational(46,3),0,0],
                           [-24,0,8,0],[0,0,0,0]])
assert 144*8>24**2
print('Sextic and hyperplane restrictions: PASS')
M=[[5000],[200,10],[50,20,10],[45,41,45,1000]]
def lin(poly):
    return sum(a*M[(i+j)//2][j//2] for (i,j),a in s.Poly(poly,x,y).terms()
               if not i%2 and not j%2)
assert lin(p)==-8
C=s.Matrix(7,7,lambda i,j:lin(w**i*s.conjugate(w)**j) if i+j<=6 else 0)
print('Short moment table',C)
J=[(i,d-i) for d in range(4) for i in range(d+1)]
G=s.Matrix([[C[i+l,k+j] for k,l in J] for i,j in J])
G[0,0]+=1
Z=10*G-s.eye(10)
minors=[Z[:i,:i].det(method='bareiss') for i in range(1,11)]
print('Leading minors of 10G-I',minors)
assert min(minors)>0
for t,values in enumerate(([50009,46348991,37087612009,2146477466991],
                           [2099,795801,8365011229,1981683794541,
                            6557207721617289,539935958626041281])):
    I=[a for a,pair in enumerate(J) if sum(pair)%2==t]
    assert [Z.extract(I[:j],I[:j]).det() for j in range(1,len(I)+1)]==values
    print('Parity block',t,values)
print('PASS')
