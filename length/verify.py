"""Exact verification of four shortest real ensembles and their regularity.

Only the Python standard library. No floating point. This checker proves
the finite inequalities of PROOF.md. The contraction and the extension to
nearby complex states are mathematical arguments in that file.
"""
from csv import reader
from pathlib import Path
import json
import sys
from itertools import permutations, combinations, product
from math import prod

if not __debug__:
    raise RuntimeError("Run without -O, all tests use assertions")
root=Path(__file__).resolve().parent
labels={"six-rank14":(14,2),"six-rank11":(11,1),"six-dyadic":(14,25)}
signs=[(p,(-1)**sum(i>j for i,j in combinations(p,2))) for p in permutations(range(4))]


def dot(u,v):
    return sum(x*y for x,y in zip(u,v,strict=True))


def det4(M):
    return sum(a*prod(M[i][j] for i,j in enumerate(t)) for t,a in signs)


def det5(M):
    return sum((-1)**j*v*det4([r[:j]+r[j+1:] for r in M[1:]])
               for j,v in enumerate(M[0]))


def inputs(key):
    n,scale=labels[key]
    data=json.loads((root/("frm-"+key+".json")).read_text())
    assert data["name"]==key
    G,T=data["F"],data["T"]
    p,g,s=data["cols"],data["local"],data["exponent"]
    J,Z=data["pivot"],data["center"]
    for M,a,b in [(G,36,n),(T,n,n),(Z,n,n)]:
        assert len(M)==a
        assert all(len(r)==b and all(type(t) is int for t in r) for r in M)
    assert T==list(map(list,zip(*T)))
    assert len(J)==len(p)==n and len(g)==6
    assert all(type(t)is int and t>=0 for t in p+g+[s])
    assert all(len(uv)==2 and all(len(w)==len(set(w))==4 and set(w)<=set(range(6))
                                  for w in uv) for uv in J)
    fn=root.parent/key/"numerator.csv"
    with fn.open() as f:
        W=[list(map(int,line))for line in reader(f)]
    M=[[dot(r,v) for v in T]for r in G]
    assert [[dot(r,v) for v in G]for r in M]==[[scale*x for x in row]for row in W]
    # A, V, Z have denominators a, b, c, respectively.
    t=max(0,2*max(g)+s-min(p))
    a=1<<t
    A=[[x<<(t+u-s-g[i//6]-g[i%6]) for x,u in zip(r,p)] for i,r in enumerate(G)]
    b=1<<(2*max(p))
    V=[[x<<(2*max(p)-u-v) for x,u in zip(row,p)]for row,v in zip(T,p)]
    c=1<<data["bits"]
    assert sum(dot(u,u)for u in A)<4*a*a
    assert sum(dot(u,u)for u in Z)<36*c*c
    return A,a,V,b,Z,c,J


def polynomial(key):
    A,a,V,b,Z,c,pivots=inputs(key)
    n=len(Z)
    M=[[[dot(row,z)for row in A[6*i:6*i+6]]for i in range(6)]for z in Z]
    # Evaluate all four added minors at each of the n pivots.
    def minor(W,I,J):
        return [[W[i][j] for j in J]for i in I]
    H=[]
    minor_err=0
    t=a*c
    smallest=10**20*t**4
    for k,(X,(I,J)) in enumerate(zip(M,pivots)):
        p=abs(det4(minor(X,I,J)))
        smallest=min(p,smallest)
        assert p*(1<<26)>t**4
        for i,j in product(sorted(set(range(6))-set(I)),sorted(set(range(6))-set(J))):
            R,C=I+[i],J+[j]
            S=minor(X,R,C)
            minor_err+=det5(S)**2
            # Polarize one entry, using the signed cofactor formula.
            Hrow=[0]*n
            for u,v in product(range(5),repeat=2):
                d=(-1)**(u+v)*det4([r[:v]+r[v+1:] for l,r in enumerate(S) if l!=u])
                Hrow=[x+d*y for x,y in zip(Hrow,A[6*R[u]+C[v]])]
            H.append([0]*(k*n)+Hrow+[0]*((n-k-1)*n))
    assert len(H)==4*n
    # Common denominator of every row of the two differential matrices.
    D=a*t**4
    assert D%c==0
    gram_err=0
    R=H.copy()
    I=H.copy()
    U=list(zip(*Z))
    for i in range(n):
        for j in range(i,n):
            gram_err+=(b*dot(U[i],U[j])-V[i][j]*c*c)**2
            r=[0]*(n*n)
            w=r[:]
            for h,z in enumerate(Z):
                r[h*n+i]+=z[j]
                r[h*n+j]+=z[i]
                w[h*n+i]-=z[j]
                w[h*n+j]+=z[i]
            R.append([x*(D//c)for x in r])
            if i<j:I.append([x*(D//c)for x in w])
    a2=t**10
    b2=b**2*c**4
    v=minor_err*b2+gram_err*a2
    assert v<<470 < a2*b2
    print("  rank",n,"fourth pivots > 2^-26, residual < 2^-235",
          "conservative squared bits",(a2*b2).bit_length()-v.bit_length()-1)
    return R,I,D


def right_inverse(rows,D,label,ex=101):
    # Prove J J^T > 2^(-2*ex) I. Round toward a smaller matrix in Loewner order.
    # With n active rows, n times I absorbs all errors of <1 per entry.
    n=len(rows)
    digits=352
    den=D*D
    assert n<=len(rows[0])
    S=[[0]*n for i in range(n)]
    for i,row in enumerate(rows):
        nz=[(j,x)for j,x in enumerate(row) if x]
        for j in range(i+1):
            S[i][j]=(sum(x*rows[j][h] for h,x in nz)<<digits)//den
        S[i][i]-=(1<<(digits-2*ex))+n
    low=digits+1000
    for i in range(n):
        p=S[i][i]
        assert p>0, (i,p)
        low=min(low,p.bit_length()-1)
        for k in range(i+1,n):
            v=S[k][i]
            for j in range(i+1,k+1):
                S[k][j]-=(v*S[j][i])//p
            S[k][k]-=n-i-1
    print(" ",label,n,"by",len(rows[0]),"right inverse norm < 2^"+str(ex)+",",
          "minimum rounded pivot >= 2^"+str(low-digits))


def main():
    assert 8*20*2**2*14**3+2<2**24
    assert (1<<101)*((1<<1)+(1<<0))<1<<(236-130)
    assert 101+24<130
    assert 4*2*14**3*2**27 < 1<<130
    for key in labels:
        print(key,flush=True)
        R,I,D=polynomial(key)
        right_inverse(R,D,"real")
        right_inverse(I,D,"imaginary")
    if sys.argv[1:]!=['--six']:
        assert not sys.argv[1:]
        trace101()
    print("PASS. Shortest ensembles and complex regularity by PROOF.md.")


def trace101():
    print("five-by-five trace 101")
    data=json.loads((root.parent/"four-six"/"trace101.json").read_text())
    Z,Y=data['Z'],data['frame']
    n=len(Y)
    assert n==9
    d=1<<data['bits']
    assert d==1<<90
    R=[]
    err=0
    for k,(U,V) in enumerate(zip(data["U"],data["V"],strict=True)):
        def col(i,j):
            return [z[i][j] for z in Z]
        def C(rows,cols):
            return [[dot(Y[k],col(i,j))for j in cols]for i in rows]
        assert len(set(U))==len(set(V))==3
        def det3(B):
            a,b,c=B
            return (a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])
                    +a[2]*(b[0]*c[1]-b[1]*c[0]))
        assert 4*abs(det3(C(U,V)))>d**3
        for i,j in product(sorted(set(range(5))-set(U)),sorted(set(range(5))-set(V))):
            M=C(U+[i],V+[j])
            err+=det4(M)**2
            grad=[0]*n
            for s,t in product(range(4),repeat=2):
                h=(-1)**(s+t)*det3([a[:t]+a[t+1:]for g,a in enumerate(M)if g!=s])
                grad=[a+h*b for a,b in zip(grad,col((U+[i])[s],(V+[j])[t]))]
            R.append([0]*(n*k)+grad+[0]*(n*(n-1-k)))
    assert len(R)==36
    L=R.copy()
    for i in range(n):
        for j in range(i,n):
            e=sum(row[i]*row[j]for row in Y)-d*d*int(i==j)
            err+=(d*d*e)**2
            for rows,sgn in [(R,1),(L,-1)]:
                if i==j and sgn<0:continue
                rows.append([d*d*(int(b==j)*Y[a][i]+sgn*int(b==i)*Y[a][j])
                             for a,b in product(range(n),repeat=2)])
    assert err<<120<d**8
    assert sum(dot(a,a)for a in Y)<16*d**2
    assert sum(dot(t,t)for z in Z for t in z)==101
    assert 6*12*11**2*55**2+2<2**25 and 256*(2**24+2**25)<2**42
    assert 8*3*11*55**2<2**42
    right_inverse(R,d**3,"real",8)
    right_inverse(L,d**3,"imaginary",8)

if __name__=="__main__":
    main()
