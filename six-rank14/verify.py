"""Read-only exact verifier for the rank-14 six-level PPT state.

Python standard library only. It starts with the 36 x 36 integer numerator,
uses fraction-free elimination for positivity, tests the support equations
directly on its columns, and uses Cauchy-Schwarz instead of Singh's H.
The upper ensemble is checked in doubled real coordinates. No call to the
generator, numerical rank, SDP, or random sampling is involved.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import gcd
import json
import csv

BASE=Path(__file__).resolve().parent
N=36
SCALE=4_500_000

def require(ok, what):
    if not ok:
        raise ValueError(what)

def read_matrix(path, convert):
    with (BASE/path).open(newline="") as fp:
        a=[[convert(x) for x in row] for row in csv.reader(fp)]
    require(len(a)==N and all(len(row)==N for row in a),path+" shape")
    return a

def bareiss(a,strict):
    """Symmetric fraction-free Schur elimination.
    At the next step a[k,k] equals a positive principal minor, in
    the simultaneously permuted row and column order. Exact division
    by the preceding leading minor follows from Sylvester's identity.
    """
    a=[row[:] for row in a]
    n=len(a)
    require(a==list(map(list,zip(*a))),"symmetry")
    minors=[]
    previous=1
    for k in range(n):
        require(all(a[i][i]>=0 for i in range(k,n)),"negative diagonal")
        pos=next((i for i in range(k,n) if a[i][i]),None)
        if pos is None:
            require(not strict,"strict positivity")
            require(all(a[i][j]==0 for i in range(k,n) for j in range(k,n)),
                    "zero trailing block")
            break
        if pos!=k:
            require(not strict,"non-leading pivot")
            a[k],a[pos]=a[pos],a[k]
            for r in a:
                r[k],r[pos]=r[pos],r[k]
        p=a[k][k]
        require(p>0,"pivot")
        minors.append(p)
        for i in range(k+1,n):
            for j in range(k+1,n):
                a[i][j],r=divmod(p*a[i][j]-a[i][k]*a[k][j],previous)
                require(r==0,"Bareiss exact division")
        previous=p
    return minors

def rank_real(a):
    """Rank over Q of any rectangular array of rationals."""
    a=[row[:] for row in a]
    h=0
    for j in range(len(a[0])):
        i=next((i for i in range(h,len(a)) if a[i][j]),None)
        if i is None:continue
        a[h],a[i]=a[i],a[h]
        row=a[h]
        for i in range(h+1,len(a)):
            if a[i][j]:
                f=Q(a[i][j],row[j])
                a[i]=[x-f*y for x,y in zip(a[i],row)]
        h+=1
    return h

def mat6(x):return [list(x[i:i+6]) for i in range(0,36,6)]

def support(x):
    """Check linear equations, with indices starting at zero."""
    a=mat6(x)
    require(all(a[i][j]==a[j][i] for i in range(6) for j in range(i)
                if (i,j)!=(1,0)),"outer symmetry")
    require(all(a[2+i][j]==a[2+j][i] for i in range(4) for j in range(i)
                if (i,j)!=(1,0)),"inner symmetry")
    require(a[4][1:4]==a[5][0:3],"Hankel row overlap")
    # Verify the copies of B,C and not just equality of two row spaces.
    require(all(a[2+i][2+j]==a[4+i][j] for i in range(2) for j in range(2)),
            "copy of B")
    z=a[4][1]+3*a[4][3]
    require(500*(a[0][1]-a[1][0])==z,"outer skew")
    require(500*(a[2][1]-a[3][0])==z,"inner skew")

def pairing(w,coeff):
    return sum(Q(a*b*w[i][j],SCALE)
               for i,a in coeff.items() for j,b in coeff.items())

def lower(w):
    for col in zip(*w):support(col)
    # y0..y4 = (X40,X41,X42,X43,X53) in zero-based indexing.
    moments=(pairing(w,{25:1,27:3}),pairing(w,{26:1}),
             pairing(w,{24:1,26:6,33:9}))
    require(moments==(82,1,Q(59464,9)),"moment identities")
    z,c,g=moments
    gap=z*z-c*g
    require(gap==Q(1052,9)>0,"strict Cauchy-Schwarz violation")
    print("linear support equations on all 36 columns: PASS")
    print("squared norms for z, c, g:",str(z),str(c),str(g))
    print("Cauchy-Schwarz gap",gap)
    print("SN >= 4 by the two nested rank implications in PROOF.md")

def upper(w,factors):
    data=factors["ensemble"]
    f=[list(map(Q,row)) for row in factors["columns"]]
    v=list(map(Q,factors["weights"]))
    require(len(f)==N and len(v)==14 and all(len(row)==14 for row in f)
            and all(q>0 for q in v),"factor shape")
    for i in range(N):
        for j in range(N):
            require(sum(f[i][k]*v[k]*f[j][k] for k in range(14))*SCALE==w[i][j],
                    "second Gram factorization")
    require(len(data)==23,"term count")
    re=[[Q(0)]*N for _ in range(N)]
    im=[[Q(0)]*N for _ in range(N)]
    ranks=[]
    for t in data:
        weight=Q(t['weight'])*SCALE
        y=t['coordinates']
        require(weight>0 and len(y)==14 and all(len(z)==2 for z in y),"ensemble")
        x,b=([sum(u*Q(z[part]) for u,z in zip(row,y)) for row in f]
             for part in (0,1))
        a,c=mat6(x),mat6(b)
        doubled=[r+[-t for t in s] for r,s in zip(a,c)]
        doubled.extend(s+r for r,s in zip(a,c))
        k=rank_real(doubled)
        require(k%2==0 and 0<k<=8,"complex rank")
        ranks.append(k//2)
        for i in range(N):
            if not x[i] and not b[i]:continue
            for j in range(N):
                if not x[j] and not b[j]:continue
                re[i][j]+=weight*(x[i]*x[j]+b[i]*b[j])
                im[i][j]+=weight*(b[i]*x[j]-x[i]*b[j])
    require(re==w and all(z==0 for row in im for z in row),"complete ensemble")
    print("SN <= 4 from",len(ranks),"positive terms, ranks",ranks)

def pt_ensemble(pt):
    """Rational Schmidt-two decomposition plus a scaled DD residual."""
    cert=json.loads((BASE/'pt-ensemble.json').read_text())
    w=cert['scaling']
    require(len(w)==N and all(type(x)==int and x>0 for x in w),"positive diagonal")
    g=[r[:] for r in pt]
    require(len(cert['terms'])==642,"number of PT terms")
    for weight,data in cert['terms']:
        weight=Q(weight)
        x=list(map(Q,data))
        require(weight>0 and len(x)==N and 1<=rank_real(mat6(x))<=2,"PT atom")
        idx=[i for i,z in enumerate(x) if z]
        for i in idx:
            wi=weight*x[i]
            for j in idx:
                g[i][j]-=wi*x[j]
    ratios=[]
    for i,row in enumerate(g):
        diag=row[i]*w[i]
        rad=sum(abs(v)*w[j] for j,v in enumerate(row) if i!=j)
        require(diag>rad,"PT scaled diagonal dominance")
        ratios.append(Q(diag-rad,diag))
    print("PT atoms of Schmidt rank <= 2:",len(cert["terms"]),"plus a scaled DD remainder")
    r=min(ratios)
    print("minimum relative row slack exceeds",Q((10**10*r.numerator-1)//r.denominator,10**10))
    print("SN of the partial transpose is 2 by entanglement of the original")

def check():
    w=read_matrix('numerator.csv',int)
    require(gcd(*(x for row in w for x in row))==1,"primitive numerator")
    t=sum(w[i][i] for i in range(N))
    require(t==int((BASE/"trace.txt").read_text())==270002754956502214,
            "normalizing trace")
    rho=read_matrix('density-rational.csv',Q)
    require(all(rho[i][j]*t==w[i][j] for i in range(N) for j in range(N)),
            "density")
    require(sum(rho[i][i] for i in range(N))==1,"trace one")
    # Partial transpose on B. The source data use A. Real symmetry makes
    # the results equal here, and this equality is checked entry by entry.
    pt=[[w[6*(i//6)+j%6][6*(j//6)+i%6] for j in range(N)] for i in range(N)]
    require(pt==read_matrix("partial-transpose-numerator.csv",int),"PPT entries")
    p=bareiss(w,False)
    q=bareiss(pt,True)
    require((len(p),len(q))==(14,36),"birank")
    print("trace numerator",t,"normalized trace 1")
    print("positive pivots and zero remainders, ranks",len(p),len(q))
    print("det(PT numerator) =",q[-1])
    lower(w)
    factors=json.loads((BASE/'factors.json').read_text())
    require(factors['dimension']==[6,6] and factors['order']=='row-major' and
            Q(factors['trace'])*SCALE==t,"factor metadata")
    upper(w,factors)
    old=list(map(Q,factors["partial_transpose_pivots"]))
    require(old==[Q(i,j*SCALE) for i,j in zip(q,[1]+q)],"all supplied PT pivots")
    pt_ensemble(pt)
    print("PASS. PPT, birank (14,36), Schmidt numbers exactly (4,2).")

if __name__=='__main__':check()
