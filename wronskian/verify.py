"""Exact rational high Schmidt numbers in m x (2m-4), m >= 4.
Run with Python 3.9+ (stdlib).  No file or network input.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from pathlib import Path
import argparse
import json
if not __debug__: raise RuntimeError("Use assertions")
HERE=Path(__file__).resolve().parent

def power(i):
    return 2*i*i-7*i

def atoms():
    # parity, real part, imaginary part, weight. Each value with a
    # nonzero imaginary part is averaged with its complex conjugate.
    A=Q(1,16)
    B=(Q(23574,25)+A*Q(99,5))/(Q(99,5)-A*191)
    # Two real masses matching first, second and third residual moments
    wb=(Q(99,5)-191*A)/(B*(A+B))
    wa=(191+wb*B)/A
    C=[(0,A,0,wa),(0,-B,0,wb),(0,Q(-1,5),4,5),(0,0,0,4995-wa-wb)]
    # second moments of real and imaginary parts 959 and 344
    C+=[(1,3,0,Q(959+120,18)),(1,-3,0,Q(959-120,18)),
        (1,0,2,86),(1,0,0,210-Q(959,9)-86)]
    assert all(w>0 for d,x,y,w in C)
    return C

def cov(L,N):
    # entries average over geometric (even or odd) sequences in steps of two
    V=[[Q(0)]*L for _ in range(L)]
    for parity,x,y,w in atoms():
        a,b=Q(1),Q(0)
        z={}
        for i in range(parity,L,2):
            z[i]=(a,b)
            a,b=a*x-b*y,b*x+a*y
        for i,(a,b) in z.items():
            for j,(c,d) in z.items():
                V[i][j]+=w*(a*c+b*d)
    for i in range(L):
        for j in range(L):
            assert V[i][j]==V[j][i]
    target=[[5000,0,190,0,-60,0,-895],[0,210,0,40,0,615],
            [190,0,100,0,-959],[0,40,0,1303],[-60,0,-959],
            [0,615],[-895]]
    for i,t in enumerate(target): assert V[i][:len(t)]==t
    for i in range(L): V[i][i]+=Q(N)**(2*power(i))
    return V

def column(i,j,m,n,N):
    # The second contribution is supported on the single anti-diagonal n+1.
    u=m-1-i
    v={i+j:Q(1)}
    if i+j==n+1 and u:
        v.update({0:Q(27*u,N),2:Q(4*u,N)})
    return v

def state(m,n,N):
    L=m+n-1
    V=cov(L,N)
    J=list(product(range(m),range(n)))
    X=[column(i,j,m,n,N) for i,j in J]
    assert all({s:1} in X for s in range(L))
    R=[[sum(c*d*V[i][j] for i,c in x.items() for j,d in y.items())
              for y in X] for x in X]
    P=[[R[i*n+l][k*n+j] for k,l in J] for i,j in J]
    return V,R,P

def ldl(G):
    # yield exact LDL^t columns scaled to have a unit pivot entry
    K=[row[:] for row in G]
    for i in range(len(K)):
        w=K[i][i]
        assert w>0
        a=[r[i]/w for r in K]
        yield w,a
        for u,v in product(range(len(K)),repeat=2):
            K[u][v]-=w*a[u]*a[v]
    assert not any(any(row) for row in K)

def extended(P,m,n):
    # Decompose the corner of total degree <= 3 up to a small positive slack.
    # Any generic such vector extends to a matrix of rank <= 2.
    J=[(i,t-i) for t in range(4) for i in range(t+1)]
    Q1=[[P[i*n+j][k*n+l]-Q((i,j)==(k,l),10)
          for k,l in J] for i,j in J]
    for w,v in ldl(Q1):
        A=[[Q(0) for j in range(n)] for i in range(m)]
        for (i,j),z in zip(J,v): A[i][j]=z
        # If needed, perturb the pivot within a known slack.
        for iteration in range(3):
            a,b,c,d=A[0][0],A[0][1],A[1][0],A[1][1]
            det=a*d-b*c
            if det: break
            A[0][0]+=Q(1,10**8); A[1][1]+=Q(1,10**8)
        assert det
        for i,j in product(range(m),range(n)):
            val=((d*A[i][0]-c*A[i][1])*A[0][j]
                 +(a*A[i][1]-b*A[i][0])*A[1][j])/det
            if min(i,j)<2:assert val==A[i][j]
            A[i][j]=val
        yield w,sum(A,[])

def q16(V):
    return (144*V[1][1]+8*V[3][3]-48*V[1][3]-6*V[2][2]
            -144*V[0][2]+54*V[0][4]+8*V[2][4])

def syzygy(m,n):
    D=m-3
    hits=0
    for a,b in combinations(range(D+1),2):
        # Monomial multiplier sends leading exponents to degree D.
        u=D-b-a
        assert 0<=a+u<=b+u
        assert (m-1)+u<=n-1
        # Pairing f with g*x^u and g with f*x^u uses identical
        # Hankel coefficients. The lowest cross term of the
        # anti-diagonal perturbation has nonzero coefficient a-b.
        for i,j in product(range(a,m),range(b,m)):
            assert i+j+u>=D and (i+j+u>D or (i==a and j==b))
            assert i+(j+u)==j+(i+u)
            if i+j+u==D: assert i-j!=0
        hits+=1
    return hits

def check(m,N,write=False):
    assert m>=4 and N>=2
    n=2*m-4
    L=m+n-1
    J=list(product(range(m),range(n)))
    V,R,P=state(m,n,N)
    hits=syzygy(m,n)
    # The differential Gram form on rank-one Hankel pairs
    q=q16(V)
    assert q==-128+144*Q(N)**-10-6*Q(N)**-12+8*Q(N)**-6<0
    K=[i if i<n else 2*n-1 for i in range(5)]
    assert all(R[K[i]][K[j]]==V[i][j] for i,j in product(range(5),repeat=2))
    trace=sum(R[i][i] for i in range(m*n))
    assert trace>0
    S=[r[:] for r in P]
    terms=list(extended(P,m,n))
    for w,y in terms:
        assert w>0
        active=[i for i,t in enumerate(y) if t]
        for i,j in product(active,repeat=2):
            S[i][j]-=w*y[i]*y[j]
    D=[Q(N)**(-max(0,power(i+j))) for i,j in J]
    slack=[D[i]*(S[i][i]*D[i]-sum(abs(s)*d for k,(s,d) in
                     enumerate(zip(row,D)) if i!=k)) for i,row in enumerate(S)]
    assert min(slack)>Q(1,20), (m,N,float(min(slack)))
    data=dict(m=m,n=n,N=N,rank=L,pt_rank=m*n,schmidt=[m-1,2],
              leading_pairs=hits,upper_completion_terms=len(terms),
              expectation16=str(q),trace_num_hex=hex(trace.numerator),
              trace_den_hex=hex(trace.denominator),
              floor_min_scaled_slack_times_1e12=int(min(slack)*10**12))
    if write:
        (HERE/'certificates').mkdir(exist_ok=True)
        (HERE/'certificates'/f'wronskian-{m}-{n}.json').write_text(
            json.dumps(data,indent=2)+'\n')
    print(f"{m} x {n}  N={N}  birank ({L},{m*n})  pair ({m-1},2)  "
          f"q16 < 0  PT scaled slack > 1/20  PASS",flush=True)
    return data

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--write',action='store_true')
    ap.add_argument('--verify',action='store_true')
    ap.add_argument('--N',type=int,default=2**20)
    ap.add_argument('m',nargs='*',type=int)
    opt=ap.parse_args()
    if opt.verify:
        files=sorted((HERE/'certificates').glob('wronskian-*.json'))
        assert files
        for f in files:
            kw=json.loads(f.read_text())
            assert check(kw['m'],kw['N'])==kw
    else:
        for m in opt.m or [4,5,6,7,8,10]:
            check(m,opt.N,opt.write)
