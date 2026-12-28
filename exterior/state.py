"""Build the two rational states and check all size/transpose estimates.
Only the Python 3.9+ standard library and the included Wronskian routine.
"""
from pathlib import Path
from itertools import product
import sys, json, argparse
from fractions import Fraction as Q
from verify import SUPPORT
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE.parent))
from wronskian.verify import q16, power, cov, extended
if not __debug__:raise RuntimeError("Enable assertions")
N=2**12
tau=Q(1,2**384)

def build(d):
    L=2*d-1
    V=cov(L,N)
    S={(i+2,j+2) for i,j in SUPPORT[d]}
    F=[]
    for i,j in product(range(d),repeat=2):
        x={i+j:Q(1)}
        if (i,j) in S:
            a=tau**(2*d-2-i-j)/N
            x.update({0:27*a,2:4*a})
        F.append(x)
    assert all({i:1} in F for i in range(L))
    R=[[sum(x0*w*V[u][v] for u,x0 in x.items() for v,w in y.items())
        for y in F] for x in F]
    trace=sum(R[i][i] for i in range(d*d))
    assert trace>0
    return V,R,trace

def check(d):
    L=2*d-1
    V,R,trace=build(d)
    # Uniform bounds on an individual covariance-whitened column.
    q=q16(V)
    assert q==-128+144*Q(N)**-10-6*Q(N)**-12+8*Q(N)**-6<-L
    assert max(V[i][i] for i in range(5)) < 2**100
    assert max(tau**(2*(i-2))*V[i+j][i+j]
               for i in range(2,d) for j in range(4)) < 2**364
    # The worst-case contradiction in the rank obstruction.
    # epsilon <= 2^186 tau^2/c, c>=2^-70 for a unit two-row relation.
    assert 2**256*tau <= Q(1,2**128)
    assert 60*24*Q(1,2**128)<Q(1,2**28)
    assert 15*36*2048*Q(1,2**28)<Q(1,128)
    J=list(product(range(d),repeat=2))
    G=[[R[k*d+j][i*d+l] for k,l in J] for i,j in J]
    W=[Q(N)**(-max(0,power(i+j))) for i,j in J]
    terms=list(extended(G,d,d))
    for c,u in terms:
        assert c>0
        a,b,x,y=u[0],u[1],u[d],u[d+1]
        assert a*y-b*x
        assert all(u[i*d+j]*(a*y-b*x)==((y*u[i*d]-x*u[i*d+1])*u[j]+
                        (a*u[i*d+1]-b*u[i*d])*u[d+j]) for i,j in J)
        T=[i for i,v in enumerate(u) if v!=0]
        for i,j in product(T,repeat=2):
            G[i][j]-=c*u[i]*u[j]
    gap=min(W[i]*(G[i][i]*W[i]-sum(abs(x)*w for k,(x,w) in enumerate(zip(row,W)) if k!=i))
            for i,row in enumerate(G))
    assert gap>Q(1,20)
    print(f"d={d}  trace bits {trace.numerator.bit_length()}/{trace.denominator.bit_length()}  "
          f"birank ({L},{d*d})  Schmidt ({d-3},2)  q<-{L}  scaled PT residual slack > 1/20  PASS",flush=True)
    return dict(d=d,N=N,tau=str(tau),trace_num_hex=hex(trace.numerator),
          trace_den_hex=hex(trace.denominator),rank=L,pt_rank=d*d,schmidt=[d-3,2],
          floor_scaled_gap_times_1e12=int(gap*10**12),
          atoms=len(terms),cost=str(q))

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--write",action="store_true")
    opt=ap.parse_args()
    for d in (9,10):
        data=check(d)
        file=BASE/f"state-{d}.json"
        if opt.write:file.write_text(json.dumps(data,indent=2)+'\n')
        assert data==json.loads(file.read_text())
