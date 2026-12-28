"""Exact arithmetic for the 7 by 7 construction and its transpose.
Requires only verify.py in this directory and Python >= 3.9.
"""
from verify import Q, cov, power, q16, extended
from itertools import product
from pathlib import Path
import argparse, json
if not __debug__: raise RuntimeError("Enable assertions")
HERE=Path(__file__).resolve().parent

def check(N=2**20):
    m=n=7
    L=13
    V=cov(L,N)
    cost=q16(V)
    assert cost==-128+144*Q(N)**-10-6*Q(N)**-12+8*Q(N)**-6<0
    J=list(product(range(m),repeat=2))
    S={(4,4):-1,(5,3):1,(6,2):1,(5,6):1}
    assert len(set(i for i,j in S))==3
    # Absorb the -1 Hankel band by changing coordinate 8.
    T={w:S.get(w,0)+int(sum(w)==8) for w in J}
    assert {w:z for w,z in T.items() if z}=={(2,6):1,(3,5):1,(5,3):2,(6,2):2,(5,6):1}
    F=[]
    for i,j in J:
        x={i+j:Q(1)}
        if (i,j) in S:
            k=Q(S[i,j],N)
            x.update({0:27*k,2:4*k})
        F.append(x)
    assert all({l:1} in F for l in range(L))
    R=[[sum(u*w*V[i][j] for i,u in x.items() for j,w in y.items())
        for y in F] for x in F]
    tr=sum(R[j][j] for j in range(49))
    assert tr>0
    # Use partial transpose on the first leg. All coefficients are real.
    P=[[R[k*7+j][i*7+l] for k,l in J] for i,j in J]
    vectors=list(extended(P,7,7))
    for w,u in vectors:
        assert w>0
        for i,k in product(range(2,7),repeat=2):
            # Exact rank check of each completed column using a 2x2 pivot.
            a,b,c,d=u[0],u[1],u[7],u[8]
            assert a*d-b*c
            assert (a*d-b*c)*u[7*i+k]==((d*u[7*i]-c*u[7*i+1])*u[k]+(a*u[7*i+1]-b*u[7*i])*u[7+k])
        for i,j in product(range(49),repeat=2):
            P[i][j]-=w*u[i]*u[j]
    D=[Q(N)**(-max(0,power(i+j))) for i,j in J]
    def check_slack(G):
        return min(D[i]*(D[i]*G[i][i]-sum(D[j]*abs(G[i][j]) for j in range(49) if i!=j)) for i in range(49))
    assert check_slack(P)>Q(1,20)
    return dict(m=7,n=7,N=N,rank=L,pt_rank=49,schmidt=[5,2],
                perturbation=[[i,j,v] for (i,j),v in S.items()],
                expectation16=str(cost),trace_num_hex=hex(tr.numerator),trace_den_hex=hex(tr.denominator),
                completion_terms=len(vectors),
                floor_min_scaled_slack_times_1e12=int(check_slack(P)*10**12))

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument('--write',action='store_true')
    ap.add_argument('--N',type=int,default=2**20)
    args=ap.parse_args()
    data=check(args.N)
    path=HERE/'certificates'/'seven-7-7.json'
    if args.write:path.write_text(json.dumps(data,indent=2)+'\n')
    assert json.loads(path.read_text())==data
    print(f"7 x 7  N={args.N}  birank (13,49)   pair (5,2)   scaled PT residual slack > 1/20  PASS")
