"""Check the coordinate projection identities of the Wronskian construction.
Run verify.py --verify first for the strict partial transpose of the parents.
"""
from itertools import combinations, product
import json
from verify import HERE, Q, column, cov, q16

if not __debug__: raise RuntimeError('Enable assertions')
def check(m,N):
    n=2*m-4
    G=cov(m+n-1,N)
    costs=q16(G)
    assert costs<0
    for b in range(4,n+1):
        d=max(0,b-m+1)
        J=list(product(range(m),range(b)))
        A={(i,j):column(i,j,m,n,N) for i,j in J}
        # Projection retains all m+b-1 moments. Corrected cells never
        # destroy the last unmodified entry of a retained anti-diagonal.
        M=m+b-1
        assert all({s:1} in A.values() for s in range(M))
        assert all(max(x)<M for x in A.values())
        assert all(A[i,j]=={i+j:1} for i,j in product(range(2),range(4)))
        assert q16([r[:M] for r in G[:M]])==costs
        cells=[]
        for i,j in J:
            u=m-1-i
            v=b-1-j
            expected={i+j:Q(1)}
            if u+v==d and u:
                cells.append((u,v))
                expected[0]=Q(27*u,N)
                expected[2]=Q(4*u,N)
            assert A[i,j]==expected
        assert len(cells)==len({i for i,j in cells})==len({j for i,j in cells})==d
        if d:
            # Any given set of pivots on the m-2 projected coefficients
            # has >=2 pivots below d+1, enough for a valid multiplier.
            for P in combinations(range(m-2),m-d-1):
                a,c=P[:2]; l=d-a-c
                assert a<c<=d and min(a+l,c+l)>=0 and m-1+l<b
                assert a+c+l==d and a-c!=0
        print(f'first {b} columns of {m} x {n}   birank ({M},{m*b})   pair ({d+2},2)   PASS')

if __name__=='__main__':
    files=sorted((HERE/'certificates').glob('wronskian-*.json'))
    assert len(files)>0
    for path in files:
        kw=json.loads(path.read_text())
        check(kw["m"],kw["N"])
