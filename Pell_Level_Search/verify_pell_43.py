#!/usr/bin/env python3
"""Exact large-quotient exclusion for the pre-fix Pell run, D-levels 1..43.
See accompanying note for the proof that the enumerated set suffices.
Python 3.9+, no third-party modules. Does not check unrelated omissions.
"""
from math import isqrt, prod
H = 1 << 63
primes = [n for n in range(2,198) if all(n%j for j in range(2,isqrt(n)+1))]
assert len(primes)==45 and primes[42:]==[191,193,197]

def audit(cap_interval):
    limit=prod(primes[:cap_interval+1])
    X=isqrt(4*limit-3)
    if X%2==0: X-=1
    Kmax=(2*X-1)//(H*H)
    if 9*X >= H**3: raise ValueError("Embedding bound too large")
    print('intervals through',cap_interval,'X =',X,'Kmax =',Kmax)
    cases=products=tests=0
    found=[]
    for k in range(2,Kmax+1):
        fixed=[p for p in primes[:43] if k%p==0]
        if prod(fixed)!=k: continue
        for delta in (-k,k):
            # Every odd p | D/k must have delta a square modulo p.
            free=[p for p in primes[:43] if k%p and
                  (p==2 or pow(delta,(p-1)//2,p)==1)]
            maximum=k*prod(free)
            if maximum<H*H: continue
            cases+=1
            def enumerate_D(D,start):
                # Remove each possible subset of free primes in increasing order.
                yield D
                for i in range(start,len(free)):
                    if D < free[i]*H*H: break
                    yield from enumerate_D(D//free[i],i+1)
            before=products
            for D in enumerate_D(maximum,0):
                products+=1
                for q in range(1,isqrt(Kmax//k)+1):
                    tests+=1
                    t=D*q*q+delta
                    h=isqrt(t)
                    if h*h==t: found.append((D,q,delta,h))
            if cap_interval==43: print('delta',delta,'products',products-before)
    print('signed cases reaching H^2:',cases,'D occurrences:',products,
          'square tests:',tests,'exact squares:',len(found))
    if found:
        print(found[:10])
        raise SystemExit('Square candidates need review')
from bisect import bisect_right

def tables():
    ps=[i for i in range(2,542) if all(i%j for j in range(2,isqrt(i)+1))]
    P=[1]
    for p in ps: P.append(P[-1]*p)
    return ps,P

def validate(fields, ps, P):
    if not __debug__: raise ValueError("Do not use -O")
    row = fields
    L,n,r,m,D,j,w,flag=map(int,fields[:8])
    N=m*(m+1)
    assert m>=1 and 1<=r<=100 and 1<=L<=43
    assert n==bisect_right(P,N)-1 and n<=44
    t=N
    d=1
    om=dl=largest=0
    for i,p in enumerate(ps[:r],1):
        if t%p: continue
        om+=1
        largest=i
        odd=False
        while not t%p:
            t//=p
            odd=not odd
        if odd:
            d*=p
            dl=i
    assert (t,d,dl,largest,om,int(om==largest))==(1,D,L,r,w,flag), row
    x=2*m+1
    y=isqrt(4*N//D)
    assert x*x-D*y*y==1 and 1<=j<=max(3,(ps[r-1]+1)//2)
    # First positive-norm convergent, then trace recurrence.
    u=isqrt(D)
    v,den,A,b0,b1,sign=0,1,u,0,1,1
    while True:
        b0,b1=b1,A*b1+b0
        sign=-sign
        assert b1<=x
        v=den*A-v
        den=(D-v*v)//den
        if den==1 and sign==1: break
        A=(u+v)//den
    t0,t1=1,b1
    for _ in range(1,j): t0,t1=t1,2*b1*t1-t0
    assert t1==x,row
    return L,n,r,m,D,j,w,flag

def rows(path):
    """Independent positive-hit audit. It cannot establish run completeness."""
    from collections import Counter
    from bisect import bisect_right
    from hashlib import sha256
    from zipfile import ZipFile
    from pathlib import Path
    if not __debug__: raise ValueError("Run without -O for the row checks")
    assert sha256(Path(path).read_bytes()).hexdigest() == '3629cb0593a9cb4ae887c1ff30bacc15125e6fce5715ae95f87f5bccf57b160b'
    with ZipFile(path) as z:
        data=z.read('pell_hits_1_43_cap44.csv')
    assert sha256(data).hexdigest() == '45a4c55fbfd2f4d64e48b152b5f22340d7d4bdb4df18cb708f028e7aa30b3182'
    ps,P=tables()
    seen=set()
    levels,indices=Counter(),Counter()
    pc,mins,records=[],{},{}
    for row in data.splitlines()[1:]:
        L,n,r,m,D,j,w,flag=validate(row.split(b','),ps,P)
        assert m not in seen
        seen.add(m)
        levels[L]+=1
        if flag: pc.append(m)
        if L==43: indices[j]+=1
        mins[n]=min(mins.get(n,101),r)
        records[r]=max(records.get(r,0),m)
    assert len(seen)==272702 and len(levels)==43 and levels[43]==36995 and len(pc)==28
    print('Rows',len(seen),'D-levels',len(levels),'at 43',levels[43])
    print('Indices at D-level 43',sorted(indices.items()))
    print('Prime-complete starts', sorted(pc))
    print('Largest m with exact greatest-prime index 42 and 43', records[42],records[43])
    print('Observed minima, intervals 34..44', [mins.get(i) for i in range(34,45)])
    assert all(mins.get(i,101)>43 for i in range(34,45))

if __name__=='__main__':
    import sys
    if len(sys.argv)>1: rows(sys.argv[1])
    audit(43)
    audit(44)

