"""Independent tighter search for large-quotient omissions. Python 3.9+."""
from math import isqrt, prod
from bisect import bisect_left, bisect_right

H = 2**63
P = [p for p in range(2,198) if all(p % i for i in range(2,p))]
def products(primes):
    xs = [1]
    for p in primes:
        xs += [p*x for x in xs]
    return sorted(xs)

def audit(n):
    X = isqrt(4*prod(P[:n+1])-3)
    X -= 1-X%2
    if 9*X >= H**3:
        raise ValueError("Check the embedding bound")
    bound = (2*X-1)//H**2
    windows = tests = 0
    for delta in range(-bound,bound+1):
        k = abs(delta)
        if k < 2 or prod(p for p in P[:43] if k%p == 0) != k:
            continue
        free = [p for p in P[:43] if k%p and any((t*t-delta)%p == 0 for t in range(p))]
        top = k*prod(free)
        lo = (H*k//2)**2
        if n==43 and top >= H**2:
            print("delta",delta,"floor(maximum/H^2)",top//H**2,"threshold K^2/4",k*k/4)
        if top < lo:
            continue
        windows += 1
        L,R = products(free[::2]),products(free[1::2])
        for q in range(1,isqrt(bound//k)+1):
            # x = 2 D q^2 / K + sign(delta)
            hi = k*(X-(1 if delta>0 else -1))//(2*q*q)
            for a in L:
                base=k*a
                l=bisect_left(R,(lo+base-1)//base)
                r=bisect_right(R,hi//base)
                for i in range(l,r):
                    D=base*R[i]
                    tests += 1
                    t=D*q*q+delta
                    if isqrt(t)**2==t:
                        raise ArithmeticError((n,D,q,delta))
    print('cap',n,'signed windows',windows,'square tests',tests,'squares 0')

if __name__=='__main__':
    audit(43)
    audit(44)
