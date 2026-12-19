"""Finite comparisons for the reciprocal divisor sum. Python 3.9 or later."""
from fractions import Fraction as R
from math import isqrt, prod
from itertools import combinations

if not __debug__:
    raise SystemExit("Run Python without -O")
E = {12,24,60,120,180,240,360,420,720,840,1260,1680,2520,5040}
P = [n for n in range(2,677) if all(n%d for d in range(2,isqrt(n)+1))]
Q = 10**10

def divisors(n):
    return sorted({v for i in range(1,isqrt(n)+1) if n%i==0 for v in (i,n//i)})

def direct(D):
    t = len(D)
    s = sum(Q//(y-x) for x,y in combinations(D,2))
    u = s + t*(t-1)//2
    if D[-1] in E:
        assert s > Q*t and 7*u < 8*Q*t
    else:
        assert u < Q*t, D[-1]

def test(p,a,L,b,F):
    b, L = R(b), R(L)
    g = a+1-b-a*b/p-F
    return g>0 and g*g>4*a*(b+1/L)*(b/p+1/L)

def profile(p,L,r):
    return sum(R((L-g)**2,L*L*g) for g in range(1,L) for x in (g,-g) if x%p==r)

first = [28,11,6,4,3,3,3,3,3,2]
second = [18,8,5,4,3,3,2,2]
for b,cut,length in [(R(8,7),first,[8,6,5,8,11,8,6,6,6,27]),
                     (1,second,[7,6,4,4,5,5,18,14])]:
    for p,a,L in zip(P,cut,length):
        assert test(p,a,L,b,max(profile(p,L,r) for r in range(1,p)))

for n in range(1,5041):
    direct(divisors(n))
lifts = set()
for i,p in enumerate(P):
    for e in E:
        lifts.add(p*e)
        if e%p:
            lifts.update(e*p**a for a in range(1,first[min(i,9)]))
for n in sorted(lifts):
    direct(divisors(n))
print("Thresholds, 5040 base cases and",len(lifts),"distinct lifts verified.",flush=True)

def expand(primes,exponents):
    D = [1]
    for p,a in zip(primes,exponents):
        D = [x*p**i for i in range(a+1) for x in D]
    return sorted(D)

def upper(D):
    # Consecutive groups of ranks 1, 2-3, 4-7, ... in each row.
    t = len(D)
    total = 0
    for i,x in enumerate(D):
        j = 1
        while i+j<t:
            total += min(j,t-i-j)*((Q-1)//(D[i+j]-x)+1)
            j *= 2
    return total

def box(lo,hi):
    D = expand(P,hi)
    if D[-1]<=5040:
        return 0
    if lo==hi:
        direct(D)
        return 1
    if upper(D)<Q*prod(a+1 for a in lo):
        return 0
    j = max(range(len(lo)),key=lambda i:R(hi[i]+1,lo[i]+1))
    m = (lo[j]+hi[j])//2
    h,l = hi.copy(),lo.copy()
    h[j],l[j] = m,m+1
    return box(lo,h)+box(l,hi)

caps = [a-1 for a in second[:7]]
print(prod(a+1 for a in caps),"small-prime vectors,",box([0]*7,caps),"direct singleton tests.",flush=True)

def tree(p):
    # A partial product has a profile on every possible multiplier modulo p.
    primes = P[:P.index(p)]
    limit = caps + [1]*(len(primes)-7)
    def visit(i,v,rows,t):
        for j,row in enumerate(rows,1):
            if test(p,1,j*p,1,R(max(row),t*Q)):
                return 0
        if i==len(primes):
            direct(expand(primes+[p],v+[1]))
            return 1
        q = primes[i]
        count = visit(i+1,v+[0],rows,t)
        sums = rows
        for a in range(1,limit[i]+1):
            idx = [(pow(q,a,p)*r)%p-1 for r in range(1,p)]
            sums = [[x+row[k] for x,k in zip(acc,idx)] for row,acc in zip(rows,sums)]
            count += visit(i+1,v+[a],sums,t*(a+1))
        return count
    rows = [[int(-(-profile(p,j*p,r)*Q//1)) for r in range(1,p)] for j in (1,2,3)]
    return visit(0,[],rows,1)

for p in P:
    if 19<=p<107:
        print("Largest prime",p,"direct leaves",tree(p),flush=True)

# The upper envelope in Corollary 4.
D = {n: divisors(n) for n in E}
H = {n: sum(R(1,y-x) for x,y in combinations(D[n],2)) for n in E}
assert [len(D[n]) for n in (2520,360,60)] == [48,24,12]
alpha = (H[2520]-H[360])/24
beta = (H[360]-H[60])/12
gamma = H[60]/12
for c,k in [(alpha,1110),(beta,1122),(gamma,1126)]:
    assert k < 1000*c < k+1
for c,winners in [(1,{2520}),(alpha,{2520,360}),(beta,{360,60}),(gamma,{60})]:
    lines = {n:H[n]-c*len(D[n]) for n in E}
    top = max(lines.values())
    assert {n for n in E if lines[n]==top} == winners
    assert top == 0 if c==gamma else top > 0
print("Sharp bounds and equality cases verified.")
