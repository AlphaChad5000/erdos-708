import random, math
from itertools import combinations
def primes_below(p): return [q for q in range(2,p) if all(q%r for r in range(2,int(q**0.5)+1))]
def check(p,L,x):
    Q=primes_below(p); P=math.prod(Q)
    J=range(x+1,x+L+1)
    rough=lambda n: all(n%q for q in Q)
    Z=sum(rough(b) for b in J); Phi=sum(rough(n) for n in range(1,L+1))
    sqf=[]
    for k in range(len(Q)+1):
        for c in combinations(Q,k): sqf.append((math.prod(c),(-1)**k))
    first=0
    for d,mu in sqf:
        if d<=L:
            NJ=sum(1 for b in J if b%d==0); eps=NJ-L//d
            assert eps in (0,1); first+=mu*eps
    second=0
    for b in J:
        g=math.gcd(b,P)
        if g>L:
            M=sum(mu for d,mu in sqf if d<=L and g%d==0)
            second+=M
    assert Z-Phi==first-second,(p,L,x,Z-Phi,first,second)
random.seed(1)
for _ in range(400):
    p=random.choice([5,7,11,13,17,19])
    L=random.randint(1,300); x=random.randint(0,10**7)
    check(p,L,x)
print("identity ok")
