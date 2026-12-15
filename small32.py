"""Finite arithmetic for the normalization lemma. Python 3.8 or later."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import isqrt, prod

Q, p = F(176777, 10**6), F(11, 10)
m, cut = 9, 10

# A pairing u lists the partner of each position, starting at zero.
# Each counter key (i,u) represents q**i times the normalized pairing u.
def E(a):
    b = Counter()
    for (i,u), c in a.items():
        n = len(u)
        b[i+1, (n+1,) + tuple(x+1 for x in u) + (0,)] += c
        if n:
            for d in (-1,1):
                b[i+2, tuple((u[(j-d)%n]+d)%n for j in range(n))] += c
            w = list(u)
            w[u[0]], w[u[-1]] = u[-1], u[0]
            b[i+1+2*(u[0]!=n-1), tuple(x-1 for x in w[1:-1])] += c
    return b

# Centered product, all contractions for each selected pair of orders.
def product(a,b,limit):
    terms = defaultdict(list)
    for (j,v), c in b.items():
        terms[j].append((v,c))
    out = Counter()
    for (i,u), c in a.items():
        n = len(u)
        for j in range(limit-i+1):
            for v,d in terms[j]:
                w = list(u) + [n+x for x in v]
                t = i+j
                for r in range(min(n,len(v))+1):
                    if r:
                        x, y = w[n-r], w[n+r-1]
                        t += -1 if x==n+r-1 else 1
                        w[x], w[y] = y, x
                    z = tuple(x if x<n else x-2*r for x in w[:n-r]+w[n+r:])
                    if z:
                        out[t,z] += c*d
    return out

a = Counter({(0,()):1})
for j in range(1,m+1):
    for (i,u), c in product(a,E(a),j).items():
        if i==j and c:
            a[i,u] = -c
for (i, u), c in a.items():
    reflected = tuple(len(u)-1-x for x in reversed(u))
    if a[i, reflected] != c:
        raise ArithmeticError("reversal symmetry")
z = E(a)
res = product(a,z,cut)
res.update(a)
# The input cutoff applies only to (a-1)E(a). Include all of E(a).
res.update({(i,u):c for (i,u),c in z.items() if i>cut and u})
del res[0,()]
del a[0,()]
counts = tuple(sum(c != 0 for c in y.values()) for y in (a, z, res))
if counts != (7611, 16109, 25989):
    raise ArithmeticError(counts)
print("term counts", *counts)

def root(x):
    return F(1+isqrt(int(x*10**30)),10**15)

def gram(k):
    return prod(1+j*Q**2 for j in range(1,k))

# Upper bounds per order and half-length.
def separate(a):
    sums = Counter()
    for (i,u), c in a.items():
        sums[i,len(u)//2] += c*c
    return {(i,k): Q**i*root(s*gram(k)) for (i,k),s in sums.items() if s}

def cost(k):
    return sum((Q if j%2 else 1)*p**(k-j) for j in range(2*k+1))

U, V = separate(a), separate(z)
tail = sum(x*y*min(cost(k)*p**l, cost(l)*p**k)
           for (i,k),x in U.items() for (j,l),y in V.items() if i+j>cut)
error = sum(x*p**k for (i,k),x in separate(res).items())
del a[1,(1,0)]
e = Q*(p+1/p)+2*Q**2
h = root(2+2*Q**2)
base = (Q*h+Q**3)*p+(Q*h+3*Q**3)/p+Q**2*(h*p**2+2*p**-2+2+6*Q**2)
u, v = separate(a), separate(E(a))
extra = e*sum(cost(k)*x for (i,k),x in u.items()) + sum(cost(k)*x for (i,k),x in v.items())
quad = e*(1+Q/p)/(1-p**-2)
op = sum((k+1+Q*k)*x for (i,k),x in v.items())
bounds = [
    ("base", base, "0.706"),
    ("extra", extra, "0.197"),
    ("quadratic", quad, "2.8"),
    ("error", error, "0.000129"),
    ("tail", tail, "0.000235"),
    ("operator", op, "0.083"),
]
for name, value, upper in bounds:
    if value >= F(upper):
        raise ArithmeticError(name)
    print(name, float(value), "<", upper)
