"""Finite consistency checks for Von Neumann algebras of large free spheres.

Python 3.8+, standard library only. Run python3 verify.py.
All tests use integers and fractions. Floats are for display only.
The block test treats input lengths 2, 4, 6, 8 and 10 only. Uniform
estimates over all lengths are proved separately in the paper. The
symbols q and rho in radial() denote 1/sqrt(N) (rounded up) and R^2.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

N = 32
PAIR = (1, 0)
SCALE = 2*N*N


def require(test, name):
    if not test:
        raise ArithmeticError(name)


@lru_cache(None)
def pairings(m):
    """Noncrossing pairings of m sites, encoded by partner positions."""
    if m == 0:
        return ((),)
    out = []
    for j in range(1, m, 2):
        for a in pairings(j-1):
            for b in pairings(m-j-1):
                out.append((j,) + tuple(x+1 for x in a) + (0,)
                           + tuple(x+j+1 for x in b))
    return tuple(out)


# Work in the UNNORMALIZED pairing basis. Each closed loop gives N.
def join(p, i):
    """Contract adjacent sites i and i+1, joining any remaining partners."""
    x, y = p[i:i+2]
    w = list(p)
    if x != i+1:
        w[x], w[y] = y, x
    return tuple(t if t < i else t-2 for t in w[:i]+w[i+2:]), (N if x == i+1 else 1)


def rotate(p, d):
    m = len(p)
    return tuple((p[(j-d) % m]+d) % m for j in range(m))


def centered_map(p):
    """N times E = N times (Psi - projection onto constants)."""
    m = len(p)
    out = Counter([(m+1,) + tuple(x+1 for x in p) + (0,)])
    if m:
        out[rotate(p, 1)] += 1
        out[rotate(p, -1)] += 1
        # The end sites become adjacent after one rotation.
        v, c = join(rotate(p, 1), 0)
        out[v] += c
    return out


def add_symmetric(out, p, q, weight):
    """Accumulate weight times the two Wick products pq and qp."""
    for a, b in ((p, q), (q, p)):
        k = len(a)
        w = a + tuple(k+j for j in b)
        factor = weight
        out[w] += factor
        for r in range(1, min(k, len(b))+1):
            w, loop = join(w, k-r)
            factor *= loop
            out[w] += factor


def derivative(v):
    """Column of -2 N^2 F'(-d), where d is the basic pair divided by N."""
    # -F'(-d)v = P(Ev + d o v - d o Ev - (Ed) o v), o = Jordan product.
    out = Counter()
    for w, c in centered_map(v).items():
        out[w] += 2*N*c
        add_symmetric(out, PAIR, w, -c)
    add_symmetric(out, PAIR, v, N)
    for w, c in centered_map(PAIR).items():
        add_symmetric(out, w, v, -c)
    return {p: c for p, c in out.items() if p and c}


@lru_cache(None)
def gram(p, q):
    """Trace inner product of unnormalized pairing tensors."""
    # Each noncrossing pair links opposite parities. On the even sites,
    # alternating p and q runs through one cycle per closed loop.
    seen = set()
    value = 1
    for i in range(0, len(p), 2):
        if i not in seen:
            value *= N
            while i not in seen:
                seen.add(i)
                i = q[p[i]]
    return value


def positive(a):
    """Sylvester's criterion, using fraction-free symmetric elimination."""
    prev = 1
    for k, row in enumerate(a):
        pivot = row[k]
        if pivot <= 0:
            return False
        for i in range(k+1, len(a)):
            for j in range(i, len(a)):
                a[i][j] = (pivot*a[i][j]-row[i]*row[j]) // prev
        prev = pivot
    return True


def sqrt_lo(x):
    grid = 10**14
    return F(isqrt(int(x*grid**2)), grid)


def sqrt_hi(x):
    return sqrt_lo(x) + F(1, 10**14)


def derivative_table(q, h):
    return {4: q*q*h, 2: q*(h+q*q), 0: q*q*(2+6*q*q),
            -2: q*(h+3*q*q), -4: 2*q*q}


def check_blocks():
    print('Derivative blocks at N = 32. Norm intervals have width 0.00001.')
    q = sqrt_lo(F(1, N))
    bounds = derivative_table(q, sqrt_lo(2+2*q*q))
    for k in range(2, 11, 2):
        basis = pairings(k)
        g = [[gram(p, q) for q in basis] for p in basis]
        require(positive([r[:] for r in g]), 'input Gram')
        cols = [derivative(v) for v in basis]
        for col in cols:
            for w in col:
                require(len(w)-k in bounds and w in pairings(len(w)), 'support')
        for change, bound in bounds.items():
            m = k+change
            if m < 2:
                continue
            block = [[(p, c) for p, c in col.items() if len(p) == m] for col in cols]
            h = [[sum(c*d*gram(p, q) for p, c in u for q, d in v)
                  for v in block] for u in block]

            # Norm < t iff t^2 SCALE^2 G - H is positive definite.
            def below(j):
                return positive([[(j*SCALE)**2*x-10**10*y for x, y in zip(a, b)]
                                 for a, b in zip(g, h)])

            lo, hi = 0, int(10**5*bound)
            require(below(hi), (k, m, 'block bound'))
            while hi-lo > 1:
                mid = (hi+lo)//2
                if below(mid):
                    hi = mid
                else:
                    lo = mid
            print(f'  {k:2} -> {m:2}    [{lo/1e5:.5f}, {hi/1e5:.5f})'
                  f'    table bound >= {int(10**5*bound)/1e5:.5f}')
        gram.cache_clear()


def check(name, value, bound):
    """Compare exact values, then print a decimal preview."""
    require(isinstance(value, (int, F)), name)
    require(value < F(bound), name)
    print(f'  {name:31} {float(value):12.8f}  <  {float(F(bound)):.8f}')


def wick_cost(q, rho, k):
    return ((k+2)*q + (5*k+2)*q**2 + 2*k*q**3) / rho**k


def peak(q_lo, q_hi, rho, k, bound):
    # The ratios of consecutive costs decrease since the numerator is
    # positive affine with positive slope. Bracket neighbors outwards.
    require(max(wick_cost(q_hi, rho, j) for j in (k-1, k+1))
            < wick_cost(q_lo, rho, k), 'location of cost peak')
    check('Wick cost at k = '+str(k), wick_cost(q_hi, rho, k), bound)


def ball(error, linear, quadratic, radius):
    e, l, b, r = map(F, (error, linear, quadratic, radius))
    check('image of ball', e+l*r+b*r*r, r)
    check('contraction', l+2*b*r, 1)


def radial():
    print('Sections 2 and 5, N = 32')
    q, rho = F('.176777'), F('1.1')
    require(N*q*q > 1, 'q bound')
    c = (1+q/rho)/(1-rho**-2)
    check('quadratic', c*(q*(rho+1/rho)+2*q*q), '2.8')
    ball('.000364', '.903', '2.8', '.005')
    peak(q, q, rho, 9, '1.5')
    a = 1-2*q*q
    main = 2*sqrt_hi(a*a*q*q+q**4+2*a*q**5)+a*q*q+q*q*(2*q+q*q)
    check('shifted leading terms', main, '.381')
    err = F('.381') + F('.083') + F('1.5')*F('.005')
    check('lower spectral loss', err+q*q, 1-F('.497'))
    check('upper spectral increase', err, F('1.472')-1)
    check('condition number', F('1.472')/F('.497'), 3)
    check('normalizer', sqrt_hi(F('1.472'))/F('.497'), '2.5')
    check('spatial tensor', 2*q*F('2.5'), 1)
    lam, t = F('.417'), F('.772')
    check('centered map on L2', 2*q+2*q*q, lam)
    check('positive part', t*lam, F(31, 96))
    check('negative part', (1+2*lam)/t-(1+lam), '.959')

    print('Section 2, N = 48')
    q, rho = sqrt_hi(F(1, 48)), F('1.3')
    h = sqrt_hi(2+2*q*q)
    check('residual', q**3*(2-3*q*q)*rho + q*q*(1-q*q)*h*rho**2
          + q**3*rho**3, '.064')
    check('derivative', sum(x*rho**(j//2)
          for j, x in derivative_table(q, h).items()), '.557')
    c = (1+q/rho)/(1-rho**-2)
    check('geometric ratio condition', q*rho/(rho-1), 1)
    check('quadratic', q*rho*(1+q*sum(rho**-j for j in (1, 2, 3))
          + rho**-4)+c*(2*q*q+q/rho), '.719')
    ball('.064', '.557', '.719', '.24')
    peak(sqrt_lo(F(1, 48)), q, rho, 3, '.498')
    check('shifted spectral deviation', (1-2*q*q)*(2*q+q*q)
          + q*q*(2+3*q)+F('.498')*F('.24'), '.467')
    check('lower spectral loss', F('.467')+q*q, 1-F('.512'))
    check('condition number', F('1.467')/F('.512'), 3)
    check('normalizer', sqrt_hi(F('1.467'))/F('.512'), '2.5')


def angular():
    print('Sections 6 to 8, N = 64')
    n = 64
    sigma = 2/(n+sqrt_lo(n*n-4))
    check('harmonic product', 1/(1-sigma**2)/(1-2/(n*(n-F(2, n-1)))), '1.001')
    check('full row', (2*sqrt_hi(n)+2+F(1, n-1))/(n-1), '.287')
    g, t2 = F('.285'), F('4.009')
    check('shortened row', 2/sqrt_lo(n-1)+(2+F(1, n-1))/(n-1), g)
    check('square of last coordinate', F('2.002')**2, t2)
    r, u = F('5.31'), F('.0835')
    v = 1-u
    check('preconditioned map', F(1, 2)+t2/n, '.563')
    check('angular ball', t2-F(1, 2)+g*r+F('.563')*r*r/(n-r), r)
    check('cutoff range', F('5.34')/n, u)
    check('angular contraction', g+F('.563')*(v**-2-1), '.4')
    check('shortened map', 1+t2/n, '1.063')
    check('normalized map', g+F('1.063')*(v**-2-1), 1)
    check('harmonic tensor', t2/(8*v*v), '.597')
    check('spatial tensor and L2 loss', (g+t2/(n*(n-1)))/(v*v), '.341')

    # Product rule for (2-sqrt(1-u))^2 up to order 3.
    s = sqrt_lo(v)
    a, b, d, e = 2-s, 1/(2*s), 1/(4*v*s), 3/(8*v*v*s)
    c0, c1, c2, c3 = map(F, ('1.088', '1.09', '1.141', '1.87'))
    for i, (x, y) in enumerate(zip((a*a, 2*a*b, 2*a*d+2*b*b, 2*a*e+6*b*d),
                                   (c0, c1, c2, c3))):
        check('majorant order '+str(i), x, y)
    c, omega = F('.479'), F('.341')
    check('spatial Jacobian deviation', c0*omega+c1*u, '.463')
    check('L2 contraction test', 1+omega+u+c1*u, 2-c)
    check('harmonic Jacobian deviation', t2/(8*v)+c1*u, '.638')
    check('centered Jacobian', g+F('1.063')*(1/v-1)+c1*u, '.474')
    check('second derivative in L2', 2*c1+u*c2, '2.28')
    check('spatial second derivative', c1*(1+omega)+u*c2, '1.56')
    check('spatial third derivative', c2*(2+omega)+u*c3, '2.83')
    check('harmonic second derivative', c1*F('1.597')+u*c2, '1.837')
    check('gradient', max(F('1.837')/F('.362'), F('1.56')/F('.537')), '5.08')
    check('gradient Lipschitz bound',
          F('2.83')/F('.537') + (F('1.56')/F('.537'))**2, '13.8')
    check('tangent map', c0*t2/(v*n), '.075')
    check('correction', (t2+c0*F('5.08'))/(1-g-F('.075')), '14.91')
    check('cutoff squared', F('2.01')**2, '4.05')
    check('variation after cutoff', F('4.02')*u/v + F('4.02')/(n*c)
          * (F('4.05')/v**2+F('13.8')+15*F('2.28')), '7.3')
    check('loss in monotonicity', 30 + F('7.3')**2*n/(4*c*(n-2)), n-2)


if __name__ == '__main__':
    check_blocks()
    radial()
    angular()
    print('All checks passed.')
