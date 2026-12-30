"""Exact finite checks for Round 2. Run python -B scripts/round2_probe.py."""
from collections import Counter
from itertools import product
from math import gcd, isqrt
from functools import cache
from round1_probe import (Q, K, r, u, w, one, zero, leg, residue, unramified_two,
                          hilbert_w, slopes, vp)

pi = 169-16*r
disc = 3*pi
ell = 27281


def prime(n):
    return n > 1 and all(n % j for j in range(2, isqrt(n)+1))


def mul(z, y):
    a, b = z
    c, d = y
    return a*c+r*b*d, a*d+b*c


def conj(z):
    return z[0], -z[1]


def pos(z):
    a, b = z
    if b == zero:
        return a.positive()
    if a.positive() == b.positive():
        return a.positive()
    return a.positive() == (a*a-r*b*b).positive()


def cmp(z, y):
    return pos((z[0]-y[0], z[1]-y[1]))


identity = one, zero
eta = u*u, u
period = mul(eta, eta)
z0 = K(2), u


def radius(z):
    """Return exp(2 * distance to 2aZ), in [1,eta^2]."""
    x, d = z
    n = x*x-r*d*d
    t = tuple(b/n for b in mul(z, z))
    if not pos(t):
        t = tuple(-b for b in t)
    while cmp(t, period):
        t = mul(t, mul(conj(period), conj(period)))
    while cmp(conj(period), t):
        t = mul(t, mul(period, period))
    return t if cmp(t, identity) else conj(t)


def arcs():
    assert prime(ell) and pi.norm() == ell and pi.mod(8) == one
    assert leg(ell, 3) == leg(3, ell) == -1
    assert unramified_two(-disc) == 1 and hilbert_w(-disc, w) == -1
    assert hilbert_w(-pi, w) == 1  # split locally since the unit is square
    assert residue(pi, 5, 3) == 4 and residue(disc, 5, 3) == 2
    f4 = [K(a, b) for a, b in product(range(2), repeat=2)]
    ok = {(a, b) for a, b in product(f4, repeat=2)
          if (w*b*b-u*a*a).mod(4) == K(3)}
    assert ok == {(zero, u), (u*u, one)}
    for z in ok:
        assert tuple(x.mod(2) for x in mul(eta, z)) in ok-{z}
    reps = [(K(13), K(4)), (13+8*u, 8+4*u)]
    root = 185*pow(32, -1, ell) % ell
    assert residue(pi, ell, root) == 0
    assert leg(residue(r, ell, root), ell) == leg(residue(-r, ell, root), ell) == 1
    assert leg(-1, ell) == 1
    # The two signs over the two intermediate quadratic fields are independent.
    rr = residue(r, ell, root)
    hs = [j for j in range(ell) if j*j % ell == rr]
    ii = [j for j in range(ell) if j*j % ell == ell-1]
    assert len({(x, x*y % ell) for x, y in product(hs, ii)}) == 4
    past_counts = []
    for side, (z, n) in enumerate(zip(reps, (pi, pi.tau())), 1):
        assert mul(z, conj(z)) == (n, zero)
        roots = Counter()
        for base, shift in product((z0, conj(z0)), (z, conj(z))):
            p = mul(base, shift)
            x, d = p
            assert w*d*d-u*x*x == 3*n and (x.mod(2), d.mod(2)) == (zero, u)
            assert radius(mul(period, p)) == radius(p) == radius(conj(p))
            roots[radius(p)] += 1
        assert sorted(roots.values()) == [2, 2]
        past = [sum(cmp(t, bound) for t in roots) for bound in (eta, radius(z0))]
        past_counts.append(past)
        print(f"arc{side}: orientations=4 roots=2 past(M,Q)={past}")
        # Multiplicative jump coordinates exp(2s), modulo eta^4.
        # Threshold M has lift eta. Check every open segment at its two ends.
        def reduce(t):
            while cmp(identity, t):
                t = mul(t, mul(period, period))
            while not cmp(mul(period, period), t):
                t = mul(t, mul(conj(period), conj(period)))
            return t
        y = tuple(t/n for t in mul(z, z))
        jumps = {reduce(mul(a, b)) for a, b in product((eta, conj(eta)), (y, conj(y)))}
        assert len(jumps) == 4
        eps = (one+Q(1, 10000), zero)
        # No logarithms: test the parity on both sides of the four jumps.
        for j in jumps:
            for b in jumps-{j}:
                assert cmp(reduce(mul(j, conj(b))), eps)
            def parity(scale):
                total = 0
                for v in (y, conj(y)):
                    t = reduce(mul(mul(j, v), scale))
                    total += cmp(t, eta) and cmp(mul(period, eta), t)
                return total % 2
            assert parity(eps) != parity((1/eps[0], zero))
    assert past_counts == [[1, 1], [1, 0]]
    print("jump: 4 isolated flips per side, 2D parity pairs=4; w signs at N=4,1: -1,+1")


@cache
def certified(n):
    """Lucas criterion, with partial factor search (False is inconclusive)."""
    if n < 5000:
        return prime(n)
    if pow(2, n-1, n) != 1:
        return False
    m, factors = n-1, set()
    for d in range(2, 5000):
        if m % d == 0:
            factors.add(d)
            while m % d == 0:
                m //= d
    if m > 1:
        if not certified(m):
            return False
        factors.add(m)
    return any(pow(a,n-1,n) == 1 and all(gcd(pow(a,(n-1)//d,n)-1,n) == 1
               for d in factors) for a in range(2,80))


def trial_ray(coeff, moving):
    # T has basis 1,h,h',hh' over k with h'=ih, (h')^2=-r.
    x, y, z, t = map(K, coeff)
    if moving:
        # The denominator of (2-u*h)(2-tau(u)*h')/3 divides A.
        a,b,c,d = K(4), -2*u, -2*u.tau(), K(-1)
        x,y,z,t = ((a*x+r*b*y-r*c*z-5*d*t)/3,
                   (a*y+b*x-r*c*t-r*d*z)/3,
                   (a*z+c*x+r*b*t+r*d*y)/3,
                   (a*t+d*x+b*z+c*y)/3)
    x,y,z,t = 1+40*x,40*y,40*z,40*t
    l1 = x*x+r*y*y+r*z*z+5*t*t, 2*(x*y+r*z*t)
    l2 = (x*x-r*z*z-r*y*y+5*t*t).tau(), (2*(x*z-r*y*t)).tau()
    n = mul(l1, conj(l1))[0]
    assert mul(l2, conj(l2)) == (n.tau(),zero)
    if moving:
        l1, l2, n = mul(z0,l1), mul(z0,l2), 3*n
    assert n.tp() and n.mod(40) == (K(3) if moving else one)
    for z0i, v in ((l1,n), (l2,n.tau())):
        assert tuple(b.mod(2) for b in z0i) == ((zero,u) if moving else identity)
        assert mul(z0i,conj(z0i)) == ((-v/u if moving else v),zero)
    return n, l1, l2


def symbol(a, b):
    p = int(b.norm())
    assert certified(p)
    return leg(residue(a,p,-int(b.a)*pow(int(b.b),-1,p) % p),p)


def ray_checks():
    a = trial_ray((0,1,2,-1), False)
    b = trial_ray((1,0,1,1), False)
    q = trial_ray((0,1,4,0), True)
    ns = [int(t[0].norm()) for t in (a,b,q)]
    assert len(set(ns)) == 3 and all(certified(p) for p in ns)
    assert symbol(a[0], b[0]) == symbol(b[0], a[0]) == symbol(a[0], q[0]) == -1
    assert leg(ns[1],3) == -1
    v = a[0]*b[0]*q[0]
    assert v.mod(40) == K(3) and hilbert_w(-v,w) == -1 and unramified_two(-v)==1
    for j in (1,2):
        roots = set()
        for x,y in product((a[j],conj(a[j])), (b[j],conj(b[j]))):
            rep = mul(q[j],mul(x,y))
            assert (w*rep[1]**2-u*rep[0]**2) == (v if j==1 else v.tau())
            assert tuple(t.mod(2) for t in rep) == (zero,u)
            roots.add(radius(rep))
        assert len(roots)==4
        for i,k in product(range(-2,3),repeat=2):
            z = identity
            for t,e in ((a[j],i),(b[j],k)):
                for _ in range(2*abs(e)):
                    z = mul(z,t if e>=0 else conj(t))
            assert (radius(z)==identity) == (i==k==0)
    print(f"ray40: certified norms={ns}; (6) OK, v=3 killed, roots=4+4")
    p = 113
    assert prime(p) and p % 5 == 3 and [leg(n,p) for n in ns] == [1,1,-1]
    y = u/p
    assert y.norm() == Q(-1,p*p) and vp(y.norm(),p)//2 == -1
    assert hilbert_w(-v,y) == 1 and all(symbol(y,t[0]) == 1 for t in (a,b,q))
    print("norm-sign test: y=u/113, all ramified signs +1, sole inert odd valuation=-1")


# Fast integer O = Z[u] arithmetic. O_K=O[t], t^2=t-C.
Z = (0, 0)
I = (1, 0)
C = (139, -24)  # (1+3*pi)/4
assert K(*C)*4 == one+disc


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def neg(a):
    return -a[0], -a[1]


def times(a, b):
    x, y = a
    z, t = b
    return x*z+y*t, x*t+y*z+y*t


def bar(a):
    return a[0]+a[1], -a[1]


def norm(a):
    return a[0]**2+a[0]*a[1]-a[1]**2


def divides(a, b):
    d = norm(a)
    x, y = times(bar(a), b)
    return x % d == y % d == 0


def pair_mul(z, y):
    a, b = z
    c, d = y
    bd = times(b, d)
    return (add(times(a, c), neg(times(C, bd))),
            add(add(times(a, d), times(b, c)), bd))


def pair_bar(z):
    a, b = z
    return add(a, b), neg(b)


def ideal_mul(a, b):
    """Norm generator and O-generators of the product."""
    m = times(a[0], b[0])
    g = [pair_mul(x, y) for x in a[1] for y in b[1]]
    # For coprime or repeated primes we can just keep the product generators.
    return m, list(set(g))


def conjugate_ideal(a):
    return a[0], [pair_bar(v) for v in a[1]]


def integral_sqrt(z):
    """All x in O with x^2=z via Tr(x)^2=Tr(z)+2N(x)."""
    a, b = z
    n = norm(z)
    if n < 0 or isqrt(n)**2 != n:
        return
    for nn in {isqrt(n), -isqrt(n)}:
        t2 = 2*a+b+2*nn
        if t2 < 0 or isqrt(t2)**2 != t2:
            continue
        t = isqrt(t2)
        y2, rem = divmod(t2-4*nn, 5)
        if rem or y2 < 0 or isqrt(y2)**2 != y2:
            continue
        for y in {isqrt(y2), -isqrt(y2)}:
            x = ((t-y)//2, y)
            if times(x, x) == z:
                yield x
                if x != Z:
                    yield neg(x)


def equivalent(a, b):
    # a*bar(b)=(x+y*t) iff norm equals m up to a totally positive unit
    # and (x+y*t)*bar(a)*b is divisible by m.
    m = times(a[0], b[0])
    v = add(m, m)
    v = add(v, v)
    # Trace(lambda*y^2) <= Tr(4m). lambda > 100 in both embeddings.
    # Tr(y^2)=2A^2+2AB+3B^2 >= A^2+B^2.
    limit = isqrt((2*v[0]+v[1])//100)
    for y in product(range(-limit, limit+1), repeat=2):
        d = add(v, neg(times((555, -96), times(y, y))))
        for h in integral_sqrt(d):
            xx = add(h, neg(y))
            if any(t % 2 for t in xx):
                continue
            t = ((xx[0]//2, xx[1]//2), y)
            assert pair_mul(t, pair_bar(t)) == (m, Z)
            if all(divides(m, c) for i in a[1] for j in b[1]
                   for c in pair_mul(pair_mul(t, pair_bar(i)), j)):
                return True
    return False


def ideal_list():
    bound = 380
    # Minkowski (4/pi)^2*(4!/4^4)*sqrt(25*Nlambda) < 380 using pi > 3.14.
    assert Q(400, 314)**2*Q(24, 256)*2478 < bound and 25*disc.norm() < 2478**2
    assert (disc-100).tp()
    # Split k primes: normalized generators with 1 <= first/second < u^4.
    bases = {}
    for a, b in product(range(-60, 61), repeat=2):
        m = a, b
        n = norm(m)
        if not 2 <= n <= bound or not prime(n) or 2*a+b <= 0 or b < 0:
            continue
        if (K(*m)-u**4*K(*bar(m))).positive():
            continue
        root = -a*pow(b, -1, n) % n
        bases[n, root] = m
    expected = {(p, v) for p in range(2, bound+1) if prime(p)
                for v in range(p) if (v*v-v-1) % p == 0}
    assert set(bases) == expected
    for p in range(2, isqrt(bound)+1):
        if prime(p) and p % 5 in (2, 3):
            bases[p, None] = p, 0
    primes = []
    for (p, v), m in bases.items():
        residues = product(range(p), repeat=2) if v is None else ((j, 0) for j in range(p))
        roots = [z for z in residues if divides(m, add(add(times(z, z), neg(z)), C))]
        assert len(roots) in (0, 1, 2)
        if roots:
            primes.append([(m, [(m, Z), (neg(z), I)]) for z in roots])
    # Drop principal factors from k. For a ramified prime use exponent at most 1.
    choices = [(I, [(I, Z)])]
    for family in primes:
        old = choices[:]
        for g in family:
            for a in old:
                while norm(a[0])*norm(g[0]) <= bound:
                    a = ideal_mul(a, g)
                    choices.append(a)
                    if len(family) == 1:
                        break
    return sorted(choices, key=lambda a: norm(a[0]))


def classes():
    ideals = ideal_list()
    reps = []
    for a in ideals:
        if not any(equivalent(a, b) for b in reps):
            reps.append(a)
    h = len(reps)
    char = [leg((m[0]+m[1]*(185*pow(32, -1, ell))) % ell, ell) for m, _ in reps]
    assert Counter(char) == {1:h//2, -1:h//2}
    inv = [next(j for j, b in enumerate(reps) if equivalent(conjugate_ideal(a), b))
           for a in reps]
    assert all(inv[inv[i]] == i and char[inv[i]] == char[i] for i in range(h))
    fixed = [i for i in range(h) if inv[i] == i]
    assert len(fixed) == 2 and [char[i] for i in fixed] == [1, -1]
    ram = next(a for a in reps if norm(a[0]) == 9)
    tr = [next(j for j, b in enumerate(reps) if equivalent(ideal_mul(ram, a), b))
          for a in reps]
    assert all(tr[tr[i]] == i and tr[inv[i]] == inv[tr[i]] and char[tr[i]] == -char[i]
               for i in range(h))
    # D=<inertia, ramified ideal>. The two possible reflection classes.
    print(f"class: Minkowski reps={len(ideals)} h_K={h} Cl[2]={len(fixed)} genus={h//2}+{h//2}")
    for inertia in (inv, [tr[i] for i in inv]):
        pool, ef = set(range(h)), Counter()
        while pool:
            i = min(pool)
            orbit = {i, inertia[i], tr[i], tr[inertia[i]]}
            pool -= orbit
            e = 1 if inertia[i] == i else 2
            ef[e, len(orbit)//e] += 1
        at = 3 if inertia is inv else ell
        expected = {(1, 2) if at == 3 else (2, 1): 1, (2, 2): 19}
        assert ef == expected
        print(f"ramified {at}: (e,f) counts={dict(sorted(ef.items()))}")
    assert h == 78


def local():
    cases = Counter()
    for p in (1, 2, 3, 4):
        f = 1 if p in (1, 4) else 2
        for sw in (-1, 1):
            for complement in (False, True):
                dims = {1:1, 4:1, 2:2, 3:0}
                for start in ((1, 4) if f == 1 else range(1, 5)):
                    # For every possible choice of the lone 1 on an active step.
                    for active in (-1, 1):
                        exps = []
                        for sign in (1, -1):
                            i, t, e = start, sign, 0
                            for _ in range(f):
                                idx = i in (1, 4)
                                t *= -1 if f == 1 else (sw if idx else -sw)
                                i = i*p % 5
                                bit = int(t == active) if dims[i] == 1 else dims[i]//2
                                e += 1-bit if complement else bit
                            assert i in (start, 5-start) and t == -sign
                            exps.append(e)
                        d = exps[0]-exps[1]
                        assert abs(d) == 1 and {(1+d)//2, (1-d)//2} == {0, 1}
                        cases[p] += 1
                assert slopes(p, -1, 1, sw)[Q(1, 2)] == (4 if p == 1 else 8)
    assert [n for n in range(1, 33) if sum(gcd(i,n)==1
            for i in range(1,n+1)) <= 4] == [1,2,3,4,5,6,8,10,12]
    assert vp_sign(K(-1)) == 1 and vp_sign(Q(27,4)-w) == -1
    print(f"Dieudonne: mod5={dict(cases)}; odd descent orders checked; composite sign always -1")
    # AS special fibers Y^5-Y=X^3+bX. Rational Frobenius trace on one deck character.
    traces = [Counter((x**3+b*x) % 5 for x in range(5)) for b in range(5)]
    assert [len(t) for t in traces] == [5, 3, 3, 3, 3]
    # F25=F5[z]/(z^2-2); trace(x^3)=2(a^3+6ab^2).
    assert 1+5*sum((a**3+6*a*b*b) % 5 == 0 for a, b in product(range(5), repeat=2)) == 66
    print("w: AS permutation parameters=[0], #X0(F25)=66, trace obstruction for b=1..4")


def vp_sign(J):
    j, c = J/w**5, Q(27,4)/w**5
    return (-1)**((vp(j.norm(), 5)+vp((j-c).norm(), 5)) % 2)


def sieve():
    totals = 0
    for p in (7, 11, 13, 19, 29, 31):
        for d in range(1, p):
            chi = leg(d, p)
            counts = Counter((x*x-d*y*y) % p for x,y in product(range(p), repeat=2))
            assert all(counts[j] == p-chi for j in range(1, p))
            assert counts[0] == 1+(p-1)*(1+chi)
            assert (p-1)*(p-chi) <= p*p
            totals += 1
    # Polynomially many geometric losses are harmless with the chosen margins.
    assert Q(1,8)+Q(1,10**5)+Q(1,10**5) < Q(1,2)
    assert Q(3,4)+2*Q(1,100)+3*Q(1,100) < Q(9,10)
    assert Q(1,4096) > 3*Q(1,10**5)
    print(f"sieve: {totals} split/nonsplit binary forms, local densities and exponent margins OK")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required: omit -O")
    arcs()
    ray_checks()
    local()
    sieve()
    classes()
    print("PASS (exact finite checks only)")
