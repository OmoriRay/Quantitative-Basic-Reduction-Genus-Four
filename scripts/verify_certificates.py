"""Deterministic finite certificates. Run with assertions enabled."""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from io import StringIO
from itertools import product
from math import gcd
from inspect import getsource

import round1_probe as first
import round2_probe as second


def refinements():
    from itertools import permutations
    # Standard quotient of F_5^3 by the constant vector.
    def multiply(m, n):
        a, b, c, d = m
        x, y, z, w = n
        return tuple(v % 5 for v in (a*x+b*z, a*y+b*w, c*x+d*z, c*y+d*w))

    matrices = [m for m in product(range(5), repeat=4)
                if multiply(m, m) in ((2, 0, 0, 2), (3, 0, 0, 3))]
    assert len(matrices) == 40
    columns = ((1, 0), (0, 1), (-1, -1))
    for x, y, z in permutations(range(3)):
        a, c = columns[x]
        b, d = columns[y]
        g = a, b, c, d
        sign = -1 if a*d-b*c < 0 else 1
        for m in matrices:
            left, right = multiply(g, m), multiply(m, g)
            if left == right or all((u+v) % 5 == 0 for u, v in zip(left, right)):
                assert left == tuple(sign*v % 5 for v in right)

    for p in (7, 11, 13, 17, 19, 23, 29, 31):
        for j in range(1, p):
            delta = (4*j-27) % p
            if not delta:
                continue
            z = 4*j*pow(delta, -1, p) % p
            assert (108*z*z*(z-1)*delta - 54**2*z*z) % p == 0
            assert pow(delta, (p*p-1)//2, p) == 1
    orders = (0, 3, 5, 6)
    assert len({i+j for i in orders for j in orders}) == 9
    for e in range(1, 13):
        m = 1
        for d in range(2, 51):
            step = min(m, e)
            assert 0 < step <= m and step <= e
            m += step
            bound = 2**(d-2) if d <= 5 else 6*d-22
            assert Q(6*m, e) >= bound >= Q(d, 2)
            if e == 12:
                assert Q(6*m, e) == bound
    print("refinements: 240 permutation pairs, 8 residue fields, 9 pole orders, 588 depth checks")


def mutations():
    # Recompile only the selected function, with an isolated global namespace.
    regression = [
        (refinements, "== 9", "== 8"),
        (refinements, "== 40", "== 39"),
        (first.quaternion_checks, "hilbert_w(-lam, -d) == -1", "hilbert_w(-lam, -d) == 1"),
        (first.check_types, "{half: 8}", "{half: 7}"),
        (second.ray_checks, "leg(ns[1],3) == -1", "leg(ns[1],3) == 1"),
        (second.arcs, "[2, 2]", "[1, 3]"),
        (second.classes, "h == 78", "h == 77"),
        (second.classes, "(2, 1): 1", "(2, 1): 2"),
        (second.local, "== 66", "== 65"),
        (dyadic, "len(pairs) == 180", "len(pairs) == 179"),
        (nonmaximal, "514+168*u", "515+168*u"),
    ]
    logic = [
        (refinements, "54**2", "53**2"),
        (refinements, "sign = -1", "sign = 1"),
        (refinements, "p*p-1", "p-1"),
        (refinements, "Q(6*m, e) >=", "Q(5*m, e) >="),
        (refinements, "min(m, e)", "min(m, e)+1"),
        (refinements, "6*d-22", "6*d-21"),
        (first.quaternion_checks, "D = 4*", "D = 3*"),
        (first.real_forms, "2*w*u*a*b", "3*w*u*a*b"),
        (additional, "4*(t*t-t+1)", "4*(t*t-t+2)"),
        (additional, "Q(3, 100)", "Q(5, 100)"),
        (first.real_forms, "Q(40, 9)", "Q(41, 9)"),
        (second.local, "x**3+b*x", "x**3+0*x"),
        (second.sieve, "Q(1,8)", "Q(1,2)"),
        (second.sieve, "Q(3,4)", "Q(7,8)"),
        (second.sieve, "p-chi for", "p+chi for"),
        (dyadic, "mat(complement, b)", "mat(t, b)"),
        (nonmaximal, "X / pi", "X/1"),
    ]
    cases = regression + logic
    for func, old, new in cases:
        src = getsource(func)
        assert src.count(old) == 1, old
        scope = vars(__import__(func.__module__)).copy()
        exec(compile(src.replace(old, new), "<mutation>", "exec"), scope)
        with redirect_stdout(StringIO()):
            try:
                scope[func.__name__]()
            except AssertionError:
                continue
        raise AssertionError(f"Mutation survived in {func.__name__}: {new}")
    print(f"negative mutations rejected: {len(cases)}/{len(cases)} "
          f"({len(regression)} expected results, {len(logic)} computational changes)")


def nonmaximal():
    K, u, r = first.K, first.u, first.r
    pi = 169-16*r
    z = K(13), K(4)
    assert second.mul(z, second.conj(z)) == (pi, first.zero)
    X, D = second.mul((K(2), u), second.mul(z, z))
    assert (X, D) == (514+168*u, 240+185*u)
    lam = -u*(X*X-r*D*D)
    assert lam == 3*pi**2 and lam.tp() and lam.norm() % 5 != 0
    assert lam.mod(4) == K(3) and (X.mod(2), D.mod(2)) == (first.zero, u)
    quotient = X / pi
    assert quotient.a.denominator != 1 or quotient.b.denominator != 1
    print("3*pi^2: parity passes, X/pi nonintegral")


def dyadic():
    # Encode a+b*u as a+2*b, with u^2=u+1 over F_2.
    def mul(x, y):
        a, b = x & 1, x >> 1
        c, d = y & 1, y >> 1
        return (a*c ^ b*d) + 2*(a*d ^ b*c ^ b*d)

    def mat(x, y):
        return tuple(mul(x[i], y[j]) ^ mul(x[i+1], y[j+2])
                     for i in (0, 2) for j in (0, 1))

    def det(x):
        return mul(x[0], x[3]) ^ mul(x[1], x[2])

    matrices = list(product(range(4), repeat=4))
    identity = (1, 0, 0, 1)
    ts = [t for t in matrices if t not in ((0,)*4, identity) and mat(t, t) == t]
    assert len(ts) == 20 and all(t[0] ^ t[3] == 1 and det(t) == 0 for t in ts)
    pairs = []
    for t in ts:
        complement = tuple(x ^ y for x, y in zip(identity, t))
        for b in matrices:
            if det(b) and mat(b, t) == mat(complement, b):
                assert b[1] or b[2] or b[0] != b[3]
                pairs.append((t, b))
    assert len(pairs) == 180
    # Coefficients of Nv in the squared quantities (clear Y and cancel Na).
    norm_disc = (4*first.w).norm()
    assert norm_disc == 80
    covol_sq = 5**2*norm_disc*Q(1, 2)**4
    separation_sq = Q(first.K(4).norm()*norm_disc, (4*2)**2)
    assert covol_sq == 5**2*5 and separation_sq == 2**2*5
    print("F_4: 20 idempotents, 180 invertible exchange pairs, 0 scalar b; "
          "covol^2/Nv=125, separation bound squared times Y^2/Nv=20")


def published_values():
    rays = [second.trial_ray(c, moving)[0].norm() for c, moving in
            [((0, 1, 2, -1), False), ((1, 0, 1, 1), False), ((0, 1, 4, 0), True)]]
    assert rays == [121942999613472001, 9302481803341121, 120780251765595880009]
    assert all(second.certified(int(n)) for n in rays)
    assert second.disc == 3*second.pi
    ideals = second.ideal_list()
    assert len(ideals) == 192
    reps = []
    for ideal in ideals:
        if not any(second.equivalent(ideal, rep) for rep in reps):
            reps.append(ideal)
    h_K = len(reps)
    assert h_K == 78


def additional():
    # Euler phi(n) >= sqrt(n/2); norms of 1+zeta_n via cyclotomic recursion.
    values = {}
    orders = []
    for n in range(1, 33):
        if n == 2:
            continue
        # Use x=-1 after removing Phi_2 from x^n-1.
        v = n if n % 2 == 0 else 2
        for d in values:
            if n % d == 0:
                assert v % values[d] == 0
                v //= values[d]
        values[n] = v
        if sum(gcd(a, n) == 1 for a in range(n)) <= 4:
            orders.append(n)
            for p in (2, 3, 5):
                while v % p == 0:
                    v //= p
            assert v == 1
    assert orders == [1, 3, 4, 5, 6, 8, 10, 12]
    # F_25 via t^2=2, count directly with fifth powers.
    def mul(x, y):
        return ((x[0]*y[0]+2*x[1]*y[1]) % 5, (x[0]*y[1]+x[1]*y[0]) % 5)
    field = list(product(range(5), repeat=2))
    count = 1
    for y in field:
        y2 = mul(y, y)
        a, b = mul(mul(y2, y2), y)
        count += sum(mul(z, mul(z, z)) == ((a-y[0]) % 5, (b-y[1]) % 5)
                     for z in field)
    assert count == 66
    # Six points determine the sextic identity after leading terms cancel.
    for t in range(6):
        assert 4*(t*t-t+1)**3-27*t*t*(t-1)**2 == ((t+1)*(2*t-1)*(t-2))**2
    assert Q(101, 100)*Q(3, 5) < 1
    assert Q(3, 4)+Q(1, 200)+Q(3, 100) < Q(4, 5)
    assert Q(1, 2)*Q(11, 100) < Q(1, 4)
    print("additional: 8 cyclotomic norms, 625 field pairs, 6 sextic samples, 3 margins")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required: omit -O")
    print("1. Uniformization, real lists and ray witnesses")
    first.real_forms()
    second.arcs()
    second.ray_checks()
    print("2. CM types, local orders and descent")
    first.check_types()
    first.quaternion_checks()
    nonmaximal()
    dyadic()
    print("3. Wild reduction, parity and ramified orbits")
    second.local()
    first.parity()
    second.classes()
    published_values()
    print("4. Local densities, identities and exponent margins")
    second.sieve()
    additional()
    refinements()
    mutations()
    print("PASS (finite certificates only)")
