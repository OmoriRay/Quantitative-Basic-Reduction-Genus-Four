"""Round 1 finite checks. Run with python scripts/round1_probe.py (no -O)."""
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product, permutations
from math import comb, isqrt, prod


@dataclass(frozen=True)
class K:
    """a + b*u in Q(sqrt(5)), u^2 = u+1."""
    a: Q = Q(0)
    b: Q = Q(0)

    def __add__(x, y):
        y = field(y)
        return K(x.a + y.a, x.b + y.b)

    __radd__ = __add__

    def __neg__(x):
        return K(-x.a, -x.b)

    def __sub__(x, y):
        return x + (-y)

    def __rsub__(x, y):
        return y + (-x)

    def __mul__(x, y):
        y = field(y)
        return K(x.a*y.a + x.b*y.b, x.a*y.b + x.b*(y.a+y.b))

    __rmul__ = __mul__

    def tau(x):
        return K(x.a + x.b, -x.b)

    def norm(x):
        return x.a*x.a + x.a*x.b - x.b*x.b

    def tr(x):
        return 2*x.a + x.b

    def __truediv__(x, y):
        y = field(y)
        return x * y.tau() * (Q(1) / y.norm())

    def __rtruediv__(x, y):
        return field(y) / x

    def __pow__(x, n):
        if n < 0:
            return (1/x)**(-n)
        return prod([x]*n, start=K(1))

    def positive(x):
        if x.norm() >= 0:
            return x.tr() > 0
        return x.b > 0

    def tp(x):
        return x.tr() > 0 and x.norm() > 0

    def mod(x, m):
        assert x.a.denominator == x.b.denominator == 1
        return K(x.a % m, x.b % m)


def field(y):
    return y if isinstance(y, K) else K(y)


zero, one, u = K(), K(1), K(0, 1)
r = 2*u-1
w = u*r
lam = 19+8*u


def vp(x, p):
    x = Q(x)
    assert x
    n, d, v = abs(x.numerator), x.denominator, 0
    while n % p == 0:
        v += 1
        n //= p
    while d % p == 0:
        v -= 1
        d //= p
    return v


def leg(a, p):
    assert p > 2 and a % p
    return 1 if pow(int(a), (p-1)//2, p) == 1 else -1


def residue(x, p, root):
    assert (root*root-root-1) % p == 0
    t = Q(x.a+x.b*root)
    return t.numerator * pow(t.denominator, -1, p) % p


def hilbert_w(a, b):
    i, j = vp(a.norm(), 5), vp(b.norm(), 5)
    return leg(residue(a/w**i, 5, 3), 5)**(j % 2) * leg(
        residue(b/w**j, 5, 3), 5)**(i % 2)


def unramified_two(a):
    """a=1+4h, Artin-Schreier test over F4. Return Frobenius sign."""
    h = ((a-1)/4).mod(2)
    trace = (h+h*h).mod(2)
    assert trace in (zero, one)
    return 1 if trace == zero else -1


def hilbert_two(a, b):
    v = vp(b.norm(), 2)
    assert v % 2 == 0
    return unramified_two(a)**((v//2) % 2)


def real_forms():
    assert u.norm() == -1 and w == u+2 and w.norm() == 5 and w.tp()
    assert w.tau() == w/u**2 and w.tau()**-5 == u**10*w**-5
    assert lam.tp() and lam.norm() == 449 and all(449 % n for n in range(2, isqrt(449)+1))
    assert lam.mod(4) == K(3) and lam.norm() % 5 == 4
    assert u**4-r*u**2 == one  # eta = u^2 + u*fourth_root(5)
    # The real/complex bounds for a potential smaller relative unit.
    for a, b in product(range(-3, 4), repeat=2):
        v = K(a, b)
        if not (v*v-u**2).positive() and not (r*v.tau()**2-1).positive():
            assert v in (zero, u, -u)

    def q(x, d):
        return w*d*d-u*x*x

    def eta(x, d):
        return u*u*x+w*d, u*x+u*u*d

    for x, d in [(K(-6, -4), K(-4, -3)), (K(-2), K(-4, 1)), (one, one), (K(2), u)]:
        a, b = x/2, d-u*x/2
        assert q(x, d) == 3*a*a+2*w*u*a*b+w*b*b == q(*eta(x, d))
    assert q(K(-6, -4), K(-4, -3)) == lam
    assert q(K(-2), K(-4, 1)) == lam.tau()
    assert q(one, one) == K(2) and q(K(2), u) == K(3)
    assert (w*u)**2-3*w == 4*r*u*u
    assert w*w-3*w == r
    assert (w*u)**2-w*w == 5*u**3
    residues = [K(a, b) for a, b in product(range(2), repeat=2)]
    ok = {(x, d) for x, d in product(residues, repeat=2) if q(x, d).mod(4) == K(3)}
    assert ok == {(zero, u), (u*u, one)}
    for x, d in ok:
        image = tuple(t.mod(2) for t in eta(x, d))
        assert image in ok and image != (x, d)
    # (1+u*alpha)/(-1+u*alpha), alpha^2=-w, has exact order ten.
    def mul(a, b):
        x, y = a
        s, t = b
        return x*s-w*y*t, x*t+y*s
    # zeta=(u-1+alpha)/2, Im(alpha)>0. beta_0*(zeta^3-zeta^2)=5.
    zeta = ((u-1)/2, one/2)
    zeta2 = mul(zeta, zeta)
    zeta3 = mul(zeta2, zeta)
    assert mul(zeta2, zeta3) == (one, zero)
    assert mul((zero, r), tuple(x-y for x, y in zip(zeta3, zeta2))) == (K(5), zero)
    assert mul((zero, one), (zeta[0], -zeta[1]))[0]*2 == w
    h = (1+u*u*w)
    rho = ((u*u*w-1)/h, -2*u/h)
    assert rho == (-zeta2[0], -zeta2[1])
    assert mul(rho, (-one, u)) == (one, u)
    power = (one, zero)
    for n in range(1, 11):
        power = mul(power, rho)
        assert (power == (one, zero)) == (n == 10)
    def cover(t):
        return Q(9, 64)*t**3*(t**2+Q(5, 3)*t+Q(40, 9))

    # Six exact evaluations determine the polynomial identity in degree five.
    for t in range(6):
        assert cover(t)-1 == Q(9, 64)*(t-1)*(t**2+Q(4, 3)*t+Q(8, 3))**2
    for t, expected in ((Q(-5, 3), Q(-625, 32)), (Q(11, 3), Q(35937, 32))):
        assert (t+Q(55, 9))/(t-1) == t
        assert Q(27, 4)*cover(t) == expected
    assert vp(Q(-625, 32), 5) == 4
    print("arc: N(lambda)=449; two maximal QP reps; eta swaps Z/W; J(M)=-625/32")

    # Two independent prime choices can give two real maximal points.
    pi = 169-16*r
    ell = 27281
    assert pi.norm() == ell and all(ell % j for j in range(2, isqrt(ell)+1))
    assert leg(ell, 3) == leg(3, ell) == -1
    assert (3*pi).mod(8) == K(3) and (3*pi).norm() % 5 == 4
    for x, d, n in ((K(13), K(4), pi), (K(13), K(-4), pi),
                    (13+8*u, 8+4*u, pi.tau()), (13+8*u, -8-4*u, pi.tau())):
        assert x*x-r*d*d == n
        X, D = 2*x+w*d, 2*d+u*x  # (2+uh)(x+dh)
        assert q(X, D) == 3*n and (X.mod(2), D.mod(2)) == (zero, u)
    print("composite: 3*(169-16r), N(pi)=27281, both symbols -1, two maximal choices")


def parity():
    c = Q(27, 4)/w**5
    assert vp(c.norm(), 5) == -5 and vp(c.norm(), 2) == -4
    assert unramified_two(-lam) == 1 and unramified_two(K(1)+4*u) == -1
    assert hilbert_two(K(1)+4*u, K(2)) == -1
    assert hilbert_two(K(1)+4*u, K(4)) == 1
    assert hilbert_w(-lam, w) == -1
    for J in (K(-1), K(1), K(5), K(Q(7, 4)), K(Q(1, 25))):
        j = J/w**5
        a, b = vp(j.norm(), 5), vp((j-c).norm(), 5)
        assert a % 2 == b % 2 == 1
        assert hilbert_w(-lam, j-c) == -1 and hilbert_w(-lam, (j-c)*j**3) == 1
        assert hilbert_two(-lam, (j-c)*j**3) == 1
    j = c-w**-4
    assert (c-j).tp() and vp(j.norm(), 5) == -5 and vp((j-c).norm(), 5) == -4
    assert hilbert_w(-lam, (j-c)*j) == -1
    j = -w**-5
    assert (c*j/(j-c)).tp() and (c-c*j/(j-c)).tp()
    print("local: v_w(c)=-5 v_2(c)=-2; rational odd+odd=even; (-5,-4) flips sign")


def slopes(p, chi, other, switch):
    """Orbit size equals local degree. switch changes the labeling over tau."""
    typ = {(1, 1), (4, 1), (2, 1), (2, -1)}
    pool = set(product(range(1, 5), (1, -1)))
    ans = []
    while pool:
        i, s = min(pool)
        orbit = set()
        while (i, s) not in orbit:
            orbit.add((i, s))
            first = i in (1, 4)
            if p in (2, 3):
                s *= switch if first else switch*chi
            else:
                s *= chi if first else other
            i = p*i % 5
        pool -= orbit
        ans += [Q(len(orbit & typ), len(orbit))]*len(orbit)
    return Counter(ans)


def cartier_images_at_Q(p):
    """Cartier on x^a dx/y^b for the actual curve y^5=x^3-1."""
    images = {}
    for a, b in ((0, 2), (0, 3), (0, 4), (1, 4)):
        target = b*pow(p, -1, 5) % 5
        power = (p*target-b)//5
        terms = {}
        for k in range(power+1):
            degree = a+3*k
            if (degree+1) % p == 0:
                key = ((degree+1)//p-1, target)
                terms[key] = comb(power, k)*(-1)**(power-k) % p
        images[a, b] = terms
    return images


def check_types():
    half = Q(1, 2)
    for p, chi, other, switch in product(range(1, 5), (1, -1), (1, -1), (1, -1)):
        ans = slopes(p, chi, other, switch)
        if p == 1:
            expected = {0: 2, half: 4, 1: 2} if chi < 0 else {0: 4, 1: 4}
        elif chi < 0:
            expected = {half: 8}
        elif p == 4:
            expected = {0: 2, half: 4, 1: 2}
        else:
            expected = {Q(1, 4): 4, Q(3, 4): 4}
        assert ans == expected
    # At an auxiliary ramified prime p=4 mod 5, inertia flips +/-.
    typ = {(1, 1), (4, 1), (2, 1), (2, -1)}
    assert len(typ & set(product((1, 4), (1, -1)))) == 2
    assert leg(-3, 11) == leg(-3, 29) == -1  # Q has CM by F(sqrt(-3)).
    at11 = cartier_images_at_Q(11)
    assert not at11[0, 2] and not at11[0, 3]
    assert set(at11[0, 4]) == {(1, 4)} and at11[0, 4][1, 4]
    assert set(at11[1, 4]) == {(0, 4)} and at11[1, 4][0, 4]
    assert not any(cartier_images_at_Q(29).values())
    assert leg(residue(-lam, 31, 13), 31) == 1  # same norm parity does not decide
    assert leg(residue(-lam, 31, 19), 31) == -1
    assert leg(lam.norm(), 7) == 1 and leg(lam.norm(), 13) == -1
    print("CM: 32 orbit tests; Q Cartier ranks 2,0 at 11,29; K split/inert at v|31")


@dataclass(frozen=True)
class Quaternion:
    """Coordinates 1,i,j,ij in (-lambda,-d); j implements Frobenius on B."""
    d: K
    coords: tuple

    def __mul__(x, y):
        a, b, c, e = x.coords
        f, g, h, k = y.coords
        d = x.d
        return Quaternion(d, (
            a*f-lam*b*g-d*c*h-lam*d*e*k,
            a*g+b*f+d*(c*k-e*h),
            a*h+c*f+lam*(e*g-b*k),
            a*k+e*f+b*h-c*g))

    def __sub__(x, y):
        return Quaternion(x.d, tuple(a-b for a, b in zip(x.coords, y.coords)))

    def trace(x):
        return 2*x.coords[0]

    def norm(x):
        a, b, c, e = x.coords
        return a*a+lam*b*b+x.d*c*c+lam*x.d*e*e


def det4(matrix):
    total = 0
    for perm in permutations(range(4)):
        inversions = sum(a > b for i, a in enumerate(perm) for b in perm[i+1:])
        total += (-1)**inversions * prod(matrix[i][j] for i, j in enumerate(perm))
    return total


def quaternion_checks():
    # v generated by a totally positive pi. At 2, -lambda is a local square.
    for p, root in ((31, 19), (17, None), (13, None), (19, 15)):
        f = 2 if root is None else 1
        if f == 2:
            pi = K(p)
            assert leg(lam.norm(), p) == -1
            assert pow(p, f, 5) == 4 and p % 5 in (2, 3)
        else:
            pi = next(x for x in (K(a, b) for a, b in product(range(1, 20), range(-10, 11)))
                      if x.tp() and x.norm() == p and residue(x, p, root) == 0)
            assert leg(residue(-lam, p, root), p) == -1
        d = w*pi
        assert d.tp() and d.norm() == 5*p**f
        root_lam = -19*pow(8, -1, 449) % 449
        assert leg(residue(-d, 449, root_lam), 449) == 1
        assert hilbert_w(-lam, -d) == -1 and hilbert_two(-lam, -d) == 1
        basis = [Quaternion(d, tuple(field(int(a == b)) for a in range(4))) for b in range(4)]
        scalar, i, j, ij = basis
        for a, b, c in product(basis, repeat=3):
            assert (a*b)*c == a*(b*c)
        assert i*j == ij and (j*j).coords[0] == -d and (i*i).coords[0] == -lam
        assert [a*j == j*a for a in basis] == [True, False, True, False]
        assert [a*j == Quaternion(d, tuple(-t for t in (j*a).coords))
                for a in basis] == [False, True, False, True]
        lattice = [Quaternion(d, (zero, a, zero, b)) for a, b in
                   [(one, zero), (u, zero), (zero, one), (zero, u), (u+2, 3-u)]]
        D = 4*lam*lam*d
        G = [[(-(a*b).trace()).tr() for b in lattice[:4]] for a in lattice[:4]]
        assert det4(G) == 25*D.norm()
        for x, y in product(lattice, repeat=2):
            a, b = x.coords[1::2]
            c, e = y.coords[1::2]
            delta = 4*x.norm()*y.norm()-(x*y).trace()**2
            assert delta == (x*y-y*x).norm() == D*(a*e-b*c)**2
            assert delta.norm() % (5*p**f) == 0
            if delta != zero:
                assert delta.tp() and delta.norm() <= 16*x.norm().norm()*y.norm().norm()
        # The line k*i gives infinitely many unit associates, no separation.
        assert lattice[1].norm() == u*u*lam and (i*lattice[1]-lattice[1]*i).norm() == zero
        # A positive multiple of j commutes, not an anti-Frobenius witness.
        assert (j*j).trace() != zero and j.norm() == d
        print(f"B: p={p} f={f} Nv={p**f} N(nrd(j))={int(d.norm())} rank=2 det_Z={int(det4(G))}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required: omit -O")
    real_forms()
    parity()
    check_types()
    quaternion_checks()
    print("PASS (exact finite checks only)")
