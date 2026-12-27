"""Finite checks for the manuscript. Run with Python 3.10+."""
import cmath
from decimal import Decimal, localcontext
from fractions import Fraction
from math import e, exp, floor, fsum, gcd, lgamma, log, pi, sqrt


def invariants(model):
    a1, a2, a3, a4, a6 = model
    b2, b4, b6 = a1*a1 + 4*a2, a1*a3 + 2*a4, a3*a3 + 4*a6
    c4 = b2**2 - 24*b4
    c6 = -b2**3 + 36*b2*b4 - 216*b6
    delta, rem = divmod(c4**3 - c6**2, 1728)
    assert not rem and delta
    return c4, c6, delta


def period(c4, c6, delta):
    # Bisect above the last stationary point when there are three roots.
    # For x = root + u^2 the quartic is u^4 + 3*root*u^2 + B.
    # The reciprocal substitution u - sqrt(B)/u gives the AGM integral.
    with localcontext() as ctx:
        ctx.prec = 70
        g2, g3 = Decimal(c4)/12, Decimal(c6)/216
        hi = 1 + abs(g2) + abs(g3)
        lo = (g2/12).sqrt() if delta > 0 else -hi
        for _ in range(320):
            x = (lo + hi)/2
            if (4*x*x - g2)*x < g3:
                lo = x
            else:
                hi = x
        b = (3*x*x - g2/4).sqrt()
        u, v = b.sqrt(), (2*b + 3*x).sqrt()/2
        for _ in range(20):
            u, v = (u + v)/2, (u*v).sqrt()
        assert abs(u - v) < u * Decimal("1e-55")
        return (2 if delta > 0 else 1) * pi/float(u)


def check_periods():
    err = Fraction(1, 12) + Fraction(1, 216)
    assert 0 < 4 - err < 4 + err < 5
    # Cremona labels, https://www.lmfdb.org/EllipticCurve/Q/<label>/
    b = 10**6
    models = {
        "11a1": ((0, -1, 1, -10, -20), -11**5),
        "32a1": ((0, 0, 0, 4, 0), -4096),
        "37a1": ((0, 0, 1, -1, 0), 37),
        "389a1": ((0, 1, 1, -2, 0), 389),
        "5077a1": ((0, 0, 1, -7, 6), 5077),
        "j=0": ((0, 0, 0, 0, 1), -432),
        "near-double": ((0, 0, 0, -3*b*b, 2*b**3 - 1), 432*(4*b**3-1)),
    }
    # Independent midpoint quadrature with u = s/(1-s), 2**17 panels.
    reference_periods = {
        "11a1": 1.269209304,
        "32a1": 2.622057554,
        "37a1": 5.986917293,
        "389a1": 4.980425122,
        "5077a1": 4.151687983,
    }
    for name, (model, expected) in models.items():
        c4, c6, delta = invariants(model)
        assert delta == expected
        height = max(abs(c4)**3, c6**2)
        j = Fraction(c4**3, delta)
        assert height == abs(delta)*max(abs(j), abs(j-1728))
        if name == "near-double":
            assert j > 10**20
            assert all(delta % p**4 == 0 and delta % p**5 != 0 for p in (2, 3))
            assert gcd(delta // (2**4 * 3**4), c4) == 1
        omega = period(c4, c6, delta)
        if name in reference_periods:
            assert abs(omega - reference_periods[name]) < 1e-7, (name, omega)
        scaled = omega*height**(1/12)
        assert scaled >= 4/sqrt(5)
        print(f"PASS {name} Omega*H^(1/12) = {scaled:.9f}")


def check_fejer():
    # Common positive denominator 6*d^2*M*(M+1); use only integers.
    d = 8192
    for m in range(4, 41):
        for j in range(d + 1):
            total = 0
            for k in range(1, m + 1):
                x = k*j % d
                total += 2*(m+1-k)*(6*x*(x-d) + d*d)
            assert total >= -(m+1)*d*d
    print("PASS exact Fejer sums, M=4..40, 8193 angles each")


def check_tate():
    t0 = pi*sqrt(3)
    # Lower envelope for all t >= t0, even at the edge of the box.
    bern = 1/6 - .01
    assert bern/2 > .01
    assert t0*bern/2 - .01*(3*pi + t0) - 2*exp(-.99*t0)/(1-exp(-t0)) > 0.2
    count = 0
    for y in (sqrt(3)/2, 1, 1.5, 3, 10, 30, 100, 1000):
        t = 2*pi*y
        for real in (-.5, -.25, 0, .25, .5):
            tau = complex(real, y)
            for i in range(-10, 11):
                for j in range(-10, 11):
                    if i == j == 0:
                        continue  # pole
                    sign = -1 if j < 0 else 1
                    a, b = sign*i/1000, abs(j)/1000
                    z = a + b*tau
                    terms = [log(abs(1 - cmath.exp(2j*pi*z)))]
                    terms.extend(log(abs(1 - cmath.exp(2j*pi*(n*tau + s*z))))
                                 for n in range(1, 13) for s in (-1, 1))
                    tail = 2*exp(-(13-b)*t)/(1-exp(-t))
                    assert t*(b*b-b+1/6)/2 - fsum(terms) - tail > 0.2
                    count += 1
    print(f"PASS Tate product, {count:,} evaluations plus tail majorant and envelope")


def check_lattices():
    # Volume and its inscribed cube, on a logarithmic scale.
    for r in range(1, 501):
        log_vol = r/2*log(pi) - lgamma(1+r/2)
        assert log_vol + 1e-12 >= r*(log(2) - log(r)/2)
        hermite = 4/pi * exp(2*lgamma(1+r/2)/r)
        assert hermite <= r*(1 + 1e-13)
    print("PASS Minkowski volume bound, r=1..500")


def check_analytic():
    # N >= 2. Test the continuous majorants as well as prime-sum
    # envelopes in which every integer is allowed to contribute.
    for i in range(501):
        h = log(2)*exp(i/10)
        x = e**2 + h
        t = log(x)
        a = 1/t
        assert 0 < a <= .5 and abs(exp(-a*t)/(a*t) - 1/e) < 1e-14
        assert exp(-a*t)/(a*t) < 1
        if x < 100000:
            ns = range(2, floor(x) + 1)
            assert fsum(2*log(n)*log(x/n)/sqrt(n) for n in ns) <= t*t*sqrt(x)
            assert fsum(2*log(x/n)/sqrt(n) for n in ns) <= 4*t*sqrt(x)
        rank_cap = 4*(t*h/2 + 2 + t*t*sqrt(x))/t**2
        strip = 4*sqrt(x) + (h/2 + 2)/t
        assert rank_cap <= 10*x/t
        assert strip <= 5*x/t
        assert strip + a*h/2 + rank_cap*log(t) <= (6 + 10*log(t))*x/t
        for r in (0, 1, floor(rank_cap), floor(10*x/t)):
            assert r*t/h <= 10*(1 + e**2/log(2)) + 1e-12
            if h >= e**2:
                assert r*t/h <= 20
    print("PASS explicit-formula majorants, rank, leading term and cancellation")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required. Disable Python optimization.")
    check_periods()
    check_fejer()
    check_tate()
    check_lattices()
    check_analytic()
    print("All bounds checks PASS.")
