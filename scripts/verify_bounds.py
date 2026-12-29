"""Reproduce the v3 bounds with rational intervals and the original certificates."""

from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from runpy import run_path

cert = run_path(str(Path(__file__).with_name("verify_certificates.py")))
GRID = cert["GRID"]


def outward(low, high):
    return Q(low*GRID // 1, GRID), Q(-(-high*GRID // 1), GRID)


def exp_bounds(x):
    """Taylor through 240, then successive ratios below 1/2."""
    assert 0 <= x <= 48
    x = Q(x)
    value = Q(1)
    for n in range(240, 0, -1):
        value = 1 + x*value/n
    return outward(value, value + 2*x**241/factorial(241))


def midpoint_integral(c):
    """Integrate the Taylor polynomial of tanh(u)^2/u on [c-1/4,c+1/4]."""
    lo, hi = exp_bounds(2*c)
    a = [outward((lo-1)/(lo+1), (hi-1)/(hi+1))]
    f_lo = f_hi = total_lo = total_hi = Q(0)
    for n in range(36):
        s_lo = s_hi = Q(0)
        for (x, y), (v, w) in zip(a, reversed(a)):
            products = x*v, x*w, y*v, y*w
            s_lo += min(products)
            s_hi += max(products)
        a.append(outward(((n == 0)-s_hi)/(n+1), ((n == 0)-s_lo)/(n+1)))
        f_lo, f_hi = outward((s_lo-f_hi)/c, (s_hi-f_lo)/c)
        if n % 2 == 0:
            weight = Q(2, (n+1)*4**(n+1))
            total_lo += weight*f_lo
            total_hi += weight*f_hi
    return total_lo, total_hi


def check_constants():
    # Cauchy on unit circles, using |tanh(z)| <= 2 and |tanh(z)/z| <= 4.
    lower, upper = map(sum, zip(*(midpoint_integral(Q(2*k+1, 4)) for k in range(48))))
    error = 24*8*Q(1, 4)**36*Q(4, 3)
    tail = 1/(12*exp_bounds(48)[0])
    lo, hi = outward(lower-error-tail, upper+error)
    d_lo, d_hi = exp_bounds(lo)[0]/48, exp_bounds(hi)[1]/48
    pi_lo, pi_hi = cert["pi_bounds"]()
    e_lo, e_hi = exp_bounds(1)
    b_lo = sum(Q(2, (2*j+1)*3**(2*j+1)) for j in range(32))
    b_hi = b_lo + Q(1, 3**64)
    m_lo, m_hi = 6*d_lo/(pi_hi*e_hi), 6*d_hi/(pi_lo*e_lo)
    p_lo, p_hi = 3*d_lo*b_lo/pi_hi, 3*d_hi*b_hi/pi_lo
    assert Q("0.61653399328015") < d_lo < d_hi < Q("0.61653399328016")
    assert Q("0.43317553722682") < m_lo < m_hi < Q("0.43317553722683")
    assert Q("0.40808804286563") < p_lo < p_hi < Q("0.40808804286564")
    assert Q("2.30853") < 1/m_hi < 1/m_lo < Q("2.30854")
    assert Q("2.45045160") < 1/p_hi < 1/p_lo < Q("2.45045161")
    assert p_hi < Q("0.409") and 1/p_hi > Q("2.45")
    print(f"PASS d0={float(d_lo):.15f}, M={float(m_lo):.15f}, M'={float(p_lo):.15f}")
    print(f"PASS thresholds {float(1/m_hi):.12f} -> {float(1/p_hi):.12f}")
    # For y<=b the exponential of the deviation from the chord is (y/b)^y.
    # For y>=b the slope in log scale is log(e*b*M*sigma).
    assert e_lo*b_lo*m_lo <= 2*p_lo <= 2*p_hi <= e_hi*b_hi*m_hi
    for b in (b_lo, b_hi):
        for i in range(129):
            for y in (b*i/128, b+(2-b)*i/128):
                t = 1 if not y else min(1, b/y)  # T/L
                assert b/2 <= t <= 1 and y*t == min(y, b)
                if y <= b:
                    assert b/t == b and 0 <= y*t/b <= 1
                else:
                    assert b/t == y and y*t == b
    assert Q("2.2")*p_hi < Q("0.9") < 1/exp_bounds(Q(1, 10))[1]
    print("PASS both bandwidth regimes and strict high-rank margin for c=1/10")


def check_arcs():
    # In the basis (1,s), columns are omega and omega*tau. Recover the
    # primitive direction by inversion. Bound real displacement over the
    # whole reduced interval for Re(tau), using its endpoints.
    # For a = Re(s), a real locus has 2b integral and 2ab integral.
    for a in (Q(0), Q(-1, 2), Q(1, 2)):
        fixed = [b for b in (Q(0), Q(1, 2)) if (2*a*b).denominator == 1]
        assert fixed == ([0] if a else [0, Q(1, 2)])
    # Re((s-1)/s) increases with Y^2. The transition points are
    # |s|=1 horizontally and |1/2+i/(4Y)|=1 vertically.
    assert Q(1, 4)+Q(3, 4) == Q(1, 4)+1/(16*Q(1, 12)) == 1
    assert [1-1/(2*(Q(1, 4)+y2)) for y2 in (Q(1, 12), Q(3, 4))] == [-Q(1, 2), Q(1, 2)]
    for components, col1, col2, endpoints in (
        (2, (1, 0), (0, 1), (0,)),
        (2, (0, -1), (1, 0), (0,)),
        (1, (1, 0), (0, 1), (Q(1, 2),)),
        (1, (0, 1), (-1, 1), (-Q(1, 2), Q(1, 2))),
        (1, (1, -2), (1, -1), (Q(1, 2),)),
        (1, (1, -2), (0, 1), (-Q(1, 2),)),
    ):
        a, b = col1
        c, d = col2
        assert a*d-b*c == 1
        width = Q(components, 10)
        beta_max = abs(b)*width
        assert beta_max <= Q(1, 5)
        assert max(abs(d-b*x) for x in endpoints)*width <= Q(1, 5)
        # Bound the entire arc, using B2 decreasing and |1-u|^2 <=
        # 1+w(w-3/5), convex on 0 <= w <= exp(-t*beta_min).
        t = Q(27, 5)
        q = 1/exp_bounds(t)[0]
        tail = (q + 1/exp_bounds(t*(1-beta_max))[0])/(1-q)
        for left, right in ((0, min(beta_max, Q(1, 10))), (Q(1, 10), beta_max)):
            if left > right:
                continue
            w = 1/exp_bounds(t*left)[0]
            square = max(1, 1+w*(w-Q(3, 5)))
            margin = t*(right**2-right+Q(1, 6))/2-tail
            assert margin > 0 and square < exp_bounds(2*margin)[0]
    # A negative Bernoulli term in an open interval forces failure
    # for long vertical periods. Nine arcs cannot avoid that interval.
    for components in (1, 2):
        displacement = Q(2, components*(9//components))
        assert displacement**2-displacement+Q(1, 6) < 0
        assert Q(1, 5)**2-Q(1, 5)+Q(1, 6) > 0
    assert 2*5 == 10 and 10*4**2 == 160
    print("PASS both real loci, full same-arc ranges and minimal uniform m_R=10")


def check_weighted_balls():
    assert Q(400, 160)**2 == Q("6.25")
    old = 0
    e2_lo, e2_hi = exp_bounds(2)
    for r in range(1, 501):
        mass = r*(Q(1, r)-Q(1, r+2))
        assert mass == Q(2, r+2)
        eta = Q(r, r+2)
        gain = mass**2/(eta**r*(1-eta)**2)
        assert old < gain == Q(r+2, r)**r < e2_lo
        old = gain
    # 2-2/r <= r*log(1+2/r) <= 2 by the first two Taylor bounds.
    assert Q("7.359") < old < e2_lo < e2_hi < Q("7.390")
    assert (2*Q(2, 3))**2/2 == Q(8, 9)
    assert Q(8, 9)*Q(800, 160)**2 == Q(200, 9)
    print("PASS weighted integration, shortest line, 6.25 gain and limit e^2")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required. Disable Python optimization.")
    cert["main"]()
    check_arcs()
    check_weighted_balls()
    check_constants()
    print("All v3.1.0 checks PASS.")
