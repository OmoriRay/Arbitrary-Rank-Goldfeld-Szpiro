"""Exact finite certificates for the paper. Python 3.10+, standard library only."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import factorial, isqrt
from pathlib import Path

GRID = 1 << 144


def root(x, degree=2):
    """Enclose a nonnegative rational root between consecutive dyadics."""
    assert x >= 0
    target = (x.numerator * GRID**degree) // x.denominator
    if degree == 2:
        k = isqrt(target)
    else:
        k, hi = 0, 1 << ((target.bit_length() + degree - 1) // degree)
        while hi - k > 1:
            mid = (k + hi) // 2
            if mid**degree <= target:
                k = mid
            else:
                hi = mid
    assert k**degree <= target < (k + 1)**degree
    return Q(k, GRID), Q(k + 1, GRID)


def atan_inverse(n):
    # Alternating series at 1/n. The last included term is negative.
    lo = sum(Q((-1)**i, (2*i + 1)*n**(2*i + 1)) for i in range(32))
    return lo, lo + Q(1, 65*n**65)


def pi_bounds():
    a, b = atan_inverse(5)
    c, d = atan_inverse(239)
    lower, upper = 16*a - 4*d, 16*b - 4*c
    assert 3 < lower < upper < Q(22, 7)
    assert upper - lower < Q(1, 10**40)
    return lower, upper


def invariants(model):
    a1, a2, a3, a4, a6 = model
    b2, b4, b6 = a1*a1 + 4*a2, a1*a3 + 2*a4, a3*a3 + 4*a6
    c4 = b2**2 - 24*b4
    c6 = -b2**3 + 36*b2*b4 - 216*b6
    delta, rem = divmod(c4**3 - c6**2, 1728)
    assert not rem and delta
    return c4, c6, delta


def scaled_period(c4, c6, delta):
    """Enclose Omega*H^(1/12), including all real components."""
    height = max(abs(c4)**3, c6**2)
    j = Q(c4**3, delta)
    assert height == abs(delta)*max(abs(j), abs(j-1728)) >= 864*abs(delta)
    g2, g3 = Q(c4, 12), Q(c6, 216)
    hi = 1 + abs(g2) + abs(g3)
    lo = -hi if delta < 0 else Q(0)

    def past_last_root(x):
        # For three roots, discard everything before the positive minimum.
        return (delta < 0 or 12*x*x >= g2) and (4*x*x - g2)*x >= g3

    assert not past_last_root(lo) and past_last_root(hi)
    for _ in range(240):
        mid = (lo + hi)/2
        if past_last_root(mid):
            hi = mid
        else:
            lo = mid
    assert not past_last_root(lo) and past_last_root(hi)
    low_square = 0 if lo <= 0 <= hi else min(lo*lo, hi*hi)
    bottom = 3*low_square - g2/4
    top = 3*max(lo*lo, hi*hi) - g2/4
    d, _ = root(height, 6)
    assert 6*max(-lo, hi) < d and 0 < bottom <= top <= d*d/16
    b_lo, b_hi = root(bottom)[0], root(top)[1]
    u_lo, u_hi = root(b_lo)[0], root(b_hi)[1]
    v_lo, v_hi = root(2*b_lo + 3*lo)[0]/2, root(2*b_hi + 3*hi)[1]/2
    # Monotonicity in each argument. One iteration orders the two means.
    for _ in range(16):
        u_lo, v_lo = (u_lo + v_lo)/2, root(u_lo*v_lo)[0]
        u_hi, v_hi = (u_hi + v_hi)/2, root(u_hi*v_hi)[1]
    pi_lo, pi_hi = pi_bounds()
    h_lo, h_hi = root(height, 12)
    components = 1 + (delta > 0)
    lower = components*pi_lo*h_lo/u_hi
    upper = components*pi_hi*h_hi/v_lo
    assert lower > 2*components*pi_hi
    assert 0 < upper - lower < Q(1, 10**18)
    return lower, upper


def check_statements(tex):
    # Freeze the numerical coefficients actually printed in the estimates.
    # Ignore TeX line wrapping, but reject a stale manuscript or checker.
    for term in (
        r"=2\pi c_\infty H^{-1/12}",
        r"\Reg_E=\Reg_{\SB}(E)=2^r\Reg_{[0]}(E)",
        r"R^2=\frac{\eta h}{1728\sigma}",
        r"K=\frac{400\sigma^2}{1-\eta}",
        r"\mu_E&\ge\frac{h}{1728\sigma(800\sigma^2)^2}",
        r"\left(\frac{h}{864\sigma r}\right)^r",
        r"R_T=\frac hT+2(e^{T/2}-1)",
        r"B_T=\frac{h\log 2}{T}+4(e^{T/2}-1)",
        r"T=2U-4\log U",
        r"\frac{h}{T}\log(1+e^{-1})+\frac{2}{T^2}+4(e^{T/2}-1)",
        r"e^{B_T}(2T/3)^r",
        r"(800\sigma^2)^2\left(576\sigma\,\frac{rT}{h}\right)^r",
        r"A=\log(1728d_0/(\pi e))",
        r"(2592s/T)^r",
        r"4m(e^{T/2}-1)",
    ):
        assert "".join(term.split()) in tex, f"Check manuscript coefficient in {term}"
    print("PASS manuscript constants match the certificate formulas")


def check_periods(tex):
    models = [
        (11, (0, -1, 1, -10, -20), -11**5, "-11^5", "6.613031"),
        (32, (0, 0, 0, 4, 0), -4096, "-4096", "9.760398"),
        (37, (0, 0, 1, -1, 0), 37, "37", "15.758453"),
        (389, (0, 1, 1, -2, 0), 389, "389", "16.202086"),
        (5077, (0, 0, 1, -7, 6), 5077, "5077", "17.774997"),
    ]
    for label, model, expected, delta_tex, value in models:
        c4, c6, delta = invariants(model)
        assert delta == expected
        lo, hi = scaled_period(c4, c6, delta)
        error = Q(1, 2*10**6)
        assert Q(value)-error < lo < hi < Q(value)+error
        row = "$" + str(label) + r"\mathrm{a}1$&$" + str(model).replace(" ", "")
        row += "$&$" + delta_tex + "$&" + str(1 + (delta > 0)) + "&" + value
        assert tex.count(row) == 1, label
        print(f"PASS {label}a1 scaled period rounds to {value}")

    scaled_period(*invariants((0, 0, 0, 0, 1)))
    b = 10**6
    for a6 in (2*b**3-1, -2*b**3+1, -2*b**3-1):
        c4, c6, delta = invariants((0, 0, 0, -3*b*b, a6))
        assert c4 == 144*b*b and delta == 432*(4*b**6 - a6**2)
        assert abs(Q(c4**3, delta)) > 10**20
        lo, hi = scaled_period(c4, c6, delta)
        if a6 > 0:
            assert lo > 90
        else:
            assert hi < 2*(1 + (delta > 0))*pi_bounds()[0] + Q(1, 10**12)
    print("PASS j=0, close roots and both sharpness limits")


def check_local_heights():
    assert all(12 % k == 0 for k in (1, 2, 3, 4))
    # t >= pi*sqrt(3) > 5. exp(19*t/20) > 16, pi < 4.
    assert 3*pi_bounds()[0]**2 > 25 and 19*5 > 20*4
    assert (Q(1, 6)-Q(1, 20))/2 - Q(1, 20) == Q(1, 120)
    assert 1 - Q(3*4, 20) - Q(2, 16-1) > 0
    # B2(2b)-4B2(b) and the periodicity correction in the Tate formula.
    def bern(x):
        return x*x - x + Q(1, 6)

    for k in range(-100, 101):
        b = Q(k, 20)
        assert bern(2*b) - 4*bern(b) == 2*b-Q(1, 2)
        assert bern(1+b) - bern(b) == 2*b

    # Remove the diagonal, using the common denominator 6*m^2.
    def energy(residues, m):
        n = len(residues)
        total = 0
        for i, a in enumerate(residues):
            for j, b in enumerate(residues):
                if i != j:
                    k = (a-b) % m
                    total += 6*k*(k-m) + m*m
        return total - (n*n - n*m*m)

    for m in range(1, 9):
        for n in range(1, 7):
            for residues in combinations_with_replacement(range(m), n):
                assert energy(residues, m) >= 0
    for m in range(1, 65):
        assert energy(list(range(m))*2, m) == 0
    # Symbolic proxy log weights for both reduction types, including f=m.
    for k in range(1, 33):
        places = [(1, k, 2), (k, k, 3), (2, k+1, 5)]
        h = sum(f*w for f, m, w in places)
        disc = sum(m*w for f, m, w in places)
        assert sum(Q(f*f*w, m) for f, m, w in places)*disc >= h*h
    print("PASS archimedean box, Tate identities and off-diagonal energy")


def check_lattices():
    # Gram matrix with 2 on the diagonal and -1 on the two adjacent
    # diagonals. Track its scaled determinant by a separate recurrence.
    det, scaled = [1, 2], [1, 4]
    # v_0=1, v_1=2, v_r=2*pi*v_(r-2)/r. Use pi > 3.
    vol = [Q(1), Q(2)]
    for r in range(501):
        if r >= 2:
            det.append(2*det[-1] - det[-2])
            scaled.append(4*scaled[-1] - 4*scaled[-2])
            vol.append(6*vol[-2]/r)
        assert det[r] == r+1 and scaled[r] == 2**r*det[r]
        if r == 0:
            continue
        assert vol[r]**2 >= Q(4, r)**r
        eta = Q(r, r+2)
        assert r*(1-eta) == 2*eta
        assert eta**r*(1-eta)**2 >= Q(1, 2)**(r+2)

    for n in range(1, 16):
        vectors = [(i*i-7, 3*i-n) for i in range(n)]
        pairs = sum((x-a)**2 + (y-b)**2 for x, y in vectors for a, b in vectors)
        cx, cy = (Q(sum(axis), n) for axis in zip(*vectors))
        variance = sum((x-cx)**2 + (y-cy)**2 for x, y in vectors)
        assert Q(12**2, 2)*pairs == 144*n*variance
        assert variance <= n*max((x-1)**2+(y+1)**2 for x, y in vectors)
    print("PASS determinant normalization and ball volumes r=0..500, variance")


def check_analytic():
    # Bound e by a Taylor polynomial and a geometric upper tail.
    low = sum(Q(1, factorial(i)) for i in range(9))
    high = low + Q(10, 9*factorial(9))
    assert 7 < low**2 < high**2 < 8 and high < 3
    # Integral of the squared upper polynomial divided by u, on [0,1].
    poly = {1: Q(1), 3: Q(-1, 3), 5: Q(2, 15)}
    integral = sum(a*b/(i+j) for i, a in poly.items() for j, b in poly.items())
    assert integral == Q(1306, 3375)
    assert Q(3, 4)*Q(2, 9) - Q(1, 28) == Q(1, 6)-Q(1, 28)
    assert integral - Q(1, 6) + Q(1, 28) < Q(2, 7) == 2*(Q(4, 3)-1)/(Q(4, 3)+1)
    # Lower bound d0 > 1/(2e), hence M>1 and log(2M)>2.
    assert Q(1728, 2*3*2*4*3) > 1
    assert Q(1728, 2*3*4*3) > 3**2
    # log(2) >= 2/3, log(4) < 3/2 via e^3 > 16.
    assert 2*(Q(2)-1)/(Q(2)+1) == Q(2, 3)
    assert low**3 > 16 and 2-4*Q(3, 8) == Q(1, 2)
    # z=exp(-xT), v=exp(-xt), c=cos(gamma T). Include the central residual.
    for i in range(1, 33):
        z = Q(i, 33)
        w = (1-z)/(1+z)
        cosh = (1+z*z)/(2*z)
        for j in range(i, 34):
            v = Q(j, 33)
            assert 0 <= (v-z*z/v)/(1-z*z) <= v
        for j in range(-32, 33):
            c = Q(j, 32)
            ratio = (cosh-c)/(cosh+1)
            assert w*w <= ratio <= 1
            if c == 1:
                assert 1-ratio == 4*z/(1+z)**2 == 1-w*w
    # Triangle and gamma majorants. t/T ranges over a rational grid.
    for i in range(1025):
        u = Q(i, 1024)
        assert 2*u*(1-u) <= Q(1, 2)
    for n in range(2, 2049):
        lo, _ = root(n)
        _, prev = root(n-1)
        assert 1/lo <= 2*(lo-prev)
    # Bound h/X by 1, exp(T/2)/X by 1/U^2. Check the extremes of T/U.
    for u in (4, 5, 10, 100, 10**6):
        for t in (Q(u, 2), Q(2*u)):
            assert 2/t <= 1 and 2/t**2 <= 2*Q(2, 3)/t
            assert 1/t + Q(4, u*u) <= Q(3, u)
            assert 1 + 4*t/(u*u) <= 3  # h >= e^4 gives X/h <= 2
    print("PASS rank and strip majorants, central residual, d0 and bandwidth")


def check_combination():
    assert 16**2 == 2*128 and 12*144 == 1728
    assert 20**2 == 400 and 400*2 == 800
    assert Q(2, 3)*864 == 576 and 576*3 == 1728 and 864*3 == 2592
    for sigma in (Q(1), Q(7, 3), Q(6), Q(10**8)):
        h = Q(101, 3)
        for r in (1, 2, 3, 20, 100):
            for eta in (Q(1, 2), Q(r, r+2)):
                radius2 = eta*h/(1728*sigma)
                count = 400*sigma**2/(1-eta)
                n = count/400
                assert (n*n*h/sigma - n*sigma*h)/12 == 144*n*n*radius2
                if eta == Q(1, 2):
                    assert 2*radius2/count**2 == h/(1728*sigma*(800*sigma**2)**2)
                    reg = (4*radius2/r)**r/count**2
                    t = Q(11, 4)
                    assert (2*t/3)**r/reg == (800*sigma**2)**2*(576*sigma*r*t/h)**r
                if eta == Q(r, r+2):
                    assert count**2/eta**r == (400*sigma**2)**2*Q(r+2, 2)**2*Q(r+2, r)**r
                    # Clear d0, T^r and the exact v_r^2 before comparing (fine).
                    direct = count**2/radius2**r
                    optimized = (400*sigma**2)**2*(1728*sigma/h)**r
                    assert direct == optimized*Q(r+2, r)**r*Q(r+2, 2)**2
    # Monotonicity in the change from conductor to height for A, log h >= 2.
    for t in (Q(0), Q(1, 10), Q(1), Q(10**6)):
        assert -1 + 2/(2+t) <= 0
    print("PASS finite regulator, rank cancellation and height normalization")


def main():
    if not __debug__:
        raise SystemExit("Assertions required. Disable Python optimization.")
    tex = (Path(__file__).resolve().parents[1] / "paper/main.tex").read_text(encoding="ascii")
    tex = "".join(tex.split())
    check_statements(tex)
    check_periods(tex)
    check_local_heights()
    check_lattices()
    check_analytic()
    check_combination()
    print("All exact certificate checks PASS.")


if __name__ == "__main__":
    main()
