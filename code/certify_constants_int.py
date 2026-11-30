"""Integer-only certificate for every number the proof of Theorem 1 takes from a computer, except Lemma 9
(whose certificate is recheck_middle_int.py).

Kite, Mon 11/30/2026. Run: /usr/bin/python3 -I certify_constants_int.py  (standard library only; reads nothing).
Writes ../numbers/certify_constants_int.txt.

What it checks, from the values printed in the paper:
  Lemma 6: K0 in [0.15549027, 0.15564569], computed here from the closed form
           K0 = gamma_E - log(pi) + 4 log M,  M = agm(1, sqrt 2)  (Gauss's arithmetic-geometric mean),
           instead of the alternating series used by certify_constants.py; then gamma_min = 3.5496052,
           z0 <= 0.0189943, the monotonicity of f, and Re psi > 0.7529.
  Lemma 7: C_I <= 1.4853676, by its own upper Riemann sum on a different tiling of [0, 40].
  Lemma 8: 2/log(phi) > 4.156.
  Section 7: the closing inequalities on [100, 289] and [289, infinity), and the margins of Section 10.
  The hand route of Section 10, item 2: the two pieces [4, 5] and [5, 7], the closing on [7, 289],
           and its margins.

Arithmetic. A real number is enclosed in [lo, hi] / 2^W with Python integers lo <= hi (W = 200).
Sums are exact; products and quotients round lower ends down and upper ends up. exp, log, atan and
sqrt are increasing, so an interval is mapped through its two end points, each by a series whose
truncation is bracketed explicitly:
  exp:  e^y for 0 <= y <= 1/8 from the Taylor series (positive terms; everything after a term t
        is at most (8/7) t), then squared j times; e^(-y) = 1/e^y.
  log:  log x = e log 2 + 2 atanh(z), z = (m - 1)/(m + 1) in [0, 1/3), m = x / 2^e in [1, 2);
        positive terms; everything from a term t on is at most t/(1 - r^2), where r is the rounded-up z,
        and even after rounding r < 1/2, so this is below (4/3) t, and the code adds 2t; log 2 = 2 atanh(1/3).
  atan: the alternating series for 0 <= u <= 1/2 (consecutive partial sums bracket the value), after
        atan y = pi/4 + atan((y - 1)/(y + 1)) for 1/2 < y <= 2 and atan y = pi/2 - atan(1/y) for y > 2.
  pi:   Machin's formula pi = 16 atan(1/5) - 4 atan(1/239), alternating series in exact rationals.
  sqrt: the integer square root, rounded down for lower ends and up for upper ends.
This program shares no arithmetic code with certify_constants.py, which uses mpmath's intervals.
"""
import os
import sys
from fractions import Fraction
from math import isqrt

W = 200
ONE = 1 << W
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "numbers", "certify_constants_int.txt")
log_lines = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    log_lines.append(s)


def fail(msg):
    say("CHECK FAILED: " + msg)
    raise SystemExit(1)


def cdiv(n, d):  # ceil(n / d) for integers, d != 0
    return -((-n) // d)


# ------------------------------------------------------------------ intervals of integers / 2^W
class R:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        if lo > hi:
            raise ValueError("empty interval")
        self.lo, self.hi = lo, hi

    @staticmethod
    def q(x):
        """The exact rational x (int, Fraction or decimal string), rounded outward to the grid."""
        x = Fraction(x)
        return R((x.numerator * ONE) // x.denominator, cdiv(x.numerator * ONE, x.denominator))

    def __add__(a, b):
        b = _r(b)
        return R(a.lo + b.lo, a.hi + b.hi)

    __radd__ = __add__

    def __neg__(a):
        return R(-a.hi, -a.lo)

    def __sub__(a, b):
        b = _r(b)
        return R(a.lo - b.hi, a.hi - b.lo)

    def __rsub__(a, b):
        return _r(b) - a

    def __mul__(a, b):
        b = _r(b)
        p = (a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi)
        return R(min(p) >> W, cdiv(max(p), ONE))

    __rmul__ = __mul__

    def __truediv__(a, b):
        b = _r(b)
        if b.lo <= 0 <= b.hi:
            raise ZeroDivisionError("divisor interval contains 0")
        num = (a.lo * ONE, a.hi * ONE)
        den = (b.lo, b.hi)
        return R(min(n // d for n in num for d in den), max(cdiv(n, d) for n in num for d in den))

    def __rtruediv__(a, b):
        return _r(b) / a

    def sq(a):
        if a.lo >= 0:
            return R(a.lo * a.lo >> W, cdiv(a.hi * a.hi, ONE))
        if a.hi <= 0:
            return R(a.hi * a.hi >> W, cdiv(a.lo * a.lo, ONE))
        return R(0, cdiv(max(a.lo * a.lo, a.hi * a.hi), ONE))

    def absmax(a):  # an upper bound for |x| over the interval, as a point interval
        m = max(abs(a.lo), abs(a.hi))
        return R(m, m)

    def up(a):  # the upper end, as a point interval
        return R(a.hi, a.hi)


def _r(x):
    return x if isinstance(x, R) else R.q(x)


def dec(v, digits, up):
    s = 10 ** digits
    n = cdiv(v * s, ONE) if up else (v * s) // ONE
    sign = "-" if n < 0 else ""
    n = abs(n)
    return f"{sign}{n // s}.{n % s:0{digits}d}"


def fmt(x, digits=12):
    return f"[{dec(x.lo, digits, False)}, {dec(x.hi, digits, True)}]"


def below(x, c):  # certified x < c (c rational)
    return x.hi < R.q(c).lo


def above(x, c):  # certified x > c
    return x.lo > R.q(c).hi


# ------------------------------------------------------------------ elementary functions
def _exp_taylor(y, upper):
    """Lower or upper bound for 2^W e^(y / 2^W), 0 <= y <= 2^W / 8 (+1)."""
    s = t = ONE
    k = 0
    while True:
        k += 1
        if upper:
            t = cdiv(cdiv(t * y, ONE), k)
            if t <= 1:
                return s + 2 * t  # this term and all later ones: at most (8/7) t
            s += t
        else:
            t = (t * y >> W) // k
            if t == 0:
                return s
            s += t


def exp_pt(v):
    """(lo, hi) with lo <= 2^W e^(v / 2^W) <= hi."""
    if v < 0:
        lo, hi = exp_pt(-v)
        return ONE * ONE // hi, cdiv(ONE * ONE, lo)
    j = 0
    while cdiv(v, 1 << j) > ONE >> 3:
        j += 1
    lo, hi = _exp_taylor(v >> j, False), _exp_taylor(cdiv(v, 1 << j), True)
    for _ in range(j):
        lo, hi = lo * lo >> W, cdiv(hi * hi, ONE)
    return lo, hi


def _atanh_series(z, upper):
    """Lower or upper bound for 2^W atanh(z / 2^W), 0 <= z <= 2^W / 3 (+1)."""
    z2 = cdiv(z * z, ONE) if upper else z * z >> W
    s, p, k = 0, z, 0
    while True:
        if upper:
            t = cdiv(p, 2 * k + 1)
            if t <= 1:
                return s + 2 * t  # this term and all later ones: at most t/(1 - r^2) < (4/3) t, since r < 1/2 even after rounding
            s += t
            p = cdiv(p * z2, ONE)
        else:
            t = p // (2 * k + 1)
            if t == 0:
                return s
            s += t
            p = p * z2 >> W
        k += 1


LOG2 = (2 * _atanh_series(ONE // 3, False), 2 * _atanh_series(cdiv(ONE, 3), True))


def log_pt(v):
    """(lo, hi) with lo <= 2^W log(v / 2^W) <= hi, v > 0."""
    if v <= 0:
        raise ValueError("log of a non-positive number")
    n = v.bit_length()
    e = n - 1 - W  # v / 2^W = 2^e m with m = v / 2^(n-1) in [1, 2)
    A, B = v - (1 << (n - 1)), v + (1 << (n - 1))  # z = (m - 1)/(m + 1) = A / B in [0, 1/3)
    llo = 2 * _atanh_series((A * ONE) // B, False)
    lhi = 2 * _atanh_series(cdiv(A * ONE, B), True)
    if e >= 0:
        return e * LOG2[0] + llo, e * LOG2[1] + lhi
    return e * LOG2[1] + llo, e * LOG2[0] + lhi


def _atan_frac(x, terms):
    """Exact rational bounds for atan(x), 0 < x < 1, from two consecutive partial sums."""
    s, p, prev = Fraction(0), Fraction(x), None
    for k in range(terms):
        prev = s
        s = s + p / (2 * k + 1) if k % 2 == 0 else s - p / (2 * k + 1)
        p *= x * x
    return min(s, prev), max(s, prev)


_a5 = _atan_frac(Fraction(1, 5), 80)
_a239 = _atan_frac(Fraction(1, 239), 30)
_pi_lo, _pi_hi = 16 * _a5[0] - 4 * _a239[1], 16 * _a5[1] - 4 * _a239[0]
PI = R((_pi_lo.numerator * ONE) // _pi_lo.denominator, cdiv(_pi_hi.numerator * ONE, _pi_hi.denominator))
PI2 = R(PI.lo >> 1, cdiv(PI.hi, 2))
PI4 = R(PI.lo >> 2, cdiv(PI.hi, 4))


def _atan_series(u, upper):
    """Lower or upper bound for 2^W atan(u / 2^W), 0 <= u <= 2^W / 2 (+1): alternating series."""
    u2lo, u2hi = u * u >> W, cdiv(u * u, ONE)
    plo = phi = u  # bounds for u^(2k+1)
    s, k = 0, 0
    while True:
        if k % 2 == 0:
            s += cdiv(phi, 2 * k + 1) if upper else plo // (2 * k + 1)
        else:
            s -= plo // (2 * k + 1) if upper else cdiv(phi, 2 * k + 1)
        # an upper bound ends on an added term, a lower bound on a subtracted one
        if cdiv(phi, 2 * k + 1) <= 1 and (k % 2 == 0) == upper:
            return s
        plo, phi = plo * u2lo >> W, cdiv(phi * u2hi, ONE)
        k += 1


def _atan_signed(u, upper):
    return _atan_series(u, upper) if u >= 0 else -_atan_series(-u, not upper)


def atan_pt(v):
    """(lo, hi) with lo <= 2^W atan(v / 2^W) <= hi."""
    if v < 0:
        lo, hi = atan_pt(-v)
        return -hi, -lo
    if 2 * v <= ONE:
        return _atan_series(v, False), _atan_series(v, True)
    if v <= 2 * ONE:  # atan y = pi/4 + atan(u), u = (y - 1)/(y + 1) in (-1/3, 1/3]
        n, d = v - ONE, v + ONE
        return PI4.lo + _atan_signed((n * ONE) // d, False), PI4.hi + _atan_signed(cdiv(n * ONE, d), True)
    wlo, whi = (ONE * ONE) // v, cdiv(ONE * ONE, v)  # 1/y in (0, 1/2)
    return PI2.lo - _atan_series(whi, True), PI2.hi - _atan_series(wlo, False)


def EXP(x):
    x = _r(x)
    return R(exp_pt(x.lo)[0], exp_pt(x.hi)[1])


def LOG(x):
    x = _r(x)
    return R(log_pt(x.lo)[0], log_pt(x.hi)[1])


def ATAN(x):
    x = _r(x)
    return R(atan_pt(x.lo)[0], atan_pt(x.hi)[1])


def SQRT(x):
    x = _r(x)
    if x.lo < 0:
        raise ValueError("sqrt of a negative number")
    n = x.hi * ONE
    r = isqrt(n)
    return R(isqrt(x.lo * ONE), r if r * r == n else r + 1)


def COSH(x):
    return (EXP(x) + EXP(-x)) / 2


# ------------------------------------------------------------------ the paper's printed values
K0_LO, K0_HI = Fraction("0.15549027"), Fraction("0.15564569")
GMIN = Fraction("3.5496052")
Z0 = Fraction("0.0189943")
CI = Fraction("1.4853676")
H289 = Fraction("2.990")

say(f"certify_constants_int.py: integers only, W = {W} bits. pi in {fmt(PI, 15)}, log 2 in {fmt(R(*LOG2), 15)}")

# ------------------------------------------------------------------ Lemma 6
# Euler's constant: 1/(2(n+1)) < H_n - log n - gamma < 1/(2n)
n = 1 << 15
Hn = R(sum(ONE // k for k in range(1, n + 1)), sum(cdiv(ONE, k) for k in range(1, n + 1)))
base = Hn - LOG(n)
EG = R((base - Fraction(1, 2 * n)).lo, (base - Fraction(1, 2 * (n + 1))).hi)
say(f"Euler's constant in {fmt(EG)}  (harmonic bracket, n = 2^15)")
# Gauss's arithmetic-geometric mean: b_k <= agm(1, sqrt 2) <= a_k for every k >= 1
a, b = R.q(1), SQRT(2)
for _ in range(8):
    a, b = (a + b) / 2, SQRT(a * b)
M = R(b.lo, a.hi)
say(f"M = agm(1, sqrt 2) in {fmt(M, 15)}")
K0 = EG - LOG(PI) + 4 * LOG(M)
say(f"K0 = gamma_E - log pi + 4 log M in {fmt(K0, 15)}")
if not (K0.lo >= R.q(K0_LO).hi and K0.hi <= R.q(K0_HI).lo):
    fail("K0 is not inside the paper's interval [0.15549027, 0.15564569]")
say("  inside the paper's interval [0.15549027, 0.15564569]: yes")
# gamma_min: every zero pair has 2/(1/4 + gamma^2) <= K0 <= K0_HI, so gamma^2 >= 2/K0_HI - 1/4 >= GMIN^2 (exact rationals)
if not (Fraction(1, 4) + GMIN * GMIN <= 2 / K0_HI):
    fail("1/4 + 3.5496052^2 <= 2/0.15564569")
say(f"gamma_min: 1/4 + 3.5496052^2 = {dec(R.q(Fraction(1, 4) + GMIN * GMIN).hi, 10, True)} <= 2/0.15564569 = {dec(R.q(2 / K0_HI).lo, 10, False)} (compared as exact rationals; printed rounded up and down)")
# z0 <= K0_HI f(gamma_min) <= 2 |Gamma(1/2 + i gamma_min)| = 2 sqrt(pi / cosh(pi gamma_min))
g_half = 2 * SQRT(PI / COSH(PI * GMIN))
say(f"2 |Gamma(1/2 + 3.5496052 i)| in {fmt(g_half, 15)}")
if not below(g_half, Z0):
    fail("2 |Gamma(1/2 + i gamma_min)| <= 0.0189943")
say("  <= 0.0189943: yes")
# f(gamma) = sqrt(pi/cosh(pi gamma)) (1/4 + gamma^2) decreases for gamma >= 2: (log f)' <= 1 - (pi/2) tanh(2 pi) < 0
tanh2pi = 1 - 2 / (EXP(4 * PI) + 1)
mono = 1 - PI / 2 * tanh2pi
say(f"1 - (pi/2) tanh(2 pi) in {fmt(mono)}")
if not mono.hi < 0:
    fail("1 - (pi/2) tanh(2 pi) < 0")
# Re psi(sigma + i gamma) >= log gmin - 1/(2 gmin) - 1/3 - 1/(2 gmin^2)
g = R.q(GMIN)
psi_lb = LOG(g) - 1 / (2 * g) - Fraction(1, 3) - 1 / (2 * g.sq())
say(f"Re psi lower bound in {fmt(psi_lb)}")
if not above(psi_lb, "0.7529"):
    fail("Re psi bound > 0.7529")

# ------------------------------------------------------------------ Lemma 7
# zeta(3/2) <= sum_{k <= N} k^(-3/2) + 2/sqrt(N),  zeta(3) >= sum_{k <= N} k^(-3) + 1/(2 (N+1)^2)
N = 1 << 17
z32 = 0
z3 = 0
for k in range(1, N + 1):
    s_lo = isqrt(k << (2 * W))  # floor(2^W sqrt(k))
    z32 += cdiv(ONE * ONE, k * s_lo)
    z3 += ONE // (k * k * k)
z32_hi = R(z32, z32) + 2 / SQRT(N)
z3_lo = R(z3, z3) + Fraction(1, 2 * (N + 1) ** 2)
lam2 = LOG(z32_hi.up()).up()  # |log L(3/2 + it)| <= log zeta(3/2)
lam1 = LOG(z32_hi.up() / R(z3_lo.lo, z3_lo.lo)).up()  # log|L(3/2 + it)| >= -log(zeta(3/2)/zeta(3))
say(f"zeta(3/2) <= {dec(z32_hi.hi, 12, True)}, zeta(3) >= {dec(z3_lo.lo, 12, False)}, lambda2 <= {dec(lam2.hi, 12, True)}, lambda1 <= {dec(lam1.hi, 12, True)}")
LOG4PI = LOG(4 / PI)
A8 = Fraction(33, 4)  # w = 1/4 + 8 + i y


def im_loggamma_quarter(y):
    """Enclosure of Im loggamma(1/4 + i y) for an interval y >= 0: shift by 8, then Stirling with
    three terms at w = 33/4 + i y:  Im[(w - 1/2) log w - w + 1/(12 w) - 1/(360 w^3)] =
    (31/4) atan(y/a) + y log|w| - y - y/(12 |w|^2) + (3 a^2 y - y^3)/(360 |w|^6),  a = 33/4,
    remainder at most (8/1260) |w|^-5; minus sum_{k<8} atan(y/(k + 1/4))."""
    w2 = A8 * A8 + y.sq()
    main = (Fraction(31, 4) * ATAN(y / A8) + y * (LOG(w2) / 2) - y - y / (12 * w2)
            + (3 * A8 * A8 * y - y * y.sq()) / (360 * w2 * w2 * w2))
    rem = Fraction(8, 1260) / (SQRT(w2) * w2 * w2)
    shift = R.q(0)
    for k in range(8):
        shift = shift + ATAN(y / (Fraction(k) + Fraction(1, 4)))
    val = main - shift
    return R(val.lo - rem.hi, val.hi + rem.hi)


NPLUS_COEF = PI * K0_HI  # 2 pi N+(t) <= pi K0 (1/4 + t^2) once t > gamma_min; N+(t) = 0 for t <= gamma_min


def H_major(ta, tb):
    """Upper bound for |H(t)| on [ta, tb], from Lemma 4: H = F + 2 pi i N+."""
    t = R(R.q(ta).lo, R.q(tb).hi)
    c = LOG4PI + LOG(Fraction(1, 16) + t.sq() / 4) / 2
    re = R((c - lam1).lo, (c + lam2).hi)
    imF = -(t * LOG4PI) - ATAN(2 * t) - 2 * im_loggamma_quarter(t / 2)
    im = imF.absmax() + lam2
    if tb > GMIN:
        im = im + NPLUS_COEF * (Fraction(1, 4) + Fraction(tb) ** 2)
    return SQRT(re.absmax().sq() + im.sq()).up()


def g_up(t):  # |Gamma(-1/2 + i t)| = sqrt(pi / ((1/4 + t^2) cosh(pi t))), decreasing in t >= 0
    t = R.q(t)
    return SQRT(PI / ((Fraction(1, 4) + t.sq()) * COSH(PI * t))).up()


# tiling: steps 1/256 on [0, 8] and 1/64 on [8, 40]; g at left ends (g decreases), sup|H| over each piece
total = R.q(0)
pieces = 0
t = Fraction(0)
while t < 40:
    h = Fraction(1, 256) if t < 8 else Fraction(1, 64)
    t1 = t + h
    total = total + g_up(t) * H_major(t, t1) * h
    t = t1
    pieces += 1
T = 40
tail = 2 * SQRT(2 * PI) * EXP(-PI * T / 2) * (2 * T / PI + 4 / PI.sq())
CI_int = (total.up() + tail.up()) / PI
say(f"C_I <= {dec(CI_int.hi, 12, True)}  (upper Riemann sum on {pieces} pieces of [0, 40]; tail beyond 40 <= {dec(tail.hi, 30, True)})")
if not CI_int.hi <= R.q(CI).lo:
    fail("C_I <= 1.4853676")
say("  <= 1.4853676: yes")
# constants used in the proof of the tail bound |H(t)| <= 2 t^2 for t >= 40
say(f"tail-bound constants: log(4/pi) <= {dec(LOG4PI.hi, 6, True)}, lambda2 <= {dec(lam2.hi, 6, True)}, pi K0 <= {dec(NPLUS_COEF.hi, 6, True)}, log 40 <= {dec(LOG(40).hi, 6, True)}")

# ------------------------------------------------------------------ Lemma 8
phi = (1 + SQRT(5)) / 2
xA = 2 / LOG(phi)
say(f"Lemma 8: 2/log(phi) in {fmt(xA)}")
if not above(xA, "4.156"):
    fail("2/log(phi) > 4.156")


# ------------------------------------------------------------------ Section 7: x >= 100
LN2 = R(*LOG2)
h289 = (17 - R.q(Fraction(1, 17))) / LOG(289)
say(f"h(289) = (17 - 1/17)/log 289 in {fmt(h289)}")
if not below(h289, H289):
    fail("h(289) < 2.990")
mid = LN2 - H289 * Z0 - CI / 10
say(f"100 <= x <= 289: log 2 - 2.990 z0 - C_I/10 in {fmt(mid)}")
if not (above(mid, "0.4878") and R.q(CI / 10).hi <= R.q("0.14854").lo):
    fail("closing on [100, 289] > 0.4878 (with C_I/10 <= 0.14854)")
E1 = EXP(1)
big_const = LN2 - 1 / (6 * E1) - Fraction(CI) / 17
big_slope = 1 / (3 * E1) - Z0
say(f"x >= 289: log 2 - 1/(6e) - C_I/17 in {fmt(big_const)}, 1/(3e) - z0 in {fmt(big_slope)}")
if not (above(big_const, "0.5444") and above(big_slope, "0.1036")):
    fail("closing on [289, infinity)")
# margins (Section 10): the range x >= 100 closes for C_I < min(10 (log 2 - 2.990 z0), 17 (log 2 - 1/(6e)))
# and for z0 < min((log 2 - C_I/10)/2.990, 1/(3e))
mCI = 10 * (LN2 - H289 * Z0)
mCI2 = 17 * (LN2 - 1 / (6 * E1))
mz0 = (LN2 - CI / 10) / H289
mz02 = 1 / (3 * E1)
say(f"margins from x = 100: closes for C_I < {dec(min(mCI.lo, mCI2.lo), 6, False)} (z0 held), or z0 < {dec(min(mz0.lo, mz02.lo), 6, False)} (C_I held)")
if not (above(mCI, "6.36") and above(mCI2, "6.36") and above(mz0, "0.1226") and above(mz02, "0.1226")):
    fail("margins from x = 100")


# ------------------------------------------------------------------ the hand route on [4, 7], and the closing from x = 7
def piece(a, b):
    """Lower bound for S on [a, b]: p = 3, 7, 11 at x = a; p = 5, 13, 17 and all n >= 29, n = 1 (4), at x = b."""
    a, b = Fraction(a), Fraction(b)
    pos = EXP(R.q(-3 / a)) + EXP(R.q(-7 / a)) + EXP(R.q(-11 / a))
    neg = EXP(R.q(-5 / b)) + EXP(R.q(-13 / b)) + EXP(R.q(-17 / b))
    tail9 = EXP(R.q(-29 / b)) / (1 - EXP(R.q(-4 / b)))
    return pos, neg, tail9, pos - neg - tail9


for (a9, b9, need) in ((4, 5, "0.229"), (5, 7, "0.135")):
    pos, neg, tl, v = piece(a9, b9)
    say(f"hand route, piece [{a9}, {b9}]: positive {fmt(pos, 8)}, negative {fmt(neg, 8)}, tail {fmt(tl, 8)}, S >= {fmt(v, 8)}")
    if not above(v, need):
        fail(f"hand piece [{a9}, {b9}] > {need}")
hand = LN2 - H289 * Z0 - CI / SQRT(7)
say(f"hand route, 7 <= x <= 289: log 2 - 2.990 z0 - C_I/sqrt 7 in {fmt(hand)}")
if not above(hand, "0.0749"):
    fail("closing on [7, 289] > 0.0749")
hCI = SQRT(7) * (LN2 - H289 * Z0)
hz0 = (LN2 - CI / SQRT(7)) / H289
say(f"margins from x = 7: closes for C_I < {dec(hCI.lo, 6, False)} (z0 held), or z0 < {dec(hz0.lo, 6, False)} (C_I held)")
if not (above(hCI, "1.68") and above(hz0, "0.044")):
    fail("margins from x = 7")

say("All checks passed.")
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, "w") as fh:
    fh.write("\n".join(log_lines) + "\n")
sys.exit(0)
