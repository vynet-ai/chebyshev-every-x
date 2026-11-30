"""Interval-arithmetic (mpmath) check of the constants of Lemmas 6 and 7 and the closing inequalities of
Section 7 (x >= 100), as numbered in the paper; also the hand route of Section 10, item 2 (two pieces on
[4, 7] and the closing on [7, 289]). The certificate for the same numbers is certify_constants_int.py.

Kite, Sun 11/29/2026; the hand route added Mon 11/30/2026. Run: /usr/bin/python3 certify_constants.py  (mpmath only, from the user site, so no -I; reads nothing).
Every number below is an interval computed with mpmath's interval context (mp.iv), using only
+ - * /, sqrt, exp, log, atan2, complex log, and the interval constants pi and euler. No special
function (zeta, gamma, loggamma) is evaluated in interval arithmetic; where one is needed it is
bounded by an explicit series with an explicit remainder, stated next to the code.

Writes ../numbers/certify_constants.txt.
"""
import os
import sys

import mpmath as mp

iv = mp.iv
iv.prec = 120

# ---- Outward widening of every transcendental interval result ----
# mpmath 1.3.0 evaluates an interval exp, log, sqrt or atan2 at the end points with directed rounding,
# and for exp and atan2 that rounding is not always outward: the value is first computed with a few
# guard bits (mpf_exp at prec+14 bits; mpf_atan2 from a quotient and an arctangent at prec+4 bits, both
# in libmp/libelefun.py) and only then rounded in the requested direction, so it can land on the wrong
# side of the true value by the error made before that last rounding, which we expect to be below one
# unit in the last place (ulp); mpmath states no bound for it. Tests found misses of up to 0.15 ulp for atan2 (and so for the imaginary part of a
# complex log) and 2e-4 ulp for exp, and none for log and sqrt. Every exp, log, sqrt, atan2, complex
# log and pi below is therefore widened on both sides by |value| * 2^-80 + 2^-110, which is at least
# 2^39 ulp at 120 bits (an ulp of v is at most |v| 2^(1-prec)). + - * / of intervals round outward in
# mpmath and are used as they are.
_raw = {name: getattr(iv, name) for name in ("exp", "log", "sqrt", "atan2")}
_REL = mp.mpf(2) ** -80
_ABS = mp.mpf(2) ** -110


def _w(v):
    if isinstance(v, type(iv.mpc(1, 1))):
        return iv.mpc(_w(v.real), _w(v.imag))
    v = iv.mpf(v)
    d = max(abs(v.a), abs(v.b)) * _REL + _ABS
    return iv.mpf([v.a - d, v.b + d])


def EXP(x):
    return _w(_raw["exp"](x))


def LOG(x):
    return _w(_raw["log"](x))


def SQRT(x):
    return _w(_raw["sqrt"](x))


def ATAN2(y, x):
    return _w(_raw["atan2"](y, x))


PI_W = _w(iv.pi)
# ---- end of widening ----
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "numbers", "certify_constants.txt")
log_lines = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    log_lines.append(s)


def up(x):
    return x.b


def lo(x):
    return x.a


ONE = iv.mpf(1)
PI = PI_W
LOG4PI = LOG(4 / PI)

# ---------------------------------------------------------------- Lemma 6: K0
# L(1, chi_-4) = pi/4 (Leibniz).  L'(1) = sum_{j>=1} (-1)^(j+1) log(2j+1)/(2j+1): alternating, and
# log(t)/t decreases for t >= 3 > e, so L'(1) lies between consecutive partial sums.
N = 50000
s = iv.mpf(0)
P_even = None
for j in range(1, 2 * N + 2):
    term = LOG(iv.mpf(2 * j + 1)) / (2 * j + 1)
    s = s + term if j % 2 == 1 else s - term
    if j == 2 * N:
        P_even = s
P_odd = s
Lp1 = iv.mpf([lo(P_even), up(P_odd)])
L1 = PI / 4
say("L'(1, chi_-4) in", Lp1, " (alternating-series bracket, 2N =", 2 * N, "terms)")
# Euler's constant: interval constant, cross-checked with 1/(2(n+1)) < H_n - log n - gamma < 1/(2n)
n = 20000
H = iv.mpf(0)
for k in range(1, n + 1):
    H = H + ONE / k
g_bracket = iv.mpf([lo(H - LOG(iv.mpf(n)) - ONE / (2 * n)), up(H - LOG(iv.mpf(n)) - ONE / (2 * (n + 1)))])
say("Euler gamma: harmonic bracket (used)", g_bracket, " interval constant (cross-check only)", iv.euler)
EG = g_bracket   # the elementary harmonic bracket, not the interval constant
if not (lo(g_bracket) <= up(iv.euler) and lo(iv.euler) <= up(g_bracket)):
    raise SystemExit("check failed: the harmonic bracket and the interval constant for Euler's gamma do not overlap")
K0 = 2 * Lp1 / L1 + LOG4PI - EG
say("K0 = sum over zeros of 1/(1/4+gamma^2) in", K0)
# cross-check: closed form gamma + 6 log 2 + 5 log pi - 8 log Gamma(1/4), Gamma(1/4)^2 = 2 pi sqrt(2 pi)/AGM(1, sqrt 2)
a, b = iv.mpf(1), SQRT(iv.mpf(2))
for _ in range(12):
    a, b = (a + b) / 2, SQRT(a * b)
agm = iv.mpf([lo(b) if lo(b) < lo(a) else lo(a), up(a) if up(a) > up(b) else up(b)])
G14 = SQRT(2 * PI * SQRT(2 * PI) / agm)
K0_closed = EG + 6 * LOG(iv.mpf(2)) + 5 * LOG(PI) - 8 * LOG(G14)
say("closed form (cross-check, not used):", K0_closed, " Gamma(1/4) in", G14)
K_hi = up(K0)
if not (K_hi < 0.16):
    raise SystemExit("check failed: K0 < 0.16")
if not (K_hi <= lo(iv.mpf("0.15564569")) and lo(K0) >= up(iv.mpf("0.15549027"))):
    raise SystemExit("check failed: K0 inside the printed interval [0.15549027, 0.15564569]")
say("K0 lies inside the interval printed in the paper, [0.15549027, 0.15564569]")

# every zero pair: 2/(1/4+g^2) <= K0  =>  |g| >= gmin
gmin = SQRT(2 / iv.mpf(K_hi) - iv.mpf(1) / 4)
gmin_lo = lo(gmin)
say("every zero has |gamma| >=", gmin_lo)


def cosh(x):
    return (EXP(x) + EXP(-x)) / 2


def f_gamma(gam):  # |Gamma(1/2+i g)| (1/4+g^2) = sqrt(pi/cosh(pi g)) (1/4+g^2)
    return SQRT(PI / cosh(PI * gam)) * (iv.mpf(1) / 4 + gam * gam)


fmax = up(f_gamma(iv.mpf(gmin_lo)))
z0 = iv.mpf(K_hi) * iv.mpf(fmax)
z0_up = up(z0)
say("f(gmin) <=", fmax, "  z0 = sum over zeros of |Gamma(1/2+i gamma)| <=", z0_up)
# f decreasing for g >= 2: d/dg log f = -(pi/2) tanh(pi g) + 2g/(1/4+g^2) <= -(pi/2) tanh(2 pi) + 1 < 0
tanh2pi = (EXP(4 * PI) - 1) / (EXP(4 * PI) + 1)
say("monotonicity of f on [2, inf): -(pi/2) tanh(2 pi) + 1 <=", up(-(PI / 2) * tanh2pi + 1), "< 0")
# Re psi(s + i g) > 0 for s in [-1/2, 1/2], |g| >= gmin (so |Gamma(s+ig)| increases with s):
# Re psi(w) >= log|w| - 1/(2|w|) - 1/(12 (Re w)^2) for Re w > 0 (Binet), with w = s+1+ig, Re w in [1/2, 3/2];
# then Re psi(s+ig) = Re psi(w) - Re(1/(s+ig)) >= ... - (1/2)/g^2.
gm = iv.mpf(gmin_lo)
psi_lb = LOG(gm) - 1 / (2 * gm) - iv.mpf(1) / 3 - (iv.mpf(1) / 2) / (gm * gm)
say("Re psi(s+i g) >=", lo(psi_lb), "> 0 for s in [-1/2,1/2], |g| >= gmin")
if not (lo(psi_lb) > 0):
    raise SystemExit("check failed: Re psi > 0")

# ---------------------------------------------------------------- Lemma 7: C_I
# zeta(3/2) and zeta(3) by the integral test: sum_{n<=M} n^-s + (M+1)^(1-s)/(s-1) <= zeta(s) <= sum_{n<=M} n^-s + M^(1-s)/(s-1)
M = 100000
z32 = iv.mpf(0)
z3 = iv.mpf(0)
for k in range(1, M + 1):
    kk = iv.mpf(k)
    z32 = z32 + 1 / (kk * SQRT(kk))
    z3 = z3 + 1 / (kk * kk * kk)
z32_hi = up(z32 + 2 / SQRT(iv.mpf(M)))
z3_lo = lo(z3 + 1 / (2 * iv.mpf(M + 1) ** 2))
lam2 = up(LOG(iv.mpf(z32_hi)))                       # |log L(3/2+it)| <= log zeta(3/2)
lam1 = up(LOG(iv.mpf(z32_hi) / iv.mpf(z3_lo)))       # log|L(3/2+it)| >= -log(zeta(3/2)/zeta(3))
say("zeta(3/2) <=", z32_hi, " zeta(3) >=", z3_lo, " lambda2 =", lam2, " lambda1 =", lam1)
LAM1, LAM2 = iv.mpf(lam1), iv.mpf(lam2)
NPLUS = iv.mpf(K_hi) / 2                                 # N+(t) <= (K0/2)(1/4 + t^2) for t > gmin; 0 below
KSH = 8


def im_loggamma_quarter(y):
    """Enclosure of Im loggamma(1/4 + i y) for an interval y >= 0, via the shift
    loggamma(z) = loggamma(z+8) - sum_{k<8} log(z+k) and Stirling at w = z+8 with N = 3 terms:
    loggamma(w) = (w-1/2) log w - w + log(2 pi)/2 + 1/(12 w) - 1/(360 w^3) + R, |R| <= (8/1260) |w|^-5
    (the remainder bound |B_6|/(6*5) |w|^-5 sec^6(arg w / 2), with |arg w| < pi/2 so sec^6 <= 8)."""
    w = iv.mpc(iv.mpf(0.25 + KSH), y)
    main = (w - 0.5) * LOG(w) - w + 1 / (12 * w) - 1 / (360 * w * w * w)
    absw = SQRT(iv.mpf(0.25 + KSH) ** 2 + y * y)
    rem = iv.mpf(8) / 1260 / absw ** 5
    shift = iv.mpf(0)
    for k in range(KSH):
        shift = shift + ATAN2(y, iv.mpf(0.25 + k))
    val = main.imag - shift
    return iv.mpf([lo(val) - up(rem), up(val) + up(rem)])


def g_up(t0):  # |Gamma(-1/2+it)| = sqrt(pi / ((1/4+t^2) cosh(pi t))), decreasing in t >= 0
    t = iv.mpf(t0)
    return up(SQRT(PI / ((iv.mpf(1) / 4 + t * t) * cosh(PI * t))))


def H_major_up(t0, t1):
    """Upper bound for |H(t)| on [t0, t1], from Lemma 4: H = F + 2 pi i N+."""
    tt = iv.mpf([t0, t1])
    c = LOG4PI + LOG(iv.mpf(1) / 16 + tt * tt / 4) / 2
    R = max(abs(lo(c - LAM1)), abs(up(c - LAM1)), abs(lo(c + LAM2)), abs(up(c + LAM2)))
    imF = -tt * LOG4PI - ATAN2(2 * tt, iv.mpf(1)) - 2 * im_loggamma_quarter(tt / 2)
    Q = max(abs(lo(imF)), abs(up(imF))) + lam2
    if t1 > gmin_lo:
        Q += up(2 * PI * NPLUS * (iv.mpf(1) / 4 + iv.mpf(t1) ** 2))
    return up(SQRT(iv.mpf(R) ** 2 + iv.mpf(Q) ** 2))


total = iv.mpf(0)
T = 40.0
t = 0.0
steps = 0
while t < T:
    h = 0.005 if t < 10 else 0.02
    t1 = min(T, t + h)
    total = total + iv.mpf(g_up(t)) * iv.mpf(H_major_up(t, t1)) * (iv.mpf(t1) - iv.mpf(t))
    t = t1
    steps += 1
TT = iv.mpf(T)
tail = 2 * SQRT(2 * PI) * EXP(-PI * TT / 2) * (2 * TT / PI + 4 / PI ** 2)
Cbar = up((total + tail) / PI)
say("C_I <= C_bar =", Cbar, "(upper Riemann sum on", steps, "pieces of [0, 40], tail beyond 40 <=", up(tail), ")")

# ---------------------------------------------------------------- closing inequalities of Section 7 (x >= 100)
LN2 = LOG(iv.mpf(2))
Zfac = (iv.mpf(17) - 1 / iv.mpf(17)) / LOG(iv.mpf(289))       # h(289); h(x) = (sqrt x - 1/sqrt x)/log x increases
mid = LN2 - iv.mpf(z0_up) * Zfac - iv.mpf(Cbar) / 10
E = EXP(iv.mpf(1))
big_const = LN2 - 1 / (6 * E) - iv.mpf(Cbar) / 17
big_slope = 1 / (3 * E) - iv.mpf(z0_up)
say("x in [100, 289]: log 2 - z0*(17 - 1/17)/log 289 - C_I/10 >=", lo(mid))
say("x >= 289:        log 2 - 1/(6e) - C_I/17 >=", lo(big_const), "  and 1/(3e) - z0 >=", lo(big_slope))
ok = lo(mid) > 0 and lo(big_const) > 0 and lo(big_slope) > 0
say("analytic range x >= 100 closed:", ok)

# ---------------------------------------------------------------- the hand route on [4, 7], and the closing from x = 7
# on [a, b]: S(x) >= e^(-3/a) + e^(-7/a) + e^(-11/a) - e^(-5/b) - e^(-13/b) - e^(-17/b) - e^(-29/b)/(1 - e^(-4/b))
ok_hand = True
for a9, b9 in ((4, 5), (5, 7)):
    A9, B9 = iv.mpf(a9), iv.mpf(b9)
    v9 = (EXP(-3 / A9) + EXP(-7 / A9) + EXP(-11 / A9) - EXP(-5 / B9) - EXP(-13 / B9) - EXP(-17 / B9)
          - EXP(-29 / B9) / (1 - EXP(-4 / B9)))
    say(f"hand route, piece [{a9}, {b9}]: S >=", lo(v9))
    ok_hand = ok_hand and lo(v9) > 0
hand = LN2 - iv.mpf(z0_up) * Zfac - iv.mpf(Cbar) / SQRT(iv.mpf(7))
say("hand route, x in [7, 289]: log 2 - z0*(17 - 1/17)/log 289 - C_I/sqrt 7 >=", lo(hand))
ok_hand = ok_hand and lo(hand) > 0
say("hand route [4, 7] and analytic range x >= 7 closed:", ok_hand)
ok = ok and ok_hand
# diagnostic only (not used by the proof): where the inequality with B >= 0 alone turns positive
for x0 in [4, 5, 6, 8, 10, 20, 50]:
    X = iv.mpf(x0)
    v = LN2 - iv.mpf(z0_up) * (SQRT(X) - 1 / SQRT(X)) / LOG(X) - iv.mpf(Cbar) / SQRT(X)
    say(f"  at x0 = {x0}: log 2 - z0*(...) - C_bar/sqrt(x0) >= {mp.nstr(lo(v), 6)}")

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, "w") as fh:
    fh.write("\n".join(log_lines) + "\n")
sys.exit(0 if ok else 1)
