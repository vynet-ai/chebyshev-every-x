"""Independent re-check of Lemma 9 (S(x) > 0 on [4, 100]) with integers only. No mpmath, no floats.
This is the certificate for Lemma 9; certify_middle.py checks it independently with mpmath.

Kite, Sun 11/29/2026. Run: /usr/bin/python3 -I recheck_middle_int.py  (standard library only; reads nothing).
Writes ../numbers/recheck_middle_int.txt.

Arithmetic: every real number is an enclosure [lo, hi] / 2^K with Python integers (K = 300 bits),
rounded outward by hand: lower ends are floored, upper ends are ceiled.
exp(-r) for rational r > 0: e^(-r) = (e^(-y))^(2^j) with y = r / 2^j <= 1/8, where
1 - y + y^2/2! - ... is alternating with decreasing terms for 0 < y < 1, so an even partial sum
is an upper bound and an odd one a lower bound (computed exactly as Fractions, then rounded
outward to the grid); squaring keeps order for non-negative numbers.
Same bracketing as certify_middle.py: on [a, b], S(x) >= sum_{p=3 (4), p<=P} e^(-p/a)
- sum_{p=1 (4), p<=P} e^(-p/b) - e^(-(P+1)/b)/(1 - e^(-4/b)). Piece ends are dyadic rationals.
"""
import os
import sys
from fractions import Fraction
from math import isqrt

K = 300
SCALE = 1 << K
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "numbers", "recheck_middle_int.txt")
P = 5000


def floor_div(n, d):
    return n // d


def ceil_div(n, d):
    return -((-n) // d)


def frac_lo(q):  # floor(q * 2^K)
    return floor_div(q.numerator * SCALE, q.denominator)


def frac_hi(q):
    return ceil_div(q.numerator * SCALE, q.denominator)


def mul(a, b):  # enclosures of non-negative numbers
    return (floor_div(a[0] * b[0], SCALE), ceil_div(a[1] * b[1], SCALE))


def exp_neg(r):
    """Enclosure of e^(-r) for a rational r >= 0, as integers over 2^K."""
    j = 0
    y = Fraction(r)
    while y > Fraction(1, 8):
        y /= 2
        j += 1
    term = Fraction(1)
    s = Fraction(0)
    partial = []
    for n in range(0, 48):
        s += term
        partial.append(s)
        term = -term * y / (n + 1)
        if len(partial) >= 2 and abs(term) < Fraction(1, 1 << (K + 20)):
            break  # stop only once two partial sums exist, so that they bracket e^(-y)
    # alternating, decreasing: e^(-y) lies between any two consecutive partial sums
    a, b = partial[-1], partial[-2]
    lo_q, hi_q = min(a, b), max(a, b)
    e = (max(0, frac_lo(lo_q)), frac_hi(hi_q))
    for _ in range(j):
        e = mul(e, e)
    return e


def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i :: i] = bytearray(len(s[i * i :: i]))
    return [i for i in range(n + 1) if s[i]]


PR = primes_upto(P)
P3 = [p for p in PR if p % 4 == 3]
P1 = [p for p in PR if p % 4 == 1]


def lower_bracket(a, b):
    pos_lo = sum(exp_neg(Fraction(p) / a)[0] for p in P3)
    neg_hi = sum(exp_neg(Fraction(p) / b)[1] for p in P1)
    num_hi = exp_neg(Fraction(P + 1) / b)[1]
    den_lo = SCALE - exp_neg(Fraction(4) / b)[1]          # lower end of 1 - e^(-4/b), > 0
    tail_hi = ceil_div(num_hi * SCALE, den_lo)
    return pos_lo - neg_hi - tail_hi                      # lower end, in units of 2^-K


def dec_down(v, digits=12):  # v / 2^K, rounded down to `digits` decimals, as a string (v > 0)
    n = (v * 10 ** digits) // SCALE
    return f"{n // 10 ** digits}.{n % 10 ** digits:0{digits}d}"


def dyadic_dec(q):  # the exact decimal expansion of a dyadic rational q >= 0
    k = q.denominator.bit_length() - 1
    n = q.numerator * 5 ** k
    s = str(n).rjust(k + 1, "0")
    return (s[:-k] + "." + s[-k:]).rstrip("0").rstrip(".") if k else s


def main():
    a, w = Fraction(4), Fraction(1, 16)
    pieces, worst, worst_at = 0, None, None
    while a < 100:
        b = min(Fraction(100), a + w)
        v = lower_bracket(a, b)
        if v > 0:
            pieces += 1
            if worst is None or v < worst:
                worst, worst_at = v, (a, b)
            a = b
            w = min(w * 3 / 2, Fraction(2))
            w = Fraction(int(w * 1024), 1024) or Fraction(1, 1024)   # keep ends dyadic
        else:
            w = w / 2
            if w < Fraction(1, 1 << 20):
                print("FAILED near", a)
                sys.exit(1)
    lines = [
        f"Independent integer re-check of Lemma 9 (S > 0 on [4, 100]). K = {K} bits, primes up to {P} ({len(PR)} primes).",
        f"Covered [4, 100] with {pieces} pieces with dyadic ends; every piece's certified lower bound is > 0.",
        f"Smallest certified lower bound: {dec_down(worst)} (rounded down from an exact fraction over 2^{K}) on [{worst_at[0]}, {worst_at[1]}] = [{dyadic_dec(worst_at[0])}, {dyadic_dec(worst_at[1])}].",
        "Result: S(x) > 0 for every real x in [4, 100], confirmed without mpmath.",
    ]
    print("\n".join(lines))
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
