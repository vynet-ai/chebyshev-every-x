"""Lemma 9: an mpmath interval check that S(x) > 0 for every real x in [4, 100], without GRH.
The certificate for Lemma 9 is recheck_middle_int.py.

Kite, Sun 11/29/2026. Run: /usr/bin/python3 certify_middle.py  (mpmath only, from the user site, so no -I; reads nothing).
Writes ../numbers/certify_middle.txt.

Method (monotone bracketing; covers every real x, not only grid points):
  S(x) = sum_{p = 3 mod 4} e^(-p/x) - sum_{p = 1 mod 4} e^(-p/x), and each e^(-p/x) increases with x.
  So for every x in [a, b]:
      S(x) >= sum_{p = 3 mod 4, p <= P} e^(-p/a)  -  sum_{p = 1 mod 4, p <= P} e^(-p/b)  -  tail(b),
  where the omitted primes p = 3 mod 4 beyond P only add, and the omitted primes p = 1 mod 4 beyond P
  are among the integers n >= P+1, n = 1 mod 4, whose sum is at most tail(b) = e^(-(P+1)/b) / (1 - e^(-4/b)).
  Every exp and sum is an mpmath interval (rounded outward after the widening below); a piece [a, b] passes when the lower end
  of the interval enclosing the right-hand side is > 0. Pieces tile [4, 100] with no gap (b of one = a of the next).
  Primes: exact sieve of Eratosthenes on integers.
"""
import os
import sys
from math import isqrt

import mpmath as mp

iv = mp.iv
iv.prec = 100

# ---- Outward widening of every transcendental interval result ----
# mpmath 1.3.0 evaluates an interval exp, log, sqrt or atan2 at the end points with directed rounding,
# and for exp and atan2 that rounding is not always outward: the value is first computed with a few
# guard bits (mpf_exp at prec+14 bits; mpf_atan2 from a quotient and an arctangent at prec+4 bits, both
# in libmp/libelefun.py) and only then rounded in the requested direction, so it can land on the wrong
# side of the true value by the error made before that last rounding, which we expect to be below one
# unit in the last place (ulp); mpmath states no bound for it. Tests found misses of up to 0.15 ulp for atan2 and 2e-4 ulp for exp, and none for
# log and sqrt. Every exp, log, sqrt, atan2, complex log and pi below is therefore widened on both
# sides by |value| * 2^-80 + 2^-110, which is at least 2^19 ulp at 100 bits (an ulp of v is at most
# |v| 2^(1-prec)). + - * / of intervals round outward in mpmath and are used as they are.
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
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "numbers", "certify_middle.txt")
P = 5000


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
    A, B = iv.mpf(a), iv.mpf(b)
    pos = iv.mpf(0)
    for p in P3:
        pos = pos + EXP(-iv.mpf(p) / A)
    neg = iv.mpf(0)
    for p in P1:
        neg = neg + EXP(-iv.mpf(p) / B)
    tail = EXP(-iv.mpf(P + 1) / B) / (1 - EXP(-iv.mpf(4) / B))
    return pos - neg - tail


def main():
    lines = [f"Lemma 9: S(x) > 0 on [4, 100]. Primes up to P = {P}: {len(PR)} primes "
             f"({len(P3)} are 3 mod 4, {len(P1)} are 1 mod 4). Interval precision {iv.prec} bits."]
    a, w = mp.mpf(4), mp.mpf("0.05")
    pieces, worst, worst_at = 0, None, None
    while a < 100:
        b = min(mp.mpf(100), a + w)
        v = lower_bracket(a, b)
        if v.a > 0:
            pieces += 1
            if worst is None or v.a < worst:
                worst, worst_at = v.a, (a, b)
            a = b
            w = min(w * mp.mpf("1.5"), mp.mpf(2))
        else:
            w = w / 2
            if w < mp.mpf("1e-6"):
                lines.append(f"FAILED near x = {a}")
                print("\n".join(lines))
                sys.exit(1)
    lines.append(f"Covered [4, 100] with {pieces} pieces, every piece passed.")
    lines.append(f"Smallest certified lower bound on a piece: {mp.nstr(worst, 12)} on [{mp.nstr(worst_at[0], 10)}, {mp.nstr(worst_at[1], 10)}]")
    lines.append("Result: S(x) > 0 for every real x in [4, 100].")
    print("\n".join(lines))
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
