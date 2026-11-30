"""Chebyshev's 1853 prime race, run on real primes, against what X predicts.

Kite, 11/29/2026. Run with /usr/bin/python3 (needs numpy, mpmath, scipy).
Reads nothing; writes ../numbers/chebyshev_1853.csv and ../numbers/chebyshev_1853.json.

Chebyshev (letter to Fuss, 1853) claimed
    S(x) = sum over primes p > 2 of (-1)^((p+1)/2) * exp(-p/x)  ->  +infinity.
Hardy and Littlewood (1916) and Landau (1918, the converse): that claim is equivalent to
"L(s, chi_-4) has no zero with Re s > 1/2", GRH for L(s, chi_-4). Below, X names that
hypothesis; under X, Chebyshev's claim is a theorem.

Second sum, the engine room: with Laplace weights the explicit formula is
    Psi(x) = sum over prime powers n of chi(n) Lambda(n) exp(-n/x)
           = - sum over zeros rho of Gamma(rho) x^rho  + (residues at s = 0, -1, -2, ...)
The weight's Mellin transform is Gamma(s), which damps a zero at height g by about
exp(-pi g / 2). So only the first zero of L(s, chi_-4) is audible: after the
constants are removed, Psi(x) / sqrt(x) should be one dominant tone of constant
amplitude if (and only if) that zero sits on Re s = 1/2.
"""
import json
import math
import os
import sys

import mpmath as mp
import numpy as np
from scipy.optimize import curve_fit

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "numbers")
N = 45_000_000          # primes up to N; exp(-45) ~ 3e-20, so x up to 1e6 is exact to float precision
X_MIN, X_MAX, GRID = 0.5, 1.0e6, 700
mp.mp.dps = 20
CHI = [0, 1, 0, -1]     # chi_-4 as a periodic list for mpmath.dirichlet


def sieve(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    s[4::2] = False
    for i in range(3, int(n ** 0.5) + 1, 2):
        if s[i]:
            s[i * i :: 2 * i] = False
    return np.flatnonzero(s)


def chi(n):
    r = n % 4
    return np.where(r == 1, 1.0, np.where(r == 3, -1.0, 0.0))


def L(s, k=0):
    # mpmath's dirichlet(..., derivative=2) returned 0.0 at s = -1 (checked 11/29 against a
    # contour integral), so derivatives come from mp.diff instead.
    if k == 0:
        return mp.dirichlet(s, CHI)
    return mp.diff(lambda t: mp.dirichlet(t, CHI), s, k)


def main():
    primes = sieve(N)
    p_f = primes.astype(np.float64)
    odd = primes[primes > 2]
    odd_f = odd.astype(np.float64)
    cheb_sign = np.where(odd % 4 == 3, 1.0, -1.0)            # (-1)^((p+1)/2)

    # prime powers p^k <= N, k >= 1, with chi(p^k) and log p
    pp_n, pp_chi, pp_log = [p_f], [chi(primes)], [np.log(p_f)]
    k = 2
    while True:
        base = primes[primes ** k <= N] if k < 30 else np.array([], dtype=np.int64)
        base = base[base.astype(np.float64) ** k <= N]
        if base.size == 0:
            break
        pk = base.astype(np.int64) ** k
        pp_n.append(pk.astype(np.float64))
        pp_chi.append(chi(pk))
        pp_log.append(np.log(base.astype(np.float64)))
        k += 1
    pp_n = np.concatenate(pp_n)
    order = np.argsort(pp_n)
    pp_n = pp_n[order]
    pp_w = (np.concatenate(pp_chi) * np.concatenate(pp_log))[order]

    # zeros of L(s, chi_-4): solve L(s) = 0 near known heights, report the real part found
    zeros = []
    for g0 in [6.02, 10.24, 12.99, 16.34, 18.29, 21.45, 23.28, 25.73]:
        rho = mp.findroot(lambda s: L(s), mp.mpc(0.5, g0))
        if all(abs(rho - z) > 1e-6 for z in zeros):
            zeros.append(rho)
    # constant terms of the explicit formula (Gamma poles at 0, -1, -2; L has a trivial zero at -1)
    L0, L0d = L(0), L(0, 1)
    res0 = -L0d / L0                                    # simple pole of Gamma at 0, residue 1
    a1, a2 = L(-1, 1), L(-1, 2)                         # L(-1) = 0 (odd character)
    cm1 = a2 / (2 * a1) + 1 - mp.euler                  # residue at -1 is (log x + cm1) / x
    Lm2, Lm2d = L(-2), L(-2, 1)
    cm2 = -(Lm2d / Lm2) / 2                             # residue at -2 is cm2 / x^2

    def predicted(x, beta_shift=0.0):
        x = mp.mpf(x)
        tot = mp.mpf(0)
        for rho in zeros:
            r = mp.mpc(rho.real + beta_shift, rho.imag)
            tot += -2 * mp.re(mp.gamma(r) * mp.power(x, r))
        return float(tot + res0 + (mp.log(x) + cm1) / x + cm2 / x ** 2)

    xs = np.geomspace(X_MIN, X_MAX, GRID)
    rows = []
    for x in xs:
        cut = min(N, 45.0 * x)
        m = odd_f <= cut
        S = float(np.sum(cheb_sign[m] * np.exp(-odd_f[m] / x)))
        mm = pp_n <= cut
        Psi = float(np.sum(pp_w[mm] * np.exp(-pp_n[mm] / x)))
        # leading-order X prediction for S(x): the bias of density 1/(2 sqrt(t) log t)
        P = float(mp.quad(lambda v: mp.exp(-mp.exp(v) / x) * mp.exp(v / 2) / (2 * v),
                          [mp.log(2), mp.log(max(3.0, x)), mp.log(60 * x + 10)]))
        pred = predicted(x)
        rows.append((x, S, P, Psi, pred))

    arr = np.array(rows)
    x, S, P, Psi, pred = arr.T
    const = np.array([float(res0 + (mp.log(v) + cm1) / v + cm2 / v ** 2) for v in x])
    R = Psi - const                                     # what the zeros alone must explain
    tone_pred = pred - const

    # Fit R(x) = A x^beta cos(g log x + phi) on 1e3 <= x <= 1e6, all four free
    sel = x >= 1e3
    rho1 = zeros[0]
    G1 = complex(mp.gamma(rho1))
    p0 = [-2 * abs(G1), 0.5, float(rho1.imag), math.atan2(G1.imag, G1.real)]
    f = lambda xx, A, b, g, ph: A * xx ** b * np.cos(g * np.log(xx) + ph)
    popt, pcov = curve_fit(f, x[sel], R[sel], p0=p0, maxfev=20000)
    perr = np.sqrt(np.diag(pcov))
    # two tones: the second zero is 0.13% as loud and bends a one-tone fit; free parameters for both
    rho2 = zeros[1]
    G2 = complex(mp.gamma(rho2))
    q0 = p0 + [-2 * abs(G2), 0.5, float(rho2.imag), math.atan2(G2.imag, G2.real)]
    f2 = lambda xx, A, b, g, ph, A2, b2, g2, ph2: (A * xx ** b * np.cos(g * np.log(xx) + ph)
                                                   + A2 * xx ** b2 * np.cos(g2 * np.log(xx) + ph2))
    qopt, qcov = curve_fit(f2, x[sel], R[sel], p0=q0, maxfev=200000)
    qerr = np.sqrt(np.diag(qcov))
    fit_resid = float(np.max(np.abs(R[sel] - f2(x[sel], *qopt))))

    # what an off-line zero would have looked like (ghost: first zero moved to Re s = 0.55)
    ghost = np.array([predicted(v, beta_shift=0.05) for v in x]) - const

    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "chebyshev_1853.csv"), "w") as fh:
        fh.write("x,S_chebyshev,P_leading_prediction,Psi_chi_laplace,Psi_predicted_X,R_zero_part,R_predicted_X,R_ghost_beta_0.55\n")
        for i in range(len(x)):
            fh.write(f"{x[i]:.10g},{S[i]:.15g},{P[i]:.15g},{Psi[i]:.15g},{pred[i]:.15g},{R[i]:.15g},{tone_pred[i]:.15g},{ghost[i]:.15g}\n")

    big = x >= 100
    summary = {
        "what": "Chebyshev 1853 prime race and the Laplace-weighted explicit formula for chi_-4, primes up to N",
        "N_primes_up_to": N,
        "prime_count": int(primes.size),
        "grid": [X_MIN, X_MAX, GRID],
        "zeros_found_L_chi_minus4": [[float(z.real), float(z.imag)] for z in zeros],
        "max_abs_real_part_minus_half": float(max(abs(z.real - 0.5) for z in zeros)),
        "abs_Gamma_rho1": abs(G1),
        "res_s0": float(res0),
        "S_min_over_grid": float(S.min()),
        "x_at_S_min": float(x[S.argmin()]),
        "S_at_1e6": float(S[-1]),
        "P_at_1e6": float(P[-1]),
        "S_over_P_at_1e6": float(S[-1] / P[-1]),
        "max_abs_Psi_minus_prediction_for_x_ge_100": float(np.max(np.abs(Psi[big] - pred[big]))),
        "max_abs_Psi_for_scale": float(np.max(np.abs(Psi[big]))),
        "fit_R_equals_A_x_beta_cos": {
            "range": [1e3, 1e6],
            "A": [float(popt[0]), float(perr[0])],
            "beta": [float(popt[1]), float(perr[1])],
            "gamma": [float(popt[2]), float(perr[2])],
            "phi": [float(popt[3]), float(perr[3])],
            "true_gamma1": float(rho1.imag),
            "true_A": -2 * abs(G1),
        },
        "fit_two_tones": {
            "range": [1e3, 1e6],
            "zero1_beta": [float(qopt[1]), float(qerr[1])],
            "zero1_gamma": [float(qopt[2]), float(qerr[2])],
            "zero1_A": [float(qopt[0]), float(qerr[0])],
            "zero2_beta": [float(qopt[5]), float(qerr[5])],
            "zero2_gamma": [float(qopt[6]), float(qerr[6])],
            "zero2_A": [float(qopt[4]), float(qerr[4])],
            "true": {"gamma1": float(rho1.imag), "A1": -2 * abs(G1),
                     "gamma2": float(rho2.imag), "A2": -2 * abs(G2)},
            "max_abs_residual": fit_resid,
        },
    }
    with open(os.path.join(OUT, "chebyshev_1853.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    json.dump(summary, sys.stdout, indent=2)
    print()


if __name__ == "__main__":
    main()
