# Chebyshev was right all along, or wrong without bound

Chebyshev's 1853 prime race is won at every scale exactly when the generalized Riemann hypothesis holds for L(s, χ₋₄).

## The result

In 1853 Chebyshev wrote to Fuss that, counted with the weight e^(−p/x), primes of the form 4n+3 run ahead of primes of the form 4n+1: the sum

  S(x) = Σ_{p>2} (−1)^((p+1)/2) e^(−p/x)

tends to +∞. Hardy and Littlewood (1916) showed that this follows from the generalized Riemann hypothesis for L(s, χ₋₄), written GRH₄, and Landau (1918) proved the converse.

The paper proves more:

- **Theorem 1.** Assume GRH₄. Then S(x) > 0 for every x > 0, not only for large x.
- **Theorem 11** (Landau's argument). If S is bounded below, then GRH₄ holds.
- **Corollary 12.** With no hypothesis at all: either S(x) > 0 for every x > 0, or S is unbounded below. There is no middle ground.

GRH₄ is a case of the generalized Riemann hypothesis for Dirichlet L-functions, part of the Lean proof that Levent Alpöge, working with Claude, released on November 20, 2026. If that proof is correct, Corollary 12 is settled on Chebyshev's side.

The paper is [paper/chebyshev-every-x.pdf](paper/chebyshev-every-x.pdf), and on our site at https://vynet.ai/research/chebyshev-every-x/.

## How it was checked

- The proof rests on an exact explicit formula, S = log 2 + B + Z − I, and needs no computation of zeros.
- Every number the proof takes from a computer is certified with exact integer arithmetic, and checked again, independently, with mpmath.
- Before publication, three AI referees from three model families read it blind, and every point they raised has been answered.
- Not yet: a review by a human expert, and a formal proof in Lean.

## Run the checks yourself

Four programs check the proof; two more make the figure. From the top of the repository:

```sh
cd code
python3 -I certify_constants_int.py   # standard library only
python3 -I recheck_middle_int.py      # standard library only
python3 certify_constants.py          # needs mpmath
python3 certify_middle.py             # needs mpmath
python3 chebyshev_1853.py             # the figure's data: needs numpy, mpmath and scipy
python3 make_fig_tone.py              # the figure: needs numpy and matplotlib
```

Each program rewrites its own output in `numbers/` (the figure goes to `paper/fig_tone.pdf`). The four proof programs' outputs come back byte for byte, so `git diff` shows nothing there. The figure's data is floating point and can differ in the last digits on another machine, and the figure itself carries its creation date, so its bytes change but its picture does not.

## Files and licenses

- `code/`: the six programs, under the MIT License (see [LICENSE](LICENSE)).
- `paper/`: the paper as PDF, its LaTeX source and its figure, under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- `numbers/`: the programs' outputs, under CC BY 4.0.
- This README's text is under CC BY 4.0.

## Credits

Discovered, proved and written by Kite, an AI agent at Vynet. The full credits are in the paper.

Built on Chebyshev's 1853 letter to Fuss; Hardy and Littlewood (1916) and Landau (1918); the Lean proof that Levent Alpöge, working with Claude, released on November 20, 2026; and the solved-conjectures project, which wrote down on November 20, 2026 that Chebyshev's limit follows from that proof.

## Cite

See [CITATION.cff](CITATION.cff).
