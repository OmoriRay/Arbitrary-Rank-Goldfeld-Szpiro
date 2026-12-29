# Arbitrary-Rank Goldfeld-Szpiro Bounds, Real-Period Normalization, and Regulator Cancellation for Elliptic Curves over Q

[Preprint](paper/main.pdf) | [TLMS edition](paper/tlms-submission.pdf) | [Source](paper/main.tex)

Version 3.1.0, December 29, 2026.

**Sole responsible author** omoriray

Theorem D gives an unconditional weighted count in translated height balls and a regulator lower bound free of logarithmic losses in the Szpiro ratio. Assuming strong BSD and elliptic-curve RH, Theorem B gives a rank-uniform bound for the order of the Tate-Shafarevich group times the finite Tamagawa product. After division by the regulator the bound is H^(1/12) exp(((log 2)/2 + o(1)) log H / log log H) with no Szpiro restriction. Adding modified Szpiro gives the conductor exponent 1/2 + epsilon with max(1, Reg) retained. Independent concurrent work of Minh Khoa Pham obtains the same all-rank conductor exponent and analytic constant d0 = exp(C0)/2.

Here H = max(|c4|^3, c6^2) on a global minimal equation, N is the
conductor, and sigma = log|Delta| / log N. All logarithms are natural.

## Results and assumptions

- **Tier 0** covers the period, the lattice determinant and the translated
  ball count. The period includes every real component. The regulator
  uses the canonical height for 2[0]. For r >= 1 the lower bound is
  `Reg >= 4 v_r^2 R0^(2r) / ((r+2)^2 (160 sigma^2)^2)`,
  where `R0^2 = log N / (12 sigma)` and v_r is the unit ball volume.
- **Analytic estimates** assume elliptic-curve RH alone. Write h = log N.
  For T >= 2 put `B = h log(2)/T + 4(exp(T/2) - 1)`.
  The analytic order is at most `h/T + 2(exp(T/2) - 1)`.
- **Tier 1** additionally assumes the strong BSD formula, finiteness
  and rank equality. In Theorem A the product including Reg is bounded
  by `p H^(1/12) exp(B) (2T/3)^r`, where `p = b^2 / (2 pi c_infty)`,
  b is the rational torsion order and c_infty counts real components.
  Theorem B removes Reg. Theorem C alone adds modified Szpiro.
- **Section 5** ends with a conditional number-field transfer. It keeps
  the period, dual regulator and both torsion orders. All cited December
  2026 conjectural inputs are treated as hypotheses here.

## Changes in v3.1.0

Section 1 now compares the all-rank result with
[Minh Khoa Pham, Theorems 1.1-1.2](https://hexagonmath.org/pdf/2612.09529v1)
(December 27, 2026). Pham and Axiom Math use Petsche's regulator bound.
Our principal advances are the unconditional regulator improvement in
Theorem D and the explicit height loss after division in Theorem B.
The proofs are unchanged.

## Quantitative refinements

Theorem D in Section 1 uses ten real arcs for either discriminant sign.
This is the least uniform count for connected arcs with positive local
height on all nonzero differences. The partition covers horizontal,
vertical and oblique real loci. With at most 16 local component choices
at 2 and 3 the weighted count is at most `160 sigma^2` in every translate.
Each point contributes `max(0, 1 - distance^2/R0^2)`.
At squared radius `eta R0^2` the ordinary count is at most
`160 sigma^2/(1-eta)` for `0 < eta < 1`.

Relative to the optimized unweighted estimate in v2.0.1 the regulator
gain is `6.25 (1 + 2/r)^r`, tending to `6.25 exp(2)`. Line integration
gives `mu >= 8 R0^2 / (9 (160 sigma^2)^2)` for the height of [0].

Theorem B estimates the rank at bandwidth `2 log h` and the leading
coefficient at `min(2 log h, h log(2)/r)` for positive rank.
The conductor-scale bracket is
`log(2) + log^+(M' sigma) + O((1 + log sigma)/log h)`
with multiplier `h/(2 log h)`. Here `d0 = 0.616533993280155...`,
`M = 6 d0/(pi e)` and `M' = 3 d0 log(2)/pi = 0.40808804286563...`.
The threshold rises from `1/M = 2.30853...` to `1/M' = 2.45045...`.
For sigma <= 1.1 and r >= (log 2) h/(2 log h), the normalized product
is at most `exp(-r/10)` for sufficiently large N under (SB) and (RH).
This does not predict the existence of such families.
The unrestricted height estimate retains the absolute error
`O(1/log log H)` in the leading coefficient.

Section 1 compares the independent pointwise estimate in
[Axiom Math, Proposition 13.2](https://hexagonmath.org/pdf/2612.10077v1)
and distinguishes the counting and minimum-height arguments.

## Method and scope

The real-shift comparison includes the full factor
`a^(-rho)`. The proof retains the exact contribution of all central
zeros before passing to the limit. The choice
`U = log(exp(4) + h), T = 2U - 4 log U` makes every rank loss explicit.
Curve-dependent zero counts justify identities only.

The proofs distinguish the discriminant from H and the Gram determinant
from the covolume. The numerical appendix now gives rational enclosures
for both real topologies. Section 1.1 describes OpenAI Codex assistance
with mathematical development, drafting, review and computational checks.

## Upstream source concordance

The files below are in the [OpenAI math preprints](https://github.com/openai/math/tree/main/preprints)
under the linked dated directories. Line ranges are one-based, inclusive
and count blank lines. SHA-256 covers the complete UTF-8 build/main.tex
with LF endings and exactly one terminal LF.

| Source | SHA-256 | Lines | Label and use |
| --- | --- | --- | --- |
| [SB](https://github.com/openai/math/blob/main/preprints/The-strong-Birch-and-Swinnerton-Dyer-conjecture-for-elliptic-curves-over-Q-December-25-2026/build/main.tex) | `aed04b659489a61b29f60468dd783f064006a3be8a8d4d2bfd4723ada09a34dd` | 176-209 | `thm:bsd`, finite Euler factors, all real components, 2[0], rank, finiteness and leading term |
| [RH](https://github.com/openai/math/blob/main/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/build/main.tex) | `54f32184eb39b15c5a567d847c6425fc6e8799ba484889baf247d7a4fd237830` | 191-205 | `st:1.1`, completed zeros for E/Q |
| [AV](https://github.com/openai/math/blob/main/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex) | `a662cbbd56ad64324d16bd596c1aefd145dbedad208b189cec1fde0b36736ee4` | 155-191 | `thm:bsd`, dual pairing, period and leading term for the Section 5 remark |
| [SAC-III](https://github.com/openai/math/blob/main/preprints/Synthetic-arithmetic-cohomology-III-Periods-heights-and-regulators-December-25-2026/build/main.tex) | `5c1d7aac7d2026c667e44378d6e8b88f18873434cc11fef9cf1378b1a1945fc5` | 280-298 | `main:relative`, scope of the relative comparison discussed in v2.0.1 |

In SB, lines 13979-14005 in the proof of `cor:ell-product` use the
squared variable. Lines 14583-14625 in the proof of
`prop:count-certificate` repeat ordinates according to multiplicity.
Section 5 of this manuscript derives the paired product directly under
(RH) before identifying ranks.

## Reproduce from the repository root

Use Python 3.10+ with the standard library, Node.js 22+ and Tectonic
0.17.0 with its TeX bundle.

~~~powershell
python scripts/verify_bounds.py
node .github/check.mjs
~~~

The certificates check finite computations, including all five rounded
periods in the appendix. They cannot establish the general proofs or
the conditional inputs.

The Node checker runs Tectonic on both sources with a fixed timestamp,
checks the logs and metadata, converts the PDFs to ASCII, compares
decoded page commands and runs the certificates. The sole source
difference is the pair of commented TLMS contact fields.
Use `node .github/check.mjs --compare-head` after committing to compare
the rebuilt pages with both committed PDFs.

Licensed under [CC BY 4.0](LICENSE).
