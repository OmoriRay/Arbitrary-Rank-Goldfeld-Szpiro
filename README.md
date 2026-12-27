# Arbitrary-Rank Goldfeld-Szpiro Bounds, Real-Period Normalization, and Regulator Cancellation for Elliptic Curves over Q

[Preprint](paper/main.pdf) | [TLMS edition](paper/tlms-submission.pdf) | [Source](paper/main.tex)

Version 2.0.0, December 28, 2026.

**Sole responsible author** omoriray

Assuming strong BSD and elliptic-curve RH, we bound the order of the Tate-Shafarevich group times the finite Tamagawa product by H^(1/12) exp(O(log H / log log H)) uniformly in rank, with no Szpiro restriction. We give explicit rank-dependent estimates, a sharp real-period bound and an unconditional count of small points in translated balls. A bounded Szpiro ratio gives a loss of exp(O(log N / log log N)). Adding modified Szpiro gives the conductor exponent 1/2 + epsilon with max(1, Reg) retained.

Here H = max(|c4|^3, c6^2) on a global minimal equation, N is the
conductor, and sigma = log|Delta| / log N. All logarithms are natural.

## Results and assumptions

- **Tier 0** covers the period, the lattice determinant and the translated
  ball count. The period includes every real component. The regulator
  uses the canonical height for 2[0]. For r >= 1 the lower bound is
  `Reg >= (log N / (864 sigma r))^r / (800 sigma^2)^2`.
- **Analytic estimates** assume elliptic-curve RH alone. Write h = log N.
  For T >= 2 put `B = h log(2)/T + 4(exp(T/2) - 1)`.
  The analytic order is at most `h/T + 2(exp(T/2) - 1)`.
- **Tier 1** additionally assumes the strong BSD formula, finiteness
  and rank equality. In Theorem A the product including Reg is bounded
  by `p H^(1/12) exp(B) (2T/3)^r`, where `p = b^2 / (2 pi c_infty)`,
  b is the rational torsion order and c_infty counts real components.
  Theorem B removes Reg. Theorem C alone adds modified Szpiro.
- **Section 7** states a conditional transfer over number fields with
  all period, torsion and dual regulator factors visible. It assumes
  additional analytic inputs. The December 2026 source statements
  are hypotheses here.

## Referee audit and changes since v1.0.0

The former real-shift comparison was valid with the full factor
`a^(-rho)`. The new proof retains the exact contribution of all central
zeros before passing to the limit. The choice
`U = log(exp(4) + h), T = 2U - 4 log U` makes every rank loss explicit.
Curve-dependent zero counts justify identities only.

The factorial component multiplier has been replaced by a count using
the fixed multiplier 12 and off-diagonal local energies. Bounding every
translate avoids raising the counting loss to the rank. The inverse
regulator alone saves more than any fixed exponential as rank tends
to infinity at bounded sigma. After paying for the Taylor coefficient
this conclusion requires r = o(h/T) in our bound. At the full rank
scale the remaining factor can grow exponentially.

The proofs distinguish the discriminant from H and the Gram determinant
from the covolume. The numerical appendix now gives rational enclosures
for both real topologies. Section 1.1 describes OpenAI Codex assistance
with mathematical development, drafting, review and computational checks.

## Reproduce from the repository root

Use Python 3.10+ with the standard library, Node.js 22+ and Tectonic
0.17.0 with its TeX bundle.

~~~powershell
python -E -B scripts/verify_certificates.py
node .github/check.mjs
~~~

The old command `python scripts/verify_bounds.py` remains available.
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
