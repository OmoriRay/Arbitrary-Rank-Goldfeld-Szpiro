# Arbitrary-Rank Goldfeld-Szpiro Bounds, Real-Period Normalization, and Regulator Cancellation for Elliptic Curves over Q

[Preprint](paper/main.pdf) | [TLMS edition](paper/tlms-submission.pdf) | [Source](paper/main.tex)

Version 1.0.0, December 27, 2026.

**Sole responsible author** omoriray

Assuming strong BSD and elliptic-curve RH, we bound the product of the order of the Tate-Shafarevich group, the regulator and the finite Tamagawa numbers by H^(1/12) N^epsilon, uniformly in rank. A bounded discriminant-conductor ratio allows quantitative cancellation of the rank factor against the regulator. Modified Szpiro gives the Goldfeld-Szpiro exponent 1/2 with an arbitrarily small loss.

Here H = max(|c4|^3, |c6|^2) for a global minimal equation and N is the
conductor. The period, lattice and parameterized height estimates are
unconditional. Only the final conductor estimate uses modified Szpiro.
The appendix identifies the precise inputs from the December 2026 OpenAI
manuscripts. Their claims are hypotheses here.

omoriray is the sole responsible human author. OpenAI Codex assisted with mathematical development, drafting, review and computational checks. Section 1.1 explains the scope and limitations of this assistance.

## Reproduce from the repository root

Use Tectonic 0.17.0 with its TeX bundle, Node.js 22+ and Python 3.10+
with the standard library. The checker sets FONTCONFIG_FILE, builds both
editions, checks both logs, encodes the PDFs as ASCII, compares decoded
page commands and runs the supplementary script.

~~~powershell
python scripts/verify_bounds.py
node .github/check.mjs
~~~

Use `node .github/check.mjs --compare-head` after committing to check
both rebuilt PDFs against the committed pages. The checker fixes the
build timestamp at midnight UTC on the preprint date.
The only source difference is the pair of commented TLMS contact fields.
The script uses exact arithmetic for the Bernoulli grid and numerical
checks for the periods, local products and analytic inequalities. These
finite tests cannot verify the general theorems or the hypotheses.

Licensed under [CC BY 4.0](LICENSE).
