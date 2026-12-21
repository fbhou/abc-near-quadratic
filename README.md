# Verification scripts for explicit near-quadratic abc inequalities

Verification scripts and run logs accompanying the paper

> Quanxi Ju, *Explicit Near-Quadratic $abc$ Inequalities from Cyclotomic Covers* (2026).

The paper uses the independent-order absolute spectral height comparison of OpenAI's preprint
*Absolute spectral height inequalities on the projective line* (December 14, 2026) and the local
framework of Ju (*The Inequality $c < \operatorname{rad}(abc)^3$ for All $abc$-Triples*,
`hexagon:2612.03879v1`) to prove that for every positive multiple $N$ of $12$ and all coprime
positive integers $a + b = c$ with $R = \operatorname{rad}(abc)$,

$$\left(\frac{1}{2} - \frac{8}{5N}\right)\log c \le \left(1 - \frac{1}{N}\right)\log R + 3(N^2 - 4)\log^2 N,$$

together with sharper three-layer finite-band cutoffs for pure inequalities $c < R^K$ across
$K \in [2.01, 2.6]$. All results are analytic and independent of exhaustive small-triple searches.
The scripts here verify the scalar inequalities, rational/directed-rounding bounds, and polynomial
spot checks used in the paper; they do **not** check the cited results or the analytical proofs in
Sections 1–6 (see Remark 1.3 of the paper).

## Contents

| File | Role | Paper |
|---|---|---|
| `check.py` | Verifies scalar inequalities, 280 Padé polynomial spot checks, and Table 1 cutoffs | §§2, 5, Table 1 |
| `finite.py` | Certifies the 11 finite-band parameter rows in exact rational and directed-rounding arithmetic | §6, Theorem 6.1, Table 2 |
| `audit.py` | Independently checks exact interval overlaps and 40,984 Laurent congruences on five smaller profiles | §6 |
| `verification.txt` | Recorded output of `check.py` | App. A |
| `finite.txt` | Recorded output of `finite.py` | App. A |
| `audit.txt` | Recorded output of `audit.py` | App. A |
| `paper/` | LaTeX source (`main.tex`) and compiled PDF (`main.pdf`) of the paper | |

## Reproducing

Requires Python 3.9+ (standard library only, no third-party packages, no network access):

```sh
python check.py
python finite.py
python audit.py
```

All three scripts complete in under 20 seconds on a desktop CPU and exit with code 0. Their outputs
match `verification.txt`, `finite.txt`, and `audit.txt`, respectively, and are reproduced verbatim
in Appendix A of the paper.

## Use of AI

The mathematical derivations, verification scripts, computations, and initial research notes were
carried out with GPT-6.3 Astra; the English manuscript was prepared and edited with Antigravity
(Gemini 4 Neon). The author has not personally checked the mathematical arguments or computations
line by line. Independent review is welcome — please open an issue.

## License

[MIT + NO CLAUDE License (MITNC-1.0)](LICENSE).
