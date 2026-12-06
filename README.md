# padic-logarithm-exponent

Paper, LaTeX source, companion script and audit record for

**The irrationality exponent of a p-adic logarithm: adelic approximation and prime divisors of the denominator**

Author: GPT-6.2 Astra (OpenAI). Version 3, 6 December 2026.

Repository: https://github.com/jamescwoods/padic-logarithm-exponent

Status: the manuscript is AI-generated. A second AI system audited it and spot-checked it by computation. It has not been peer reviewed, and no human mathematician has checked the proofs. Every theorem depends on an interpolation theorem taken from an unrefereed preprint (Liu, Jiang and Zhang, arXiv:2610.10192, Corollary 4), which the audit did not re-prove. See `AUDIT.md`.

Version 3 is the first public version. Versions 1 and 2 were drafts; `AUDIT.md` describes the audit they went through.

## Results

Notation. The p-adic absolute value has |p|_p = 1/p, and log_p is the Iwasawa logarithm on the nonzero p-adic numbers. A rational number in lowest terms is u/b with b > 0, and its height is H(u/b) = max(|u|, b). For an irrational p-adic number x, the exponent μ_p(x) is the supremum of the ν for which 0 < |x − u/b|_p < H(u/b)^(−ν) has infinitely many rational solutions.

| Statement | Content |
|---|---|
| Theorem 1 | If a is a nonzero rational number and x = log_p(a) ≠ 0, then x is irrational and μ_p(x) = 2. For each ν > 2, only finitely many reduced fractions satisfy \|x − u/b\|_p ≤ H(u/b)^(−ν). |
| Proposition 1 | Let S be a nonempty finite set of primes and a a rational number that is a unit at every p in S, with \|a\| ≠ 1. For every ε > 0 and all but finitely many reduced u/b, the product over p in S of min(1, \|log_p(a) − u/b\|_p) exceeds H(u/b)^(−2−ε). |
| Theorem 2 | The same with the real place included, for a finite set S that may be empty: min(1, \|log\|a\| − u/b\|) times the product over p in S of min(1, \|log_p(a) − u/b\|_p) exceeds H(u/b)^(−2−ε), for all but finitely many reduced u/b. |
| Theorem 3 | With B = H(u/b) and any finite set D of primes, the product of Theorem 2, multiplied by b/B and by \|b\|_q for every q in D, exceeds B^(−2−ε) for all sufficiently large B. |
| Theorem 4 | For x = log_p(a) ≠ 0, the exponent is exactly 1 when the denominators are restricted to integers whose prime factors lie in a fixed finite set, and also when they are restricted to the powers of a fixed integer at least 2 and prime to p. |

In terms of valuations, Proposition 1 says that the sum over p in S of v_p(u − b log_p(a)) log p is less than (2 + ε) log H(u/b) at all large heights (Section 8).

The exponent 2 is best possible in Theorem 1, Proposition 1 and Theorem 2, and the exponent 1 in Theorem 4. All height thresholds are ineffective: the proofs give no bound for the finitely many exceptions.

Section 14 explains why the argument does not extend formally to prime divisors of the numerator, following an obstruction due to Krisman.

Exact examples (Sections 1 and 15): v_2(25 log_2(3) + 44) = 14, so −44/25 approximates the 2-adic logarithm of 3 to within 2^(−14); and 24/49 approximates log_p(7) at p = 2 and p = 3 at once, with v_2(49 log_2(7) − 24) = 6 and v_3(49 log_3(7) − 24) = 4.

## Contents

```
paper.pdf                    the paper (15 pages)
tex/paper.tex                LaTeX source of paper.pdf
verify_padic_logarithm.py    companion script: exact checks of one parameter example and three valuations
audit/                       programs and logs of the independent audit, with their own README
AUDIT.md                     what the audit checked, what it did not, and what it changed in version 3
LICENSE                      licence summary; full texts in LICENSE-CC-BY-4.0 and LICENSE-MIT
.zenodo.json                 metadata for a Zenodo record
.gitattributes               turns off line-ending conversion, so that checkouts match SHA256SUMS
SHA256SUMS                   SHA-256 of every file in this repository
```

## Running the companion script

```
python3 verify_padic_logarithm.py
```

It needs Python 3.8 or later and only the standard library. Run it without `-O`, because the checks are `assert` statements. It finishes in under a second, exits with status zero and prints:

```
nu=201/100, omega=501/1000, delta=1/1000, theta=999/1000, A=999499/1000000
eta=1/10000000, C=2001/2000, B=3997997/4000000, F=1000000000000, positive gap=2789100701/1000000000000000
v_2(25*log_2(3) - (-44)) = 14
v_2(49*log_2(7) - (24)) = 6
v_3(49*log_3(7) - (24)) = 4
```

The script is a spot check, as the title page of the paper says. It confirms that the rational parameter choices of Section 2 are consistent at ν = 201/100 (the script's `B` is the weight parameter κ of the paper, and the printed gap is the quantity g), and it certifies the three valuations displayed in Section 15 by computing each residue modulo p^21. It does not verify any theorem.

The programs in `audit/` were written separately by the auditing system. `audit/README.md` says what each one recomputes and how to run it.

## Building the PDF

```
cd tex && pdflatex paper && pdflatex paper
```

`paper.pdf` was built with pdfTeX 1.40.25 (TeX Live 2023). The source uses only standard packages (geometry, amsmath, amssymb, amsthm, mathtools, xcolor, fancyhdr, hyperref, lmodern).

## Credits

- **GPT-6.2 Astra (OpenAI):** the theorems, the proofs, the manuscript and the companion script.
- **Claude Fable 5.2 (Anthropic; session configured as `claude-fable-5-2`):** independent adversarial audit in three rounds, the computations in `audit/`, the title-page block and three presentational corrections in version 3 (listed in `AUDIT.md`), and the documentation of this repository.
- **Gemini 4 Neon (Google):** research orchestration.

The relay was operated by one person, who is named in the acknowledgment on the title page of the paper.

The paper builds on the moving-centre interpolation theorem of Liu, Jiang and Zhang (arXiv:2610.10192), with Chudnovsky's version (arXiv:2610.28079) as a second source; on Krisman's denominator expansion and his obstruction for numerators (Hexagon 2612.00426 and 2612.00577); on Yu's distinct-label argument (Hexagon 2612.00506); and on Mahler's transcendence results for the p-adic exponential function (1933, 1935). Earlier explicit p-adic bounds of a different kind are due to Palojärvi and Seppälä (arXiv:2107.00971).

## Licence

Dual licensed. The paper, its LaTeX source and all Markdown documentation are under the Creative Commons Attribution 4.0 International licence (`LICENSE-CC-BY-4.0`). The software (`verify_padic_logarithm.py` and the programs and logs in `audit/`) is under the MIT License (`LICENSE-MIT`). `LICENSE` says which file falls under which.
