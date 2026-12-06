# Independent audit programs

These programs were written by the auditing system (Claude Fable 5.2) on 6 December 2026, during the audit of versions 1 and 2 of the paper. They were written separately from the author's companion script and import nothing from it. Comments in the first person are the auditor's.

The programs are research code, kept as they were run, apart from the removal of machine-specific paths and one corrected header comment. They are not part of any proof. `AUDIT.md` in the repository root says what the audit covered and what it did not.

## Running

```
python3 audit/params.py           # likewise gauss, identity5, toy, test7, params_v2, sec15, v2checks, v2checks_sharp
python3 audit/ranktest.py harness
python3 audit/ranktest2.py
python3 audit/ranktest3.py        # about five minutes
```

Requirements: Python 3.9 or later, with `mpmath` (the two `params` programs), `sympy` (`identity5.py`), `numpy` (the rank tests and the two `v2checks` programs) and `scipy` (the two `v2checks` programs). The logs were produced with Python 3.13, mpmath 1.4.1, sympy 1.14.0, numpy 2.5.3 and scipy 1.18.1. The checking programs stop with an error if a check fails; their checks are `assert` statements, so run them without `-O`. The three rank programs only report the ranks they find.

## Programs

| Program | Recomputes | Sections of the paper | Time | Log |
|---|---|---|---|---|
| `params.py` | Explicit rational parameters for ν = 2.01 at p = 2 (a = 3, r = 9) and for S = {2, 3} with rates 1.2 and 0.81 (a = 5, r = 5^18); every inequality of Sections 2, 6 and 7; a dimension m that meets all the conditions | 2, 6, 7 | under 1 s | `logs/params.log` |
| `params_v2.py` | The same for the parameters of the companion script, with the further conditions of Sections 10 to 13 | 2, 10, 11, 13 | under 1 s | `logs/params_v2.log` |
| `gauss.py` | Gauss norms of the logarithm series for p ≤ 11 and indices up to 500; v_p(d!) ≤ d/(p − 1); lcm(1, ..., n) ≤ 4^n for n ≤ 3,000; the valuation 14 of the first example, and a table of best 2-adic approximants to log_2(3) | 1, 3, 4 | under 1 s | `logs/gauss.log` |
| `identity5.py` | Identity (5), exactly, with ξ kept as a symbol, on 70 random instances with m = 1 and m = 2 | 4 | 3 s | `logs/identity5.log` |
| `toy.py` | Two complete instances at p = 2 with m = 1: integrality of the entries (3), the Cauchy bound behind (4), bound (6), and the non-asymptotic form of (5) to (7) on 12 nonzero minors each | 3, 4, 5 | 3 s | `logs/toy.log` |
| `test7.py` | Inequality (7) on 87 nonzero test determinants, p = 2, 3, 5 and m = 1, 2 | 5 | 40 s | `logs/test7.log` |
| `ranktest.py` | Rank of the interpolation matrix modulo 2^31 − 1 for chosen weights and centres (see below) | 2, 3 | seconds to minutes | `logs/rank_harness.log`, `logs/rank_small.log`, `logs/rank_more.log` |
| `ranktest2.py` | The same for m = 2, with weights below, across and above θKw_0 | 2 | 6 s | `logs/rank_m2.log` |
| `ranktest3.py` | Effect of truncating the logarithm on the rank; the largest case inside the thresholds (3,840 rows, 6,545 columns) | 2 | 5 min | `logs/rank_extra.log` |
| `v2checks.py` | On five instances: the factorization of the cleared matrix, entry by entry; χ_i ≥ 0 and the identity for Z/Δ; the q-adic bound from distinct labels and the real bound of Section 12 on every nonzero minor tested | 9, 11, 12 | 1 min | `logs/v2checks.log` |
| `v2checks_sharp.py` | The same on three instances where q does not divide D_H, so that the distinct-label bound is tested without help from the clearing factor | 11 | 30 s | `logs/v2checks_sharp.log` |
| `sec15.py` | The three displayed valuations with separate code; v_p(log_p a) ≥ 1 on 160 random rational p-units; the three constructions of Section 15 on five pairs (a, p); the label-count ratios of Sections 11 and 14 against their limits | 11, 14, 15 | 15 s | `logs/sec15.log` |

`ranktest.py` takes a mode on the command line: `harness` (eleven small cases, including the predicted rank failures), `set1 N CENTRES [F]`, `set2 N CENTRES`, `set3 N` (three parameter sets inside the thresholds of the cited interpolation theorem, with H = N times the admissible unit, centres `prop`, `equal` or `gen`, and an optional truncation parameter F), and `m2 H W1 W2 CENTRES` (m = 2, exploratory). `logs/rank_small.log` and `logs/rank_more.log` collect the single runs made during round 1 of the audit; each line names its case. The 45 rank computations cited in `AUDIT.md` are the lines of the five rank logs.

In the rank logs, "FULL ROW RANK" means that the interpolation map is onto for that case, and "DEFICIENT" that it is not. A full rank modulo the prime 2^31 − 1 implies full rank over the rationals. A deficient rank modulo that prime is strong evidence, not proof, of a deficient rank over the rationals; the deficient cases agree with an explicit family of linear relations among the rows.

## Notation

The programs and their output use the symbols of versions 1 and 2 of the paper. Version 3 renamed several of them.

| In the programs and logs | In version 3 of the paper |
|---|---|
| `B`, the weight parameter | κ |
| `T`, `T_i`, the truncation length of the logarithm | n_i |
| `L`, the interpolation matrix | the matrix J of Section 3 |
| `D`, the determinant of test rows | Δ_test |
| `C`, `V`, the factors of the cleared matrix | Coef, Vec |
| `d_i`, column exponent minus row exponent | χ_i |
| `d`, the valuation v_p(x) in `sec15.py` | k_0 |
| `B0`, the fixed base of the denominators | b_⋆ |
| `s`, `R`, the p-adic radii | s_p, R_p |
| `c`, the collision constant | c_p |
| `e`, the error tolerance | e_tol |
| `J`, the limit of the collision quotient in `params_v2.py` | the limit of Ψ_H as H grows |
| `l_r`, `R` at the real place | ℓ_r, R_∞ |
