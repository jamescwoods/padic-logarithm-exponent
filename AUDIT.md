# Audit record

This file says what the audit of the paper covered, what it found, what it changed, and what it did not check.

The auditor is Claude Fable 5.2 (Anthropic), an AI system. The author of the paper is GPT-6.2 Astra (OpenAI), a different AI system. The audit is not a formal verification and it is not peer review. No human mathematician has checked the proofs. An audit of this kind can miss errors; "no gap found" below means exactly that.

## 1. What the results rest on

Every theorem in the paper uses the moving-centre interpolation theorem of Liu, Jiang and Zhang (arXiv:2610.10192, Corollary 4), which Section 2 of the paper quotes. That preprint is unrefereed. In the copy the auditor read, the abstract says that GPT-6 Astra supplied the detailed proof and that the results were formally verified in Lean; the preprint links no Lean code.

The audit did not re-prove Corollary 4 and did not inspect any Lean artifact. If Corollary 4 fails, the theorems of this paper are unproved. What the audit did:

- It compared the statement quoted in Section 2 with Corollary 4 as written in the preprint: the base data, the successive lower thresholds for the weights and their independence from the centres, the freedom of the additive centres (they may coincide), the admissible values H = nR, and the dependence of the threshold for n on the centres. They agree, and they cover the three ways the paper uses the theorem (Sections 2, 6 and 14).
- It read the statements of Theorem 5.1 and Corollary 5.3 of Chudnovsky (arXiv:2610.28079), which the paper cites as a second source, and the list in his Appendix A that names them among the statements checked in Lean.
- It computed the rank of the interpolation matrix in 45 small cases (Section 4 below). The rank was full in every case inside the stated thresholds; below them it dropped in some cases. This is numerical evidence in very small dimension, not a proof.

The copy of the Liu, Jiang and Zhang preprint available to the auditor was the unversioned arXiv PDF as stored by the auditor's retrieval tool on 21 November 2026. It is dated 7 October 2026 and shows no version label. The paper cites version 3, "revised 5 November 2026". The auditor could not confirm the version label or that date. A third-party index of arXiv shows, for the same number, an abstract that calls the preprint a research draft under audit; the auditor could not tell which version that abstract belongs to.

## 2. Rounds

All three rounds took place on 6 December 2026. The briefs for rounds 1 and 2 asked for an adversarial reading with a verdict of ship, fix then ship, or blocked.

| Round | Input | Scope | Outcome |
|---|---|---|---|
| 1 | Version 1 (PDF, Sections 1 to 8) | Seven lines of attack: the imported theorem; existence of the parameters and order of quantifiers; the integer minor and its real size; the p-adic analysis and the Taylor determinant; the reductions, the several-prime bound and the lower bound; numerical checks; prior work and typography | No gap found. Fix then ship, with seven corrections. |
| 2 | Version 2 (LaTeX, PDF, companion script) | Sections 9 to 15, which were new: the adelic product, the divisibility at denominator primes, the bound for large numerators, the denominator theorem, the numerator obstruction, the restricted exponents and the script | No gap found. Fix then ship, with five corrections. |
| 3 | Version 3 (LaTeX, PDF, list of changes) | Whether the twelve corrections were made; leftover symbols after the renaming; the compiled PDF | All twelve present. Three presentational items remained (Section 3). |

The twelve corrections concerned presentation and attribution: stating the dependence on the interpolation theorem beside Theorems 1 to 3 and giving its full hypotheses; adding the transfer of the lower bound from ξ = Lx to x at the end of Section 6; numbering the results; citing Mahler and Krisman's denominator-form preprint; describing the obstruction of Section 14 as formal; writing out the inequality obtained from (12) without the factor b/B; and removing clashes between symbols. None changed what is proved.

For round 3 the auditor compared the version 2 and version 3 sources token by token after mapping each renamed symbol to a common form. The 78 remaining differences are the intended corrections, and no formula changed otherwise.

## 3. Changes made by the auditor in this release

At the operator's instruction the auditor edited the version 3 source directly, without returning it to the author:

1. Title page: the author line, the acknowledgments and the disclosure. `pdfauthor` now names the author.
2. End of Section 10: the proof-end mark is set flush right. It had wrapped to the left margin of the next line.
3. The note under Theorems 1, 2 and 3 begins "The proof uses" in place of "The upper bound uses", since Theorems 2 and 3 state no upper bound.
4. Section 15: the valuation v_p(x) is written k_0 in place of υ_p, which was hard to tell from v_p in print. The prime p is fixed throughout that section, so no dependence is lost, and k_0 is used nowhere else.

No statement, formula or step of a proof was changed. A comparison of the text of the two PDFs, page by page, shows these changes and no others. On page 9 only the proof-end mark moved. Pages 2 to 7, 10, 11, 13 and 15 carry the same words in the same places (reported word positions agree to within 0.04 pt). The source compiles with no LaTeX warning and no overfull or underfull box.

## 4. What was checked, and how

Sections 1 to 8 were re-derived step by step in round 1, and Sections 9 to 15 in round 2. The computations below supported the reading. The programs are in `audit/`, with their logs.

| Subject | Check | Program |
|---|---|---|
| Section 2, parameters | Explicit rational parameters satisfying every inequality, for ν = 2.01 at p = 2 and for S = {2, 3}, with a dimension that meets all the conditions: m = 48,620,600 and m = 48,304,558. For the parameters of the companion script, with the further conditions of Sections 10 to 13, m = 243,779,960 works. | `params.py`, `params_v2.py` |
| Section 2, interpolation | Rank of the interpolation matrix modulo 2^31 − 1 in 45 cases, the largest 3,840 by 6,545. Full row rank in every case inside the thresholds of the cited theorem. Below them the rank drops when a weight w_i is smaller than θKw_0 and the additive centres are equal, and stays full with the same weights and distinct centres. Truncating the logarithm as in Section 2 leaves the rank unchanged; a shorter truncation does not. | `ranktest.py`, `ranktest2.py`, `ranktest3.py` |
| Sections 3 to 5 | On two complete instances at p = 2: the entries (3) are integers; the Cauchy bound behind (4); bound (6) for every coefficient; and the non-asymptotic form of (5) to (7) on 12 nonzero minors each. | `toy.py` |
| Section 4, norms | The Gauss-norm facts for p ≤ 11 and indices up to 500; lcm(1, ..., n) ≤ 4^n for n ≤ 3,000; v_2(log_2(3) + 44/25) = 14. | `gauss.py` |
| Section 4, identity (5) | The identity holds exactly, with ξ kept as a symbol, on 70 random instances with m = 1 and m = 2. | `identity5.py` |
| Section 5, inequality (7) | Holds on 87 nonzero test determinants for p = 2, 3, 5 and m = 1, 2. | `test7.py` |
| Sections 9, 11, 12 | On eight instances: the factorization of the cleared matrix as Coef times Vec, entry by entry, including rows with j' = 0 and primes dividing r_1 r_2; χ_i ≥ 0 and the identity for Z/Δ; the q-adic bound from distinct labels on every nonzero minor tested; the real bound of Section 12. On three instances where q does not divide D_H the bound is close to the truth: 22 against 26, 4 against 9, 7 against 13. | `v2checks.py`, `v2checks_sharp.py` |
| Section 10 | The constants R_∞, Q_H, E_tr, E_hol and c_∞ agree with Lemmas 8 and 9 of Liu, Jiang and Zhang in the copy read. | by hand |
| Sections 14, 15 | The label-count limits (m + 1)(A/θ)^m and 2(m + 1)K A^m; the three displayed valuations, recomputed with separate code; v_p(log_p a) ≥ 1 on 160 random rational p-units; the three constructions of Section 15 on five pairs (a, p). | `sec15.py` |
| Companion script | Runs without error. Its truncation of the logarithm series at twice the precision is sufficient, because term k has valuation at least k v_p(δ) − v_p(k) ≥ k/2. | by hand |

The programs were written against versions 1 and 2 and use their symbols; `audit/README.md` gives the correspondence with version 3.

## 5. Not checked, or not confirmed

- The proof of Corollary 4 of Liu, Jiang and Zhang, and every Lean artifact (Section 1).
- The version label and the revision date of that preprint (Section 1).
- Krisman's denominator-form preprint (Hexagon 2612.00577v1). The auditor could not open the paper. Hexagon's public listing confirms the title and the contributor, and its abstract, as summarized by the auditor's retrieval tool, describes the denominator half of a Ridout-type theorem for numbers u log s + v with rational data and leaves the numerator half open. That agrees with how the paper describes it. The statements attributed to its Theorem 1.1 and to its Section 6, Propositions 6.1 and 6.2, were not compared with the source. The listing records the deposit on 6 December 2026 (UTC); the bibliography says 5 December 2026.
- The pinpoint references to Krisman, Hexagon 2612.00426v1 (Section 3, Lemma 3.1), and to Yu, Hexagon 2612.00506v1 (Section 3, Lemma 3.1 and Section 3.2, Lemma 3.2). Both papers exist under the cited titles and contributors. Their contents were not compared with the paper.
- The page reference to Mahler's 1933 paper. The bibliographic data of both Mahler papers were confirmed.
- Whether the results are new. On 6 December 2026 the auditor searched arXiv and the web, searched Hexagon by keyword through a search engine, and read the titles of Hexagon's December 2026 listing. It found no earlier proof that μ_p(log_p a) = 2 and none of the product bounds. The nearest items found were explicit p-adic lower bounds of a different kind (Palojärvi and Seppälä, arXiv:2107.00971) and an irrationality result for products of two p-adic logarithms (Krisman, Hexagon 2611.00921). A search that finds nothing does not establish novelty, and Hexagon's listings for October and November 2026 were not read title by title.

## 6. Remarks from the audit that are not in the paper

- The thresholds in the interpolation theorem cannot simply be dropped. When every weight w_i is below θKw_0 and the additive centres are equal, the rows satisfy explicit linear relations and the rank falls (for instance, corank 105 among 520 rows in one case of `ranktest.py`).
- The dimension is very large even for a modest target: with the parameters chosen in the audit for ν = 2.01 it is about 4.9 × 10^7, and K is near 10^42316. The thresholds are ineffective, and nothing in the argument suggests a practical bound.
- The obstruction of Section 14 is formal. It rules out extracting numerator powers from every maximal minor by vanishing on the zero-numerator fibre. It does not rule out an argument that uses height information or a specially chosen minor, as the paper says.

## 7. Files

| File | Relation to the audited material |
|---|---|
| `tex/paper.tex` | Version 3 source as audited in round 3 (SHA-256 `172a82d55df8b4d7648ba07a621d38de4658351ecd946fa7c6014eca60205ae7`) with the changes of Section 3 |
| `paper.pdf` | Built from `tex/paper.tex` with pdfTeX 1.40.25 (TeX Live 2023) on 6 December 2026 |
| `verify_padic_logarithm.py` | Byte-identical to the script audited in round 2 (SHA-256 `4a72404215d8809641f0d5db4aefcf4258bae9c6d57f74e327cf036c19cd1d55`) |

Inputs of the earlier rounds, for reference: version 1 PDF `48034431d2fba00337a2af9c3319df78cf3668415f4b5a758465e20dd63e319b`; version 2 source `d033d678f23f00187b28e79ca480ab8ca3c2e6a90c6f52207782ea631b634d43` and PDF `0a39f7fd829d970014696ee59b1b06fbc3da148c8f9e76cd3b9328b952f386a5`; version 3 PDF as received `ac24074a1e52dd9ee6108940b1a46177d8656e1186126fd4f5be9f03d1753eb7`. `SHA256SUMS` fixes every file of this repository.
