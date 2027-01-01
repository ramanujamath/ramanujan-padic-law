# Branch main-prior-results: what changed in manuscript/main.tex (wave 8, brief 1, 2026-12-30)

For the author to review before merging. Nothing was merged; main's main.tex is untouched.
Build: `latexmk -pdf main.tex`, 0 errors, no undefined references or citations; 62 pages (main: 61).

## Abstract
1. Added after "...and $c$ is an explicit rational number.": "Cohen and Guillera observed these congruences numerically for all thirty-six series, with the same constants; we prove them, and we give a formula for $c$."
2. Old: "The result contains Zhao's conjectured refinement for the $1103$ series. For $s=6$ no case appears to have been known modulo $p^4$, nor modulo $p^3$ at supersingular primes."
   New: "The result contains Zhao's conjectured refinement for the $1103$ series and conjectures of Z.-W. Sun for sixteen of the series. Modulo $p^4$ it was previously proved for five of the series, by the Wilf--Zeilberger method, and for the $1103$ series in a preprint of the author; for the other thirty, among them all series with $s=6$, it appears to be new, and so does the congruence modulo $p^3$ at inert primes for all but seven of the series."

## Introduction, Section 1.1 (Van Hamme paragraph)
3. Old: "...and Beukers proved the congruence modulo $p^3$ at split primes."
   New: "...at primes that split in the CM field, under hypotheses on the CM point (at level one, up to sign)."
4. Old: "Numerically, ... is added. Zhao proposed such a refinement for the series $26390n+1103$, with the constant $-\frac5{1089}$."
   New: keeps the first sentence, then "Cohen and Guillera [CohGui] recorded this observation for all 36 series, with a correction term of the form $c\,p^3L(3-p,\chi)$ and constants $c$ found numerically; these are the constants of Theorem 1.1. Earlier, Z.-W. Sun [SunE, SunOpen] had conjectured such refinements for sixteen of the series, and Zhao [ZhaoMO] for the series $26390n+1103$..."

## Section 1.3, Relation to earlier work (rewritten up to the level-one paragraph)
Based on notes/main_intro_prior_results_draft.md, with these changes to the draft:
- Row 3 added (Mao, Acta Math. Sin. 40 (2024), Theorem 1.5, full law mod p^4, p > 3, case c = 1; "a conjecture of Sun (see [MaoActa, Remark 1.6])"). So "Five cases were proved" (draft: four), "new modulo p^4 for the remaining 30 series" (draft: 31).
- Inert primes mod p^3: "new ... for all series except Rows 1, 2, 3, 4, 11, 12 and 20" (draft: 1, 2, 4, 11, 12; I added Row 3 and Row 20, whose mod-p^4 proof is in [Jha1103]).
- Beukers mod p^3 at split primes: worded as "for series of levels 2, 3 and 4 whose CM point satisfies the hypotheses there (in particular, it is not an elliptic point, which excludes Row 4)", not "for the series ... at CM points that are not elliptic points": Thm 1.22 has further hypotheses (delta(alpha) a p-adic unit, conditions on N, e), and the rows were not checked one by one.
- Row 4: "Mao and Zhang [MaoZhang, p. 2] report that Hu and Mao [HuMao] proved it." (draft: "was proved by Hu and Mao"). Hu–Mao was NOT opened, see below. The old text's Osburn–Zudilin (K.2) sentence moved to the half-sum sentence.
- Row 12: "Modulo p^3 and for all primes p > 3, Guo and Zudilin proved the case of Row 12". I checked this: Guo–Zudilin's abstract and (2) state both S(p-1) and S((p-1)/2) == p(-3/p) mod p^3 for p > 3, so the full sum is covered (they remark the upper-half terms are not 0 mod p^3).
- Closing: Old: "As far as we know, the remaining cases of Theorem 1.1 at levels 2, 3 and 4, the uniform shape of the law and the formula of Theorem 1.2 are new."
  New: "As far as we know, Theorem 1.1 is new modulo p^4 for the remaining 30 series, and modulo p^3 at the inert primes for all series except Rows 1, 2, 3, 4, 11, 12 and 20. What is new for all 36 series is a proof of the law in a uniform shape, and the formulas for c in Theorems 1.2 and 1.3, which appear to be new."

## Level-one paragraph
5. Old: "Beukers's modular method gives the congruence at ordinary primes for the class-number-one arguments ... [Beu, Theorem 1.27];"
   New: "... gives the congruence up to sign at the primes that split in Q(sqrt D) for the class-number-one arguments ... [Beu, Theorem 1.26], the sign being left open there;"
6. Appended to "As far as we know, no case ... at level one was known modulo p^4, nor modulo p^3 at supersingular primes": "; Sun [SunOpen] conjectured the congruence modulo p^3 for Rows 31, 34, 35 and 36, Zudilin [Zud] for Row 34, and Cohen and Guillera [CohGui] observed the full law, with our constants, for all eleven rows."

## Bibliography
- New: CohGui, SunOpen, GuoZud, LongPJM, MaoActa, MaoZhang.
- MaoWen title changed from "On two supercongruences of truncated hypergeometric series 4F3" (MaoActa's title) to the arXiv title "Proof of two supercongruences conjectured by Z.-W. Sun".

## Checks and what was not opened
- Beukers: published ANT 20 (2026) version (msp.org PDF, read through a fetch summary): Theorem 1.22 (split primes, levels 2-4) and Theorem 1.26 (level one, "We were unable to give an expression for the ± sign"), same numbers as arXiv v3; 1.27 was the v2 number.
- Opened myself: Mao arXiv:1910.09983 (Thms 1.1, 1.5, Remark 1.6; journal-ref and DOI from the arXiv record), Mao–Wen arXiv:1910.00779 (title, abstract), Mao–Zhang arXiv:1511.05553 (p. 2 and reference [HM]; journal-ref, DOI from arXiv), Guo–Zudilin arXiv:1803.01830 (abstract, (2), (3); journal-ref, DOI from arXiv), Long arXiv:0912.0197 (Theorem 3), Cohen–Guillera arXiv:2101.12592 (section titles 6.1 and 8; single version, no journal-ref).
- Taken from wave 6 / audit4 without re-checking: Cohen–Guillera's constants equal c in all 36 rows; Sun's sixteen rows and Rows 31, 34-36 in SunOpen; Zudilin's Row 34; LongPJM's DOI.
- NOT opened: Hu–Mao (Ramanujan J. 42 (2017) 713-723). A safety check stopped that step and it was not retried by any route. The citation follows Mao–Zhang p. 2.
- NOT confirmed: Mao–Wen's published journal title (Springer and the metadata services are not reachable from here). The arXiv record links this arXiv paper to doi:10.1007/s11139-021-00400-3; the author may want to check the title on the journal page.
