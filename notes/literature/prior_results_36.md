# Prior results for the 36 series of the main paper (wave 6, task 1, 2026-12-30)

Question (brief `notes/handoff_2026-12-30g_1_prior_results_36.md`): for each row of `manuscript/main.tex`, tab:series,
what is the best *published proof* of a congruence for S_p = sum_{k<p}(Ak+B)a_k z^k (mod p^4 with the L-value term,
mod p^3, or mod p^2), and does a published (or conjectured) constant agree with c?

Numerical check: `scripts/prior_results_check.py` (pure Python, exact mod p^4), output
`data/anomalous/outside/prior_results_check.txt`. Every literature statement below that has a formula was checked as
printed at all admissible primes 19 <= p < 400 (71 primes; 69 for Row 36). All pass. Conversions used (each checked
71/71): E_{p-3} == 2 L(3-p,chi_-4), B_{p-2}(1/3) == 9 L(3-p,chi_-3), E_{p-3}(1/4) == 16 L(3-p,chi_-8) (mod p).

## Main findings

1. **The shape of Theorem 1.1 and all 36 constants were conjectured before.** H. Cohen and J. Guillera, *Rational
   hypergeometric Ramanujan identities for 1/pi^c: survey and generalizations*, arXiv:2101.12592 (2021; no journal
   reference on arXiv), Section 6.1 table and Section 8, state S_p == P(0)(D/p)p + C_3 L(D,3-p)p^3 (mod p^4) for every
   one of the 36 rational series (their #1-#36), as an observation ("the recipe, made precise by the second author":
   replace L(D,2) in the x^3 Taylor coefficient by a rational multiple of L(D,3-p)). **Their C_3 equals our c in all 36
   rows** (compared entry by entry; their numbering -> our rows below). They give no proof and no formula for C_3; the
   "suitable rational number" is found numerically. So: the uniform shape and the constants are *not* new as
   statements; Theorem 1.1 proves them. Theorems 1.2 / l1:intro (c as a CM value of D_ell, resp. R(h_1)) remain new as
   far as this search finds.
2. **Sun conjectured the full mod-p^4 law, with the same constant, for 16 rows**: Rows 1, 2, 4 (Sun, Sci. China Math.
   54 (2011), Conj. 5.1(ii), which for Row 3 has only the half sum; Row 1 proved by Sun in 2012), 11 (see Mao-Wen,
   Remark 1.3), and 5, 6, 9, 12, 13, 14, 15, 17, 18, 23, 25, 28 (Sun, *Open conjectures on
   congruences*, arXiv:0911.5665v59 (2011), Part A, in the form (1/p^a)sum_{k<p^a} == B(p^a/3) + (p^{a-1}/3)kappa
   p^2 B_{p-2}(1/3) mod p^3, resp. with E_{p-3} or E_{p-3}(1/4)). Constants all match c (script). Sun's 2019 list
   (Nanjing Univ. J. Math. Biquarterly 36 (2019), read only through a fetch summary) still lists Rows 5, 15, 17 (in an
   equivalent mod-p form) as open.
3. **Published proofs of the full law mod p^4 exist for exactly four rows: 1, 2, 4, 11** (WZ method). Row 4's proof
   (Hu-Mao 2017) was not opened by me either; see the Row 4 note below.
4. **Mod p^3 (Zudilin's conjecture S_p == B chi(p) p):** row-specific proofs for all primes only for Rows 1, 2, 4, 11
   (from the p^4 results; Row 11 also Zudilin 2009) and Row 12 (Guo-Zudilin 2019). General results:
   Beukers (ANT 20 (2026)) proves it at primes *split* in the CM field: arXiv v3 Thm 1.22 for the hypergeometric
   families s = 2, 3, 4 (CM points that are not elliptic points; Row 4, alpha = i/2, is explicitly excluded; other rows
   not checked one by one), and v3 Thm 1.26 (= Thm 1.27 in v2, the number main.tex cites) for level one, **with an
   undetermined sign +-p**. Nothing at inert primes outside Rows 1, 2, 4, 11, 12.
5. **Mod p^2: every row**, by Chisholm-Deines-Long-Nebe-Swisher, Mathematics 1 (2013), Thm 1 (d = 2, 3, 4, 6, any CM
   lambda with |lambda| < 1; sign +1 iff ordinary), see also Babei-Roy-Swisher-Tobin-Tu, Results Math. 80 (2025), Thm 1.3.
6. **Half sums.** Row 11's lower half mod p^4 is already **Z.-W. Sun, Illinois J. Math. 56 (2012), Thm 1.2**:
   sum_{k<=(p-1)/2}(20k+3)C(4k;k,k,k,k)/(-2^10)^k == (-1/p)p(2^{p-1}+2-(2^{p-1}-1)^2) mod p^4. This agrees with
   prop:halfsplitWZ (S_lo == (-1/p)p(4-2^{1-p})): the two right-hand sides differ by -(2^{p-1}-1)^3 p/2^{p-1} == 0
   mod p^4 (also checked, 71/71). So prop:halfsplitWZ's S_lo is a re-proof, and its S_hi follows from Sun (2012) +
   Mao-Wen. The wave-4 survey (`halfsplit_lowerhalf_lit.md`) missed this; the 2019 list's Remark 23(b) says the half
   sums "were determined by Zudilin and Sun". Other halves: Row 1 (Sun 2012, p^4), Row 2 (Long 2011, (J.2), p^4), Row 3
   (Swisher 2015, (L.2), p^3; Mao 2024, p^4), Row 4 (Osburn-Zudilin 2016, (K.2), p^4), Row 12 (Guo-Zudilin 2019, p^3).

## Row 4 (Hu-Mao): same finding as the Row 4 agent

The Row 4 agent's `notes/literature/row4_42k5.md` says Hu-Mao (Ramanujan J. 42 (2017) 713-723) was not opened
(paywalled, no arXiv). I could not open it either (Springer search page disallowed for the fetch tool; no arXiv copy
found). I confirm the second-hand attribution: Mao-Zhang, arXiv:1511.05553v5, p. 2, "The congruence conjecture (1.4)
was solved by Hu and the first author [HM]", with (1.4) = Sun's full Row-4 law S_p == 5p(-1/p) - p^3 E_{p-3} mod p^4,
reference [HM] = D.-W. Hu and G.-S. Mao, On an extension of a Van Hamme supercongruence, Ramanujan J. 42(3) (2017),
713-723. The statement itself checks numerically (71/71) and its constant gives c = -2. So: agreement with the Row 4
agent; the attribution rests on Mao-Zhang and Li-Wang, not on the paper itself.

## Table

The exact statements checked (as printed, with their moduli) are the entries of `LIT` in
`scripts/prior_results_check.py`; their pass counts are in the output file.


"Best prior proof" = best published proof found for the full sum S_p (all admissible p unless stated).
"Beukers" = mod p^3 at split primes only. "CDLNS" = mod p^2. "Conj." = where the mod-p^4 constant was conjectured.
CG# = Cohen-Guillera's formula number. Constant column: "=" means the published/conjectured constant equals c
(checked numerically where a formula with E/B/L appears; CG by comparing the rational numbers).

| Row | series | best prior proof (full sum) | reference | method | p^4 constant conjectured | matches c? |
|---|---|---|---|---|---|---|
| 1 | (4k+1)(-1)^k | **mod p^4** | Sun, Illinois J. Math. 56 (2012) Thm 1.1 | WZ | Sun; CG#33 | = (2) |
| 2 | (6k+1)/4^k | **mod p^4** | Mao-Wen, Ramanujan J. (2021) Thm 1.1 | WZ | Sun Sci. China 2011; CG#35 | = (-2) |
| 3 | (6k+1)(-1/8)^k | mod p^3 split (Beukers); half sum mod p^4 (Mao 2024) | Beukers ANT 2026; Mao, Acta Math. Sin. 40 (2024) Thm 1.1 (half) | modular / WZ | CG#34 (full); Sun 2011 (half only) | = (1) |
| 4 | (42k+5)/64^k | **mod p^4** (reported) | Hu-Mao, Ramanujan J. 42 (2017) (not opened) | WZ (per Li-Wang) | Sun Sci. China 2011; CG#36 | = (-2) |
| 5 | (5k+1)(-9/16)^k | mod p^3 split; mod p^2 | Beukers; CDLNS | modular | Sun 0911.5665 A8; CG#24 | = (5/2) |
| 6 | (6k+1)(1/2)^k | mod p^3 split; mod p^2 | Beukers; CDLNS | modular | Sun 0911.5665; CG#30 | = (-15/4) |
| 7 | (15k+2)(2/27)^k | mod p^3 split; mod p^2 | Beukers; CDLNS | modular | CG#31 | = (-20/9) |
| 8 | (33k+4)(4/125)^k | mod p^3 split; mod p^2 | Beukers; CDLNS | modular | CG#32 | = (-78/25) |
| 9 | (51k+7)(-1/16)^k | mod p^3 split; mod p^2 | Beukers; CDLNS | modular | Sun 0911.5665 A20; CG#25 | = (15/2) |
| 10 | (9k+1)(-1/80)^k | mod p^3 split; mod p^2 | Beukers; CDLNS | modular | CG#26 | = (1/4) |
| 11 | (20k+3)(-1/4)^k | **mod p^4** | Mao-Wen, Ramanujan J. (2021) Thm 1.2 (p^3: Zudilin, JNT 129 (2009) Thm 3) | WZ | Sun; CG#12 | = (6) |
| 12 | (8k+1)(1/9)^k | **mod p^3** (all p) | Guo-Zudilin, Adv. Math. 346 (2019) (2) | q-microscope | Sun 0911.5665; CG#19 | = (-15/8) |
| 13 | (28k+3)(-1/48)^k | mod p^3 split; mod p^2 | Beukers; CDLNS | modular | Sun 0911.5665; CG#14 | = (15/8) |
| 14 | (10k+1)(1/81)^k | mod p^3 split; mod p^2 | Beukers; CDLNS | modular | Sun 0911.5665 (E_{p-3}(1/4)); CG#20 | = (-1/3) |
| 15 | (7k+1)(32/81)^k | mod p^3 split; mod p^2 | Beukers; CDLNS | modular | Sun 0911.5665; CG#18 | = (-10/3) |
| 16 | (65k+8)(-256/3969)^k | mod p^3 split; mod p^2 | Beukers; CDLNS | modular | CG#13 | = (20/3) |
| 17 | (260k+23)(-1/324)^k | mod p^3 split; mod p^2 | Beukers; CDLNS | modular | Sun 0911.5665 & 1103.4325; CG#15 | = (10/3) |
| 18 | (40k+3)(1/2401)^k | mod p^3 split; mod p^2 | Beukers; CDLNS | modular | Sun 0911.5665; CG#21 | = (-45/392) |
| 19 | (280k+19)(1/9801)^k | mod p^3 split; mod p^2 | Beukers; CDLNS | modular | CG#22 (Sun: mod p^3 only) | = (-5/24) |
| 20 | (26390k+1103)/99^{4k} | mod p^3 split; mod p^2 (p^4: author's own preprint [Jha1103]) | Beukers; CDLNS | modular | Zhao (MathOverflow 303910, not opened); CG#23 | = (-5/1089) |
| 21 | (21460k+1123)(-1/882^2)^k | mod p^3 split; mod p^2 | Beukers; CDLNS | modular | CG#17 (Zudilin (22): mod p^3 only) | = (50/147) |
| 22 | (644k+41)(-1/25920)^k | mod p^3 split; mod p^2 | Beukers; CDLNS | modular | CG#16 (Sun: mod p^3 only) | = (1/6) |
| 23 | (615k+53)(-1/1024)^k | mod p^3 split; mod p^2 | Beukers; CDLNS | modular | Sun 0911.5665; CG#27 | = (15/4) |
| 24 | (165k+13)(-1/3024)^k | mod p^3 split; mod p^2 | Beukers; CDLNS | modular | CG#28 | = (5/18) |
| 25 | (14151k+827)(-1/250000)^k | mod p^3 split; mod p^2 | Beukers; CDLNS | modular | Sun 0911.5665; CG#29 | = (39/50) |
| 26 | (63k+8), D=-7 | mod p^3 split, up to sign; mod p^2 | Beukers v3 Thm 1.26; CDLNS | modular | CG#1 | = (20) |
| 27 | (28k+3), D=-8 | same | same | modular | CG#8 | = (-15/2) |
| 28 | (154k+15), D=-11 | same | same | modular | Sun 0911.5665 (E_{p-3}(1/4)); CG#2 | = (15) |
| 29 | (11k+1), D=-12 | same | same | modular | CG#9 | = (-5/8) |
| 30 | (63k+5), D=-16 | same | same | modular | CG#10 | = (-5/4) |
| 31 | (342k+25), D=-19 | same | same | modular | CG#3 (Sun A9: mod p^3) | = (5/2) |
| 32 | (506k+31), D=-27 | same | same | modular | CG#4 | = (5/12) |
| 33 | (133k+8), D=-28 | same | same | modular | CG#11 | = (-5/81) |
| 34 | (5418k+263), D=-43 | same | same | modular | CG#5 (Zudilin (21), Sun A10: mod p^3) | = (5/64) |
| 35 | (261702k+10177), D=-67 | same | same | modular | CG#6 (Sun A11: mod p^3) | = (5/104) |
| 36 | Chudnovsky, D=-163 | same | same | modular | CG#7 (Sun A12: mod p^3) | = (5/36992) |

## Where Theorem 1.1 is new and where it re-proves

- **Re-proves known theorems mod p^4:** Rows 1, 2, 4, 11 (and Row 20, where the earlier proof is the author's own
  preprint).
- **New mod p^4 (as far as this search finds): the other 31 rows** (3, 5-10, 12-19, 21-36), although for all of them
  the statement with the same constant was conjectured by Cohen-Guillera (2021), and for 12 of them (5, 6, 9, 12, 13,
  14, 15, 17, 18, 23, 25, 28) also by Sun (2011); Row 3's full sum only by Cohen-Guillera.
- **New mod p^3 at inert primes:** all rows except 1, 2, 4, 11, 12. At split primes mod p^3 follows from Beukers for the
  levels 2-4 rows his Thm 1.22 covers, and up to sign at level one.
- **New in any case:** the closed formulas for c (Thms 1.2 and l1:intro); Cohen-Guillera only find C_3 numerically.

## Literature not reached

- Hu-Mao, Ramanujan J. 42 (2017): not opened (see above).
- B. He, Proc. Amer. Math. Soc. 143 (2015) 5173-5180 (doi:10.1090/proc/12695): only the abstract (no congruence shown).
- Zhao, MathOverflow 303910 (Row 20): not opened here (cited in main.tex).
- Sun's 2019 list (Nanjing Univ. J. Math. Biquarterly 36): host unreachable by curl; read only through a fetch summary.
- Springer page of Mao-Wen (doi:10.1007/s11139-021-00400-3): fetch rate-limited twice, so the journal title is unchecked
  (see the bibliography remark in `notes/main_intro_prior_results_draft.md`).
- Crossref and arXiv export API are blocked from this machine; DOIs were taken from arXiv abstract pages (journal-ref),
  publisher pages that opened (AMS, MDPI, Springer for Mao 2024), and main.tex.

## Papers opened (full text unless stated)

Sun, Sci. China Math. 54 (2011), arXiv:1001.4453 (Conj. 5.1); Sun, Open conjectures on congruences, arXiv:0911.5665v59
(LaTeX source); Sun, arXiv:1103.4325 (LaTeX source); Sun, Illinois J. Math. 56 (2012), arXiv:1011.1902; Mao-Wen,
arXiv:1910.00779 (journal-ref "The Ramanujan Journal (2021)"); Mao, arXiv:1910.09983 (= Acta Math. Sin. Engl. Ser. 40
(2024) 1015-1028, doi:10.1007/s10114-023-1152-8, publisher page opened); Mao-Zhang, arXiv:1511.05553; Mao,
arXiv:1911.01790; Zudilin, JNT 129 (2009), arXiv:0805.2788; Guo-Zudilin, Adv. Math. 346 (2019), arXiv:1803.01830;
Guo-Zudilin, arXiv:1802.04616, arXiv:2001.02311; Zudilin, arXiv:1912.06829; Long, PJM 249 (2011), arXiv:0912.0197;
Swisher, arXiv:1504.01028; Beukers, arXiv:2403.03301 v2 and v3 (journal-ref ANT 20 (2026) 1727-1768); Babei-Roy-
Swisher-Tobin-Tu, arXiv:2408.08844; CDLNS, Mathematics 1 (2013), doi:10.3390/math1010009 (publisher page, Theorem 1);
Cohen-Guillera, arXiv:2101.12592; Guillera, arXiv:2312.16827, arXiv:1908.05123; Wang-Pan, arXiv:1806.02735; Wang-Sun,
arXiv:2006.02918; C. Wang, arXiv:2003.09888; Guo-Liu, arXiv:1903.03766; Guo-Wang, arXiv:2501.09626; J.-C. Liu,
arXiv:1807.03987, arXiv:2001.03941; Qi, arXiv:2604.04006, arXiv:2603.18463; Z.-H. Sun, arXiv:2111.04538,
arXiv:2204.10132; Z.-H. Sun-Ye, arXiv:2408.09776; Allen, arXiv:2202.05408; Meng-Sun, arXiv:1502.06909; Zhang-Zhang-Wu,
AIMS Math. 10 (2025) (publisher page). The last dozen contain nothing on the 36 rows beyond what is listed above.
