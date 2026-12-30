# Prior results for the anomalous paper (wave 8, brief 2, 2026-12-30)

Question (brief `notes/handoff_2026-12-30i_2_anomalous_novelty.md`): do Cohen–Guillera, Sun's conjecture lists or
other work already state (as theorem, conjecture or observation) any of the anomalous paper's claims: Conjectures A
and B and their proved cases, the anomalous table, the T_1 / companion laws, the second-digit laws?

Numerical check of every congruence quoted below: `scripts/anomalous_prior_check.py` (pure Python, exact, as printed),
output `data/anomalous/outside/anomalous_prior_check.txt`, all admissible primes 19 <= p < 400. All quoted statements
pass at every prime; the two "anomaly" lines fail as expected (S_p is not A chi(p) p mod p^3).

## Short answer

- **No overlap at p^2 or p^4 for the 74 series.** None of the sources read states a p^2 term (Conjecture A), a p^4
  law (Conjecture B), a companion law or a second-digit law for any of the 74 series, as theorem, conjecture or
  observation. Cohen–Guillera restrict themselves to rational *hypergeometric* products (their Introduction,
  "comments 1-2"), so the anomalous families are outside their survey.
- **Mod p^2, two of the 74 were conjectured by Sun:** the L5 series at -1/828 and -1/15228 (Sun, arXiv:1103.4325 =
  Adv. Lect. Math. 27 (2013) 149-197, Conjectures 6.4 and 6.5, second displays): S_p == A (p/q) p (mod p^2), q = 23, 47,
  i.e. A chi_D(p) p. Corollary cor:p2term of the paper proves these at the primes it allows. The same paper lists (m,d)
  = (147,15), (72,10) for the other two L5 series, but only for the sums without the linear factor.
- **The Clausen-type identity of Theorem A(1) (thm:clausen) is known:** Chan–Tanigawa–Yang–Zudilin, Adv. Math. 228
  (2011), Remark 6.5 states (sum u_n t^n)^2 = (1-ct^2)^{-1} sum C(2n,n) u_n x^n with x = t(1-at+ct^2)/(1-ct^2)^2 for
  every Zagier triple (there obtained "with the method given in [1]", i.e. Almkvist's), with the six cases as
  (1.5)-(1.7), (6.2)-(6.4). Read through a fetch of the publisher PDF (not opened in full). The paper itself already
  credits the (10,3,9) case to CTYZ in sec/inert.tex but states thm:clausen without attribution.
- **The series themselves are known** (the paper never says where they come from): CTYZ Section 5 lists all the 6A,
  (10,3,9) and (17,6,72) series at 1/50, 1/96, 1/320, 1/896, 1/10400, 1/39200; 1/54, 1/100, 1/324, 1/900, 1/10404,
  1/39204; -1/64, -1/288, -1/864, -1/10368, -1/39168 (CTYZ write (-17,-6,72), so z changes sign); the 6A series at
  -1/112, -1/400, -1/2704, -1/24304, -1/1060^2 are in Sun, Electron. Res. Arch. 28 (2020) (arXiv:1911.05456), proof
  of Theorem 1.3; the Leg32 series (Sun's p_n(4) = S_n^{(2)}(4)) at 1/576 and -1/4032 are Sun's Theorem 1.3 in
  Nanjing Univ. J. Math. Biquarterly 31 (2014) (arXiv:1104.3856), and -1/192 is Conjecture 4.2, (4.2), there (still
  marked unproved, as (2.11), in Sun's list arXiv:1102.5649); the Franel^4 series are Cooper's (Ramanujan J. 29 (2012), not
  opened; listed in Sun, arXiv:2009.04379, proof of Theorem 1.1).
- **Two anomalous series are missing from the paper's list.** Cooper's Franel^4 series at -1/64 ((4k+1),
  sum = 32 sqrt15/(45 pi)) and -1/324 ((17k+3), sum = 81 sqrt5/(20 pi)), as listed by Sun (arXiv:2009.04379, proof of
  Theorem 1.1), satisfy S_p == A chi(p) p (mod p^2) with chi = chi_-15, chi_-20, and fail modulo p^3 at 70 of 71 primes
  (script). They are not among the 74 (the paper's Franel^4 list is -1/20, 1/36, 1/196, 1/1296, 1/5776). Not fitted.
- **Fermat quotients at p^2 have a precedent in Sun's lists**, for other series: Sun, arXiv:1103.4325, Conjecture 1.3,
  sum_{k<p}(105k+44)(-1)^k C(2k,k)^2 T_k == p(20+24(p/3)(2-3^{p-1})) (mod p^3), T_k central trinomial (checked);
  and, for Apery polynomials, Sun's list arXiv:0911.5665v59, Conjecture B17 (reported there as confirmed by Guo and
  Zeng), sum (2k+1)(-1)^k A_k(-2) == p - (4/3) p^2 q_p(2) (mod p^3) (not a Ramanujan series; not checked here).
- **The d = 0 families (intro, Background) were partly conjectured by Sun:** Domb at -1/32, mod p^4 with the same
  constant c = 2 (Sun 1103.4325, Conjecture 5.2, third display, with E_{p-3} == 2 L(3-p,chi_-4)); Domb at -1/2 and
  -1/8 mod p^3 (Conjectures 5.2, 5.3); Apery at -1 mod p^3 (0911.5665 B17, Guo–Zeng). The survey's p^4 constants at
  -1/2 (c = 6 per unit A), -1/8 (15/4) and Apery -1 (3/2) also check.
- **Hypergeometric rows used by the paper** (good sides of Leg32/Leg54 = Rows 2-10, 23-25; the half-split block) fall
  under the main-paper findings (notes/literature/prior_results_36.md): Cohen–Guillera's Section 6.1 table and
  Section 8 state the p^4 law with our constants as an observation; Sun conjectured it for 16 rows. The "upside-down"
  series that enter lem:halftop are those of Guillera–Rogers, listed with their L-values in CG Section 7.
- **Lucas-type congruences (Theorem B, all digits):** for the sporadic sequences u_n themselves (not v_n =
  C(2n,n)u_n), Gessel–Lucas congruences with the logarithmic solution modulo p^2, a quadratic refinement modulo p^3 and
  digit reductions for the second solution are in Pineda Montoya, arXiv:2612.16252 (Dec 2026), already cited in
  sec/families.tex. Different sequences, same kind of statement; worth one sentence in the intro.
- **Archimedean logs:** CG Section 6.2 observe S(H,a,P;1/2) = c_0|D|sqrt(-D) log(c_1)/pi^2 with c_1 rational (in
  Q(sqrt7) for one series) for the hypergeometric series with a < 0. Logarithms of rational and real-quadratic numbers
  at the real place, as in the paper's Observation obs:arch, but for a different quantity; no relation is claimed.

## Table

| paper | statement | anomalous-paper label | relation |
|---|---|---|---|
| Cohen–Guillera arXiv:2101.12592v1, §§6.1, 8 | S_p == P(0) chi(p) p + C_3 L(3-p) p^3 mod p^4 for the 36 hypergeometric series (observation, C_3 numerical) | Background, abstract ("In a previous paper we proved ...") | same law as [Jha] Thm 1.1; to be credited |
| Cohen–Guillera, §1 (comments 1-2) | only rational hypergeometric products considered | Conj. A, B, tab:main | no overlap |
| Cohen–Guillera, §7 | upside-down series with L(D,c+1) values | lem:halftop, (C_hi) | context for "upside-down" |
| CTYZ Adv. Math. 228 (2011), Rem. 6.5, (1.5)-(1.7), (6.2)-(6.4) | (sum u_n t^n)^2 = (1-ct^2)^{-1} F(x(t)) | thm:clausen, Thm A(1) | same identity |
| CTYZ, §5 | 1/pi series for 6A, (10,3,9), (17,6,72) | tab:main rows 0-4, 11 (6A), 12-16, 24 ((10,3,9)), 45-49 ((17,6,72), z<0) | source of the series |
| Sun arXiv:1103.4325 (2013), Conj. 6.4, 6.5 | L5 at -1/828, -1/15228: S_p == A chi(p) p mod p^2 | rows 26, 27; cor:p2term | conjecture proved here mod p^2 (at the primes of thm:FrobC) |
| Sun arXiv:1103.4325, Conj. 5.2, 5.3 | Domb at -1/32 mod p^4 (c = 2), -1/2, -1/8 mod p^3 | Background ("d = 0 families") | same law, conjectured |
| Sun arXiv:0911.5665v59, B17 (Guo–Zeng) | Apery at -1 mod p^3 | Background | reduction mod p^3 known |
| Sun arXiv:1103.4325, Conj. 1.3 | (105k+44)(-1)^k C(2k,k)^2 T_k: p^2 term -24 (p/3) p^2 q_p(3) | Conj. A (shape) | precedent of a Fermat quotient at p^2, other series |
| Sun arXiv:1104.3856 (2014), Thm 1.3, Conj. 4.2 | Leg32 series at 1/576, -1/4032 (proved), -1/192 (conjectured) | rows 53-55 | source of the series; no congruences there |
| Sun arXiv:1911.05456 (2020), proof of Thm 1.3 | 6A series at -1/112, -1/400, -1/2704, -1/24304, -1/1060^2 | rows 6, 7, 8, 9, 10 | source; mod p^2 conjectures there are for S_k(1,m) sums, not our S_p |
| Sun arXiv:2009.04379 | Cooper's six Franel^4 series | rows 66-69; **-1/64, -1/324 missing** | two more anomalous series |
| Pineda Montoya arXiv:2612.16252 | Gessel–Lucas mod p^2, p^3 with log solution, sporadic u_n | Thm B (v_n) | analogous statement for u_n |

## Claims that need a citation or a reworded novelty sentence (applied, see git log)

1. Abstract, first sentence, and intro Background: [Jha]'s law was observed by Cohen–Guillera with the same constants
   (and conjectured by Sun for some rows). Applied: one clause in the abstract, one sentence in the intro.
2. Intro, Background, d = 0 sentence: Sun's Domb conjectures (and the Apery case). Applied.
3. Intro, list of families: where the series come from; Sun's mod-p^2 conjectures for L5 at -1/828, -1/15228; the two
   missing Franel^4 series. Applied (two sentences); new open-problems item for the missing series.
4. Intro, Theorem A(1): CTYZ Remark 6.5. Applied in the intro only. **sec/structure.tex thm:clausen itself should
   also carry "\cite[Remark~6.5]{CTYZ}"** (outside this brief's edit region; left for the user / an audit).
5. Intro, after Theorem B: pointer to Pineda Montoya for u_n. Applied.
6. Intro, Conjectures subsection: precedent of a Fermat quotient at p^2 (Sun's Conj. 1.3). Applied.
7. Half-split clause: upside-down series of Guillera–Rogers / CG §7. Applied.

## Sources

Opened in full (arXiv LaTeX source, current version): Cohen–Guillera arXiv:2101.12592v1; Sun arXiv:0911.5665v59,
arXiv:1102.5649, arXiv:1103.4325v9, arXiv:1104.3856, arXiv:1101.0600, arXiv:1112.1034, arXiv:1407.0967,
arXiv:1911.05456, arXiv:2009.04379; Babei–Roy–Swisher–Tobin–Tu arXiv:2408.08844; Beukers arXiv:2403.03301 (v3);
J.-C. Liu arXiv:2403.19503; arXiv:2404.16636; arXiv:2607.12330; arXiv:2609.29910; Y. Zhang arXiv:2103.05830;
Almkvist–Guillera arXiv:1201.5233; Almkvist arXiv:1211.6563; Almkvist arXiv:0902.4786; arXiv:2602.09352 (quadratic
irrational series); Pineda Montoya arXiv:2612.16252 (abstract and statements).
Read through a fetch summary of the PDF: Chan–Tanigawa–Yang–Zudilin, Adv. Math. 228 (2011) (NCTU repository copy);
Zudilin's AustMS 2009 slides.
Not opened: Almkvist–van Straten–Zudilin, Proc. Edinb. Math. Soc. 54 (2011) (host blocked); Chan–Cooper, Math. Proc.
Cambridge 153 (2012); Cooper, Ramanujan J. 29 (2012); Guo–Zeng (Apery mod p^3); Sun's 2019 journal list (Nanjing
Univ. J. Math. Biquarterly 36); Osburn–Straub–Zudilin; Chan–Wan–Zudilin, Israel J. Math. (2013). None of these is
cited in the edits. The 0911.5665v59 list and 1103.4325 are the arXiv versions; the journal version of 1103.4325
(Adv. Lect. Math. 27) was not opened, so conjecture numbers are those of arXiv v9.
