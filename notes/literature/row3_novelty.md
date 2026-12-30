# Is the full Row 3 law new? (wave 7, task 1, audit4, 2026-12-30)

Question (brief `notes/handoff_2026-12-30h_1_audit4_row3.md`, item 3): is

    sum_{k<p} (6k+1) C(2k,k)^3 / (-512)^k == (-2/p) p + p^3 L(3-p, chi_-8)   (mod p^4)

published, conjectured, or not found?

## Answer: PUBLISHED (and conjectured before that)

- **Proved:** G.-S. Mao, *Proof of two supercongruences of truncated hypergeometric series 4F3*, Acta Math. Sin. (Engl.
  Ser.) 40(4) (2024) 1015-1028, doi:10.1007/s10114-023-1152-8, arXiv:1910.09983 (v1 Oct 2019, v3 Nov 2024 "Accepted by
  Acta Mathematica Sinica, English Series"). **Theorem 1.5:** for p > 3,
  4F3(7/6,1/2,1/2,1/2; 1/6,1,1; -1/8)_{p-1} = sum_{n=0}^{p-1}(6n+1)C(2n,n)^3/(-512)^n == p(-2/p) + (p^3/16)E_{p-3}(1/4)
  (mod p^4). Proof (Section 4): the Chen-Xie-He WZ pair summed over 0 <= n <= p-1 and 1 <= k <= p-1, giving
  sum F(n,0) = F(p-1,p-1) + sum_k G(p,k), then Lemmas 4.1-4.6 (Euler-polynomial and harmonic-number congruences).
  E_{p-3}(1/4) = 4^{3-p} L(3-p,chi_-8) exactly (checked for even n <= 60 as E_n(1/4) = 4^{-n}L(-n,chi_-8)), so
  (p^3/16)E_{p-3}(1/4) == p^3 L(3-p,chi_-8) mod p^4: this is exactly our Row 3 with c = 1.
  Theorem 1.1 of the same paper is the lower half, which the journal paper already cites as [MaoActa, Theorem 1.1];
  earlier agents opened the paper for Theorem 1.1 and missed Theorem 1.5.
- **Conjectured:** Z.-W. Sun, *Open conjectures on congruences*, Nanjing Univ. J. Math. Biquarterly 36 (2019) 1-99,
  Conjecture 22(i), (2.16), case n = 1 (Mao's Remark 1.6). Read through a fetch of Sun's PDF: (2.16) is
  (-512)^n/((pn)^3 C(2n,n)^3) [sum_{k<pn}(6k+1)C^3/(-512)^k - (-2/p)p sum_{r<n}(6r+1)C^3/(-512)^r] == -4E_{p-3}(1/4)
  mod p; at n = 1 this is the statement above. Sun's Remark 22(c) does not list (2.16) as confirmed (the list predates
  Mao's preprint).
- **Equivalent earlier conjecture:** Sun, Sci. China Math. 54 (2011) 2509-2535 (arXiv:1001.4453, journal paper's
  `SunEul`), Conjecture 5.1(ii), last display: sum_{k<=(p-1)/2}(3k+1)C^3/(-8)^k == 4(2/p) sum_{k<p}(6k+1)C^3/(-512)^k
  - 3(-1/p)p (mod p^4). Given Mao's lower half at -8 (arXiv:1911.01790, Thm 1.1), this is equivalent to the Row 3 full
  law; Mao, arXiv:1911.01790, Remark 1.2, derives it from his Theorem 1.1 there and [11, Theorem 1.5] (= MaoActa).
  The wave-3/6 notes said Conj. 5.1(ii) has "only the half sum" of Row 3; that missed this last display.
- **Observed numerically:** H. Cohen and J. Guillera, arXiv:2101.12592 (2021), Section 3 list #34 (N = 4, a = -2^3,
  P = 6x+1) and Section 6.1 table: D = -8, C_3 = 1, with S_p == P(0)(D/p)p + C_3 L(D,3-p)p^3 (mod p^4) as an
  observation.

All four statements (Mao Thm 1.5 as printed, Sun's 5.1(ii) last display, our form with L(3-p,chi_-8) from
`data/lvals/odd_-8.txt`) were checked at the 76 primes 5 <= p < 400 (`scripts/audit4_check.py`).

**Consequence for the paper:** prop:halfsplitS2direct gives a second, independent elementary proof of Row 3's full law
(via the partner point z = -8, the Chen-Xie-He full sum at -8, Mao's lower half at -8, and Lemma s2refl), not a new
theorem. rem:halfsplitS2direct(1), rem:halfsplitS2(3) and rem:halfsplitRow4(3) were corrected. The same holds for the
corollary of (a), sum_{k<p}(3k+1)C^3/16^k == p mod p^4: SunEul Conj. 5.1(ii), a = 1 of the last congruence (mod p^5,
with (7/6)p^4B_{p-3}); Sun's 2019 list, (2.13) and Remark 22(c), says D.-W. Hu's thesis proves the left side of (2.13)
with n = 1 is p-integral (that is, this congruence; thesis not seen); Cohen-Guillera formula (44), C_3 = 0.

## Where I searched

- Mao's papers: arXiv:1910.09983 (full text, all theorems and Section 4), arXiv:1911.01790 (full text: Thm 1.1, Rem
  1.2, references), arXiv:1511.05553 (Mao-Zhang; Thm 1.2, Lemma 3.3, p. 2), arXiv:2003.14221 (first page only; other
  sum).
- Sun: arXiv:1001.4453 (Sci. China 2011, Section 5, Conj. 5.1 in full), arXiv:0911.5665 (LaTeX source, 2011 version:
  Conj. A34 has the lower half at -512, not the full sum), the 2019 journal version of the list on Sun's homepage
  (through two fetch summaries; the host does not resolve from the shell), arXiv:1104.3856 (no hit).
- Cohen-Guillera arXiv:2101.12592 (full text; v1 is the only version, no journal-ref).
- Web searches (standard and extended) for the sum with "-512", "(6k+1)", "mod p^4", "E_{p-3}(1/4)", for q-analogues
  (Guo, Guo-Schlosser, Wang-Pan, Liu, Chen-Xia, Tauraso), and for 2024-2026 arXiv. Hits opened: Z.-H. Sun
  arXiv:2611.16834 (quotes Long's half sum mod p^3 only), Mu-Zhong arXiv:2611.20776 (no hit), arXiv:2604.06238 (other
  coefficients), Li-Wang arXiv:2612.20892 (Row 4 only).

## Citations of the audited block, opened and matched

| Paper | statement used | match |
|---|---|---|
| Mao-Zhang, Ramanujan J. 50 (2019) 1-11, doi:10.1007/s11139-019-00138-z, arXiv:1511.05553v5 | Thm 1.2 = (1.3): sum_{k<=h}(3k+1)C^3/16^k == p + 2(-1/p)p^3E_{p-3}; Lemma 3.3 via Staver's identity (as stated in prop:halfsplitS2direct(a)) | yes |
| Mao, arXiv:1911.01790 (J. Symbolic Comput. 2021, doi:10.1016/j.jsc.2021.04.001 per arXiv) | Thm 1.1: lower half at -8 with (p^3/4)(2/p)E_{p-3}(1/4); WZ pair of Chen-Xie-He, Section 2 (= the pair in (b)); intro quotes CXH's full sum at -8 | yes |
| Guillera-Zudilin, Proc. AMS 140 (2012) 765-777, doi:10.1090/S0002-9939-2011-10950-X, arXiv:1004.4337 | proof of (10): F = (3n+2k+1)(1/2)_n(1/2+k)_n^2 2^{2n}/(1)_n^3, G = -(1/2)_n(1/2+k)_{n-1}^2 2^{2n}/(1)_{n-1}^3 (= the pair in (a)); (10) is the half sum mod p^3, which equals the full sum mod p^3 | yes |
| Sun, Sci. China Math. 54 (2011), arXiv:1001.4453 | Thm 1.1 (1.2), (1.3), (1.4) | yes |
| Long, PJM 249 (2011), arXiv:0912.0197 | Thm 3 = van Hamme's (2) = (J.2) mod p^4 | yes |
| Osburn-Zudilin, JMAA 433 (2016) 706-711, doi:10.1016/j.jmaa.2015.08.009, arXiv:1504.01976 | Thm 1.1 = (K.2); Guillera's pair | yes |
| Mao, Acta Math. Sin. 40 (2024), arXiv:1910.09983 | Thm 1.1 (Row 3 lower half) and Thm 1.5 (Row 3 full law) | yes |
| Li-Wang, arXiv:2612.20892 | attribution of Row 4's full law to Hu-Mao | as reported (first page) |

## Not opened

- D.-W. Hu and G.-S. Mao, On an extension of a Van Hamme supercongruence, Ramanujan J. 42 (2017) 713-723 (no arXiv copy
  found; link.springer.com and zbmath.org are blocked from this machine). Attribution of Row 4's full law to it: Mao-Zhang
  arXiv:1511.05553 p. 2 ("The congruence conjecture (1.4) was solved by Hu and the first author [HM]"), Sun's 2019 list
  Remark 22(c) ("(2.17): D.-W. Hu and Mao [33]"), Li-Wang. So the attribution is consistent across three sources but
  still second-hand.
- Mao's Acta paper on Springer (the published PDF): the arXiv v3 (accepted version, posted after publication) was read.
- D.-W. Hu's PhD thesis (cited by Sun for the 16^k full sum and for (2.23)).
- Chen-Xie-He, Ramanujan J. 40 (2016) 237-244 (their full sum at -8 is quoted by Mao and reproved in the paper).
