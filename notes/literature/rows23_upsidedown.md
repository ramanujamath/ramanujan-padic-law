# Rows 2 and 3: the upside-down congruences (U2), (U4) without [Jha] (AG-free task 2, 2026-12-30)

Question (brief notes/handoff_2026-12-30f_2_rows23_upsidedown.md): congruences mod p for
sum_k (ak+b) x^k/(k^3 C(2k,k)^3) at x = 16, -8, 256, -512, and whether Sun's mechanism for (1.14) runs at the
"divergent" partner points z = 4 and z = -8.

Result: yes at both points. prop:halfsplitS2direct and rem:halfsplitS2direct (sec/digits.tex, after rem:halfsplitS2).

## Papers opened and what was used

| Paper (opened) | statement | used for |
|---|---|---|
| Z.-W. Sun, Super congruences and Euler numbers, Sci. China Math. 54 (2011) 2509-2535, arXiv:1001.4453 (bibitem SunEul) | Thm 1.1: (1.2) sum_{k<=h} C(2k,k)/k == (-1)^{(p+1)/2}(8/3)pE_{p-3} mod p^2; (1.3) sum_{k<=h} 1/(k^2C(2k,k)) == (-1)^{(p-1)/2}(4/3)E_{p-3}; (1.4) sum_{k<=h} 4^k/(k^2C(2k,k)) == (-1)^{(p-1)/2}4E_{p-3} mod p. Conjecture 5.1(ii) lists the lower half at 1/16, the full sums at -1/8, 1/256, 1/4096, the lower half at -1/512; the full Row-3 sum is NOT in the list | all three pieces of (a) and the full sum of (b) |
| Z.-W. Sun, A new series for pi^3 and related congruences, Internat. J. Math. 26 (2015) 1550055, arXiv:1009.5375 (bibitem Tau10) | Thm 1.4 (1.13), (1.14); proof of (1.14) = (1.13) + (1.15) (full sum mod p^4 from the Andersen identity t_n = t'_n, Lemma 4.5) + Lemma 2.1 of [Su3] | the model ("Sun's mechanism") |
| J. Guillera, W. Zudilin, "Divergent" Ramanujan-type supercongruences, Proc. AMS 140 (2012) 765-777, arXiv:1004.4337 (bibitem GZdiv; journal ref as cited by Guo, arXiv:1802.01260 and 2004.10526) | WZ pairs for (10) [(3n+1)(1/2)_n^3 4^n/n!^3 == p mod p^3] and (12) [(-8) version mod p^3]; G(n,k) for (10) = -(1/2)_n(1/2+k)_{n-1}^2 4^n/(n-1)!^3 (normalization checked) | the pair cut at (p-1)/2 in (a) |
| G.-S. Mao, T. Zhang, Proof of Sun's conjectures on super congruences and the divisibility of certain binomial sums, Ramanujan J. 50 (2019) 1-11, arXiv:1511.05553 (new bibitem MaoZhang; journal ref from the references of arXiv:1911.01790 and 2004.10526; DOI not checked) | Thm 1.2: sum_{k<=h}(3k+1)C^3/16^k == p + 2(-1/p)p^3E_{p-3} mod p^4 (Sun's Conj 5.1(ii)), proved with the GZ pair cut at (p-1)/2 in both n and k; Lemma 3.3 via Staver's identity; p. 2: Sun's (1.4) (full Row-4 sum) "was solved by Hu and the first author [HM]" | corollary in (a); Staver's identity |
| G.-S. Mao, Proof of two supercongruences by the Wilf-Zeilberger method, arXiv:1911.01790 (new bibitem MaoWZ; the arXiv record gives DOI 10.1016/j.jsc.2021.04.001 = J. Symbolic Comput.; publisher page not opened) | Thm 1.1: sum_{n<=h}(3n+1)C^3/(-8)^n == p(-1/p) + (p^3/4)(2/p)E_{p-3}(1/4) mod p^4 (Sun's (2.18) of "Open conjectures"); WZ pair of Chen-Xie-He; intro quotes Chen-Xie-He: sum_{k<p}(3k+1)C^3/(-8)^k == p(-1/p) + p^3E_{p-3} mod p^4 | lower half in (b); the pair |
| G.-S. Mao, C.-W. Wen, arXiv:1910.00779 (bibitem MaoWen, already in the paper) | sum_{n<p}(6n+1)C^3/256^n == p(-1/p) - p^3E_{p-3} mod p^4 (= full Row 2 law, WZ) | Row 2 full law is NOT new; (U2) follows from Mao-Wen + Long directly |
| G.-S. Mao, Acta Math. Sin. 40 (2024), arXiv:1910.09983 (bibitem MaoActa) | Row 3 lower half mod p^4 | Row 3 full law in (c) |
| V. J. W. Guo, arXiv:1802.01260 and arXiv:2004.10526 | q-analogues; full sum at 1/16 == p mod p^3 only (Cor. 1.2); Wang's (3k-1)(1/2)_k(-1/2)_k^2 4^k/k!^3 == p - 2p^3 is a different sum | references only |
| C. Wang, arXiv:2003.09888 | other sums, no hit | none |

Not opened (cited only through the papers above): Chen, Xie, He, Ramanujan J. 40 (2016) 237-244 (full sum at -1/8);
Hu, Mao, Ramanujan J. 42 (2017) 713-723 (full Row 4 law, per Mao-Zhang); Staver, Norsk Mat. Tidsskr. 29 (1947) 97-103.

## Status of the four rows (full laws mod p^4 without the syntomic argument)

- Row 1: Sun, Illinois J. Math. 2012 (SunVHM).
- Row 2: Mao-Wen (WZ); also prop:halfsplitS2direct(a)+(c) (independent route via z = 4).
- Row 3: prop:halfsplitS2direct(b)+(c), from Mao (lower half at -1/8), Mao Acta (Row 3 lower half), the full sum at -1/8 (CXH, reproved). We found no earlier statement of the full Row 3 law mod p^4.
- Row 4: Hu-Mao (as reported); prop:halfsplitRow4 (task 1).

## Also found

- sum_{k<p}(3k+1)C(2k,k)^3/16^k == p (mod p^4) (= Mao-Zhang + (a)); only mod p^3 found in the literature (Guillera-Zudilin, Guo).
- The z = -8 WZ cut does not work directly: CXH pair has G(h+1,k) of valuation 1 (sum = lower half); GZ pair (12) gives pieces of valuation 2.
