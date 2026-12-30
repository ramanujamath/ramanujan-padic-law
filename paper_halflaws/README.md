# paper_halflaws: draft of a short paper on the half laws

**Status: draft for the author to decide on.** Nothing here is submitted. No file in `manuscript/` was changed.
Written by wave-7 task 4 (brief `notes/handoff_2026-12-30h_4_halflaws_note.md`) from the half-split block of
`manuscript/journal/sec/digits.tex` (lem:halftop ... tab:halfsplitL1) and the literature notes
`notes/literature/prior_results_36.md`, `notes/main_intro_prior_results_draft.md`.

Files: `halflaws.tex` (source), `halflaws.pdf` (23 pages, latexmk, 0 errors, 0 undefined references), `check_statements.py` and its output
`check_statements.txt` (exact checks of every displayed statement of Theorems A, B and the main lemmas at all primes
5 <= p < 200: 44 primes, 0 failures).

## What is proved in the draft (theorem/proposition/lemma environments, full proofs)

- Lemma 3.1 (valuations; top of the upper half = p^3 x truncated upside-down series), Lemma 3.2 (middle range =
  truncated Clausen square).
- Lemma 4.1 (reflection z <-> 1/z for s = 2), Prop. 4.3 (partner points z = 4 via Guillera-Zudilin's pair cut at
  (p-1)/2; z = -8 via the Chen-Xie-He pair and Mao), Theorem 4.4 ((U1)-(U4)).
- Theorem A (Section 5): half laws and full laws of Rows 1-4 mod p^4 from elementary inputs, **without [Jha]**.
  None of these congruences is new (full laws: Sun; Mao-Wen; Mao, Acta Math. Sin. 40 (2024) Thm 1.5 for Row 3;
  Hu-Mao); the draft says so and presents the partner-point proofs and the location of the terms as the content;
  Prop. 5.2 + Lemma 5.3 (exact formula for the Row 4 lower half; mod p^6).
- Theorem 6.1 (Row 11 half laws; upper half via Mao-Wen's full law).
- Section 7, Row 12: Prop. 7.1 (P_2 = 0 via Guo-Zudilin), Lemma 7.2 (new terminating WZ pair), Prop. 7.3 (p^2 digit
  from the pair alone), Lemma 7.4 (finite dilogarithms over Q(sqrt-3), with the proof of the two-variable congruence
  written out), Theorem 7.5 (p^4 half laws; lower half without [Jha]; upper half uses [Jha]).

## What is conjectured (Section 8 only)

Conjecture 8.1 (L-value in the upper half, Rows 5-25 with a law in the natural basis, and level one), Conjecture 8.2
(positive-z rows need quadratic-field logarithms and dilogarithms), Tables 2-3 (fitted), Remark 8.3 (usual shape
fails outside Rows 1-4, 12; middle/top carry no law separately). Section 9 (archimedean side) contains two numerical
expansions, labelled as such.

## Open TODOs for the author

1. **Row 3 is not new** (wave-7 task 1, audit4): its full law is Mao's Theorem 1.5 [MaoActa]; the corollary
   sum_{k<p}(3k+1)C(2k,k)^3/16^k == p mod p^4 is Sun's conjecture, credited by Sun to Hu's thesis. The draft now
   says this (abstract, intro after Theorem A, Remark 5.1(2), Table 1) and claims only a second elementary proof.
2. **Row 12 novelty** (mod p^4 half laws): not found in the literature read; TODO comment in the intro.
3. **Theorem 7.5 is computer-assisted**: (i)-(iii) rest on exact linear certificates over Q(sqrt-3) (listed in
   `data/anomalous/outside/halfsplit_row12_p3.txt`), and the closed forms of P_2..P_5 in its proof are derived and
   checked in `scripts/halfsplit_row12_p3.py` but only P_1 and Psi are displayed. For a journal version, write out
   the derivations or move Row 12's p^3 digit to a separate note.
4. **AI disclosure**: copied from main.tex except the model version, which is left out (TODO comment in the source);
   add it back if wanted.
5. Hu-Mao (Ramanujan J. 42 (2017)) was never opened by any agent; it is cited after Mao-Zhang and Li-Wang, and the
   bibliography entry says so.
6. Decide whether the short paper should depend on [Jha] at all: only Theorem 7.5's upper half and the framing of
   Section 8 use it; Rows 1-4 and 11 do not.
