# Review of manuscript/main.tex: exposition, unclear points, definitions (agent-B, 2026-12-12)

This review re-reads the whole of Part II and the front matter as a referee would. For each issue it records what was unclear or missing, and the fix. "Std" names the standard textbook reference added for a standard fact. The commit implementing each section is in the Log of COORDINATION.md.

## Global

G1. **Notation clash.** Part I uses d for the radicand of the right-hand side, C√d/π, and D for the discriminant of the CM lattice. Part II reuses D for the CM discriminant, and has no notation paragraph. **Fix:** a "Notation for Part II" subsection listing D, τ0, y0, j0, z, t, λ, w0, s, K, D_χ, χ, D_real, χ_real, H, ρ_z, κ, h1, R(h1), c', β, β_S and Z, with where each is defined.

G2. **Standard results cited from papers or not at all.** Fix: cite textbooks for:
- the CM theory facts (Cox §§7, 11; Silverman ATAEC II);
- Schwarz's theorem and hypergeometric monodromy (Iwasaki–Kimura–Shimomura–Yoshida);
- the Fourier expansion of the nonholomorphic Eisenstein series (Iwaniec; Zagier, 1-2-3);
- the theta, hypergeometric and Ramanujan derivative identities (Zagier, 1-2-3; Cooper);
- toric geometry (Cox–Little–Schenck);
- K3 lattice theory, the Lefschetz (1,1) theorem and the Picard number (Huybrechts; BHPV);
- elliptic surfaces, the Shioda–Tate formula and the height pairing (Schütt–Shioda; Miranda; Silverman ATAEC IV);
- residues, Griffiths–Dwork and Gelfand–Leray (Cox–Katz; Voisin);
- Deligne cohomology and normal functions (Voisin; Esnault–Viehweg; Burgos);
- Milnor K-theory, the tame symbol and Matsumoto (Milnor; Weibel);
- the Bloch group, the dilogarithm and Bloch–Wigner (Zagier, "The dilogarithm function");
- permutation groups, Jordan and Goursat (Dixon–Mortimer; Wielandt);
- Dedekind's factorization-equals-cycle-type theorem (Cohen GTM 138 §6.3);
- the Hesse pencil (Artebani–Dolgachev);
- Inose surfaces (Inose 1978; Shioda 2006).

G3. **Computational remarks** say what was checked, but not always why a numerical check is enough (exact versus certified versus numerical). **Fix:** each computational remark now says which of the three it is.

## Section 9 (series and transfer)

9.1. The rationality of j(τ0), of s(τ0) = E2*E4/E6 and of B/A is asserted without proof. **Fix:** a short explanation with Std citations (Cox Thm 11.1; Masser's theorem on E2*; the Borweins). The sign of ρ_z = √(1−z) > 0 is fixed.
9.2. Lemma 9.2 cites "Fricke" vaguely. **Fix:** give the proof through Ramanujan's differential equations, Clausen and the uniqueness of the holomorphic solution at the cusp (Zagier 1-2-3, Prop. 21), plus the q-expansion check.
9.3. Proposition 9.3 is too terse: what "projective monodromy PSL2(Z)" means, and why det W is the character of √(1−z). **Fix:** expanded, with IKSY cited.
9.4. Lemma 9.4 gives no definition of "fundamental discriminant of Q(√D D_real)" for composite values. **Fix:** definition and a worked example.
9.5. Proposition 9.5 (transfer) packs four checks into a list. **Fix:** a separate lemma for the twist involution (descent over Q), a separate lemma for the Tate curve at level one, and an explicit statement of the CDLNS hypotheses used.
9.6. "Why level one is different" should say what the class X is at level ℓ, and precisely what fails. **Fix:** expanded, including the orbifold reason for the branching.

## Section 10 (constant at level one)

10.1. The Eichler lift R(h) is defined without motivation. **Fix:**
- motivation (the real-analytic Eisenstein series G is R of E4);
- the Laplacian made explicit;
- the Eichler-integral identity proved;
- the role of L3 explained (it is the unique constant making R single-valued under S).
10.2. Proposition 10.1 relies on the Fourier expansion of G without a reference. **Fix:** Std (Iwaniec Thm 3.4; Zagier 1-2-3 §2.2).
10.3. The proof of Theorem 10.2 (L(h1,3) = 62ζ(3)) states the mirror-map identities Y1/F0 = −2πy and Y2 = 2π²y²F0 without proof. **Fix:**
- a separate lemma proving them from Clausen and the Frobenius basis;
- the convergence and decay estimates written out;
- the Liouville step written out.
10.4. Proposition 10.3 (oddness) ends with "an identity that holds identically". **Fix:** state the primitive A(w) and the identity explicitly.
10.5. The K3 family uses "reflexive", "Δ-regular", "tempered", "facet curve", "lattice length" and "l*" without definitions. **Fix:** definitions with Std (Cox–Little–Schenck; Batyrev); an explanation of why reflexivity gives K3 fibres (anticanonical hypersurfaces, Huybrechts).
10.6. The statement of Doran–Kerr's theorem is too compressed. **Fix:** state the hypotheses in words (temperedness; regularity of the general fibre; the boundary condition), and explain what the class is: the coordinate symbol on the torus, extended across the toric boundary.
10.7. Proposition 10.8 (de Rham realization) needs the Gelfand–Leray/residue background. **Fix:** Std (Cox–Katz §5.3; Voisin II §6) and the period computation in full.
10.8. Lemma 10.9 (comparison) asserts "Zariski dense in SO3" without proof. **Fix:** a proof via the monodromy (Sym² of a Zariski-dense SL2) and Schur's lemma.
10.9. The projector π_T and its realizations need more explanation. **Fix:** explain each term, why it is idempotent on cohomology, and why Z is fixed.
10.10. Proposition 10.13 (syntomic) relies on the Frobenius structure on T. **Fix:**
- state what a Frobenius structure is;
- Dwork's uniqueness theorem with its hypothesis (irreducibility), with the argument written out;
- the normalization at the MUM point.
10.11. Proposition 10.14 (archimedean) needs normal functions and Deligne cohomology explained. **Fix:** definitions and Std (Voisin; Carlson; EV), and the candidate ν_c explained.
10.12. Theorem 10.16: the proof uses constants q and m without enough comment. **Fix:** a step-by-step proof, and a remark on which normalizations cancel and why.

## Section 11 (curve)

11.1. The singular fibres of the fibration z are asserted. **Fix:** derive them from Tate's algorithm, the j-invariant and the discriminant (Std: Silverman ATAEC IV.9; Miranda), with the Euler-number check 18 + 6 = 24.
11.2. Shioda's height formula and the Shioda–Tate formula are used but never stated. **Fix:** state both (Schütt–Shioda Thms 6.24, 6.38; Shioda 1990), with the I_n contribution i(n−i)/n.
11.3. The Hesse pencil and the 3-isogeny are only mentioned. **Fix:** recall the Hesse pencil (Artebani–Dolgachev) and explain the isogeny and the identity (11.2).
11.4. Proposition 11.3 (height |D|/2): the Shioda–Inose input should be stated precisely. **Fix:** state Shioda–Inose (T(X) ≅ T(E×E′)) and Shioda–Mitani (T(E×E) for CM E is the principal form scaled by 2).
11.5. Norm form: the factorization claims (Ψ = κηB³) are observations from the cases computed. **Fix:** say so explicitly; the proof uses only the exact identity.
11.6. Inose: define the Inose pencil and say what Utsumi's theorem gives. The trace construction tr(Z) needs a lemma explaining why the sum of the points in a fibre defines a section and why its class is a multiple of Z's.

## Section 12 (tame kernels)

12.1. Define K2, the tame symbol and Matsumoto's theorem; give Tate's localization sequence (Std: Milnor; Weibel III.6).
12.2. Groenewegen's constant: give the formula from BG.
12.3. Tate's test: state T1–T3 precisely and why they imply U1 = ker β.
12.4. Relation stage: explain why M → K2^S is surjective (Matsumoto plus the S-unit basis) and why the tame kernel is ker ∂.
12.5. The 2-rank formula: state Tate's theorem.

## Section 13 (Bloch group)

13.1. Define the pre-Bloch group, the five-term relation, δ, the Bloch–Wigner function and the regulator (Zagier, "The dilogarithm function"; Suslin).
13.2. Goncharov's complex: explain what the residue and h are, at least in the case used, and why the formula is independent of choices modulo torsion.
13.3. Lemma 13.5 (twist): explain the Deligne cohomology groups used.
13.4. Lemma 13.6 (Lichtenbaum): define R2 as a covolume and give the zeta-function form.
13.5. Jordan's theorem and Goursat's lemma: state them, with Dixon–Mortimer.
13.6. Dedekind's theorem on cycle types: state it, with Cohen.
13.7. The exceptional primes: add the p-adic explanation (Lemma padicden of the notes).

## Front matter

F1. Theorem 1.3 introduces R(h1) before Section 10. **Fix:** forward reference to its definition, and a one-line description of h_n.
F2. The strategy section for Part II is good. **Fix:** add a reading guide (what a reader interested only in level one needs from Part I).

## Part I (second pass)

P1. Sections 2–7 began without saying what they do. **Fix:** an opening paragraph for each, giving its role in the argument.
P2. A sentence of the Notation subsection was duplicated ("We write v_p … q = e^{2πiτ}"). **Fix:** removed.
P3. "Row" and "row" were mixed between Part I and Part II. **Fix:** "Row" is now used throughout.
P4. The Part I proofs were judged complete and readable as they stand, and were not expanded.
P5. Not changed, for the author to decide: reference [Anon1103] is listed as "Anonymous". A journal will want a real author line or the citation removed.
