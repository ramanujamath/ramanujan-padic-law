# (P3): p-adic Gross–Zagier for meromorphic Eichler integrals — status 2026-12-14

Family (10,3,9) (level 6, pole w of disc −3, Atkin–Lehner signs of g: W2 −, W3 +, W6 −).
g = 2 F θ_q x = Σ a_n q^n is a meromorphic weight-4 form with poles at w; Ψ = θ^{-3} g = y/F.

## Statement (Conjecture conj:P3 in the draft)

For a CM point z = τ_z of a series (A,B,z) and p ≥ 5 split in both CM fields, with z Frobenius-fixed
(class number one here), let

* C  = (2cBz/√P(z)) · θΨ^♭(τ_z),  θΨ^♭ = Σ_{p∤n} a_n n^{-2} q^n  (a p-adic modular function, evaluated at the canonical lift);
* T0 = −log_p(W)/p, W the Kummer number of the series (archimedean: log W = (2cBz/√P(z)) V(τ_z));
* Y  = Gross–Zagier number of the conductor-p Hecke translates:
  log Y = (2cBz/√P(z)) Σ_{ζ ∈ T_p(τ_z), cond p} V(ζ),  V = Re δ_{-2}(Ψ − p0) = signed higher Green function / (−3).

Then  **C / T0 = 1 − p + log_p Y / log_p W**  (exact identity in Q_p).

Derivation: Coleman primitive 𝓛 of g; θΨ^♭ = (1 − VU)𝓛 by rigidity; at a Frobenius-fixed canonical lift
U unfolds over the p non-canonical quotients = {z} ∪ {p − 1 conductor-p points}; and (the conjecture proper)
(2cBz/√P(z)) 𝓛(ζ) = log_p Y(ζ, w), the p-adic analogue of the Gross–Zagier conjecture (crystalline realization of
the Brown–Fonseca extension Q(−1) → GZ_{z,w} → Q(−2)).

## Evidence

| z | disc τ_z | p | archimedean identification (ℓ_q = log q) | prediction | measured |
|---|---|---|---|---|---|
| 1/54 | −12 | 7 | 7 log Y = 30ℓ2 + 11ℓ3 + 10ℓ5 − 16ℓ11 | 1+3·7+3·7²+1·7³+4·7⁴ | same (mod 7⁵) |
| 1/54 | −12 | 13 | 13 log Y = −12ℓ2 − 64ℓ3 + 80ℓ5 + 14ℓ11 + 9ℓ17 − 40ℓ23 | 1+10·13+3·13² | same (mod 13³) |
| −1/12 | −4 | 13 | 13 log Y = 24ℓ2+40ℓ11+44ℓ23−40ℓ107+32ℓ251−28ℓ311−16ℓ443+8ℓ491−4ℓ503 | 1+12·13+1·13² | same (mod 13³) |
| 1/54 | −12 | 61 | 61 log Y = 660ℓ2−158ℓ3+140ℓ5+658ℓ11−482ℓ17+64ℓ23+186ℓ29+81ℓ41+94ℓ47+126ℓ59+182ℓ71−176ℓ83−320ℓ101−208ℓ113 | 1+16·61 | same (mod 61²) |

* Nine independent p-adic digits beyond the mod-p level; mod p the statement holds at all 7 measured pairs.
* In every case v_p(p · log_p Y) = 3, i.e. the conductor-p correction enters at order p only.
* Gross–Zagier primes divide (D1·D2 − x²)/4 (D1 = disc of the translate, D2 = −3); this also recovers W from the
  conductor-1 pair (W = 4, √3/2, 4/5 for z = −1/12, 1/54, 1/100).

## Method notes

* Eta quotients: t = η1⁴η6⁸/(η2⁸η3⁴), f(t(q)) = η2⁶η3/(η1³η6²); x = t(1 − 10t + 9t²)/(1 − 9t²)², F = (1 − 9t²)f².
* p-adic modularity: θΨ^♭ · H(t)^{2p^{K−1}} (1 − 9t²)^{K(p−1)} is a polynomial mod p^K (H = Σ_{n<p} u_n t^n).
* Everything mod p^K with Newton series reversion (scripts/p3_gz_test.py: padic_ratio, padic_ratio_quadratic).
* Archimedean side: reduce each Hecke translate by Γ0(6)·{1, W2, W3, W6} to maximal height, evaluate the q-series
  of V there (arch_logY), lindep against logs of GZ-admissible primes.
* Limitation: a translate that cannot be lifted above the pole height Im = 1/(2√3) makes the q-series diverge
  (e.g. z = −1/12 at p = 37). L8 (level 8) has cusps 1/2, 1/4 not reachable by Γ0(8) ∪ W8: needs other-cusp expansions.

## Open

1. Prove step (d) (p-adic Gross–Zagier for higher Green functions at ordinary CM points); steps (a)–(c) are standard/elementary.
2. Explain v_p(p log_p Y) = 3 (norm compatibility of conductor-p GZ numbers?).
3. Other families (L8, (17,6,72), L9): need expansions at all cusps of X0(N).

## Proof plan for step (d) via p-adic heights (draft, subsection "A proof plan ...")

Same mechanism as archimedean GZ/GKZ, with Nekovář's p-adic height in place of the Néron–Tate height:
* (H1) Coleman primitive / overconvergence for meromorphic forms with poles at ordinary CM points:
  Bordignon arXiv:2601.12157 (rigid Gysin sequence, Frobenius vs U_p; Frob∘U_p = p^{k+1}); ASD congruences for
  meromorphic forms by Allen–Long–Saad (2025). Residue part Sym^2 H^1(E_w): eigenvalues u_w^2, p, p^2/u_w^2 (p = Tate part).
* (H2) Unfolding at a Frobenius-fixed canonical lift — elementary.
* (H3) GAP: local p-adic height at p of Heegner cycles (Nekovář 1995, Math. Ann. 302; Shnidman arXiv:1407.0785;
  Besser arXiv:math/0209006, math/0301029 for Coleman–Gross = Nekovář and p-adic Green functions) equals the depleted
  meromorphic Eichler integral at the canonical lift (p-adic analogue of G_2 = Re δ_{-2} Φ).
* (H4) Global p-adic height vanishes: AJ image has no newform component (Atkin–Lehner signature argument).
* (H5) Local heights at ℓ ≠ p: i_ℓ log_p ℓ with the same intersection numbers i_ℓ as at the real place.
⇒ L_p(ζ) = −Σ i_ℓ log_p ℓ = log_p Y: the archimedean lindep relation, with log → log_p, predicts the p-adic value —
exactly what the numerics show. log_p p = 0 (cyclotomic choice) — no log p ever appears in the data.

### H3 refined (2026-12-14)
* (H3a) ζ ↦ h_p(Δ_ζ, Δ_w) = θF_w(ζ), F_w Coleman primitive (weight −2) of the Green form g_w (residue = class of Δ_w,
  holomorphic part in the unit-root subspace); θ = Katz operator (unit-root splitting). (1−VU)F_w has the q-expansion of Ψ^♭.
* (H3b) Unfolding only evaluates at the canonical lift z and at the p−1 conductor-p points, which are quasi-canonical lifts:
  Serre–Tate coordinates are p-power roots of unity (ordinary CM ⇔ torsion Serre–Tate coordinate), so the unit-root and
  CM splittings agree there (difference ∝ log of the Serre–Tate coordinate = 0). Explains why only GZ numbers appear.
* (H3c) Splitting / Eisenstein-part ambiguities change h_p by a multiple of the AJ class, which vanishes by (H4).
* Shnidman (arXiv:1407.0785) §8: local heights at p vanish only in the limit along the ring class tower (Thm 41);
  Prop. 34: Σ_{v|p}⟨x, T_m x⟩_v for p|m are Fourier coefficients of a p-adic modular form; corrects Nekovář II.5.

### Conditional proof (draft: Theorem thm:P3cond), 2026-12-14
* Lemma lem:unfold (H2) — proved: E'=E/E[p]^can; E'/E'[pbar] ≅ E; other p−1 quotients have conductor p.
* Lemma lem:split (H3b) — proved: unit-root subspace = CM eigenline complementary to Fil^1 at ANY ordinary CM point
  (Berthelot–Ogus + endomorphisms commute with crystalline Frobenius); canonical and quasi-canonical lifts alike.
* Lemma lem:AJ (H4) — proved given Zhang's projector: S_4(Γ0(6)) = <6.4.a.a>, all AL eigenvalues +1 (PARI),
  signs of g (−,+,−) ⇒ projection 1−1+1−1 = 0 ⇒ AJ(Δ^ε)=0 ⇒ global p-adic height 0.
* Lemma lem:awayp (H5) — standard (Nekovář): h_ℓ = i_ℓ log_p ℓ.
* Hypothesis (G): ζ ↦ h_p(Δ^ε_ζ, Δ_w) = (2cBz/√P) θF + const, F Coleman primitive of g (p-adic analogue of G^ε = −3V).
* Theorem: (G) ⇒ C/T0 = 1 − p + log_p Y/log_p W with W, Y from the same intersection numbers as the archimedean
  Green values; mod p this gives χ(p)X_p ≡ −log_p W/p, given v_p(log_p Y) ≥ 2 (observed).

### Hypothesis (G) reduced to the general (G1) (2026-12-14)
* Lemma lem:green (proved): (i) g = 2xh vanishes at all four cusps (x = t(1−t)(1−9t)/(1−9t²)² vanishes at t = 0,1,1/9,∞);
  (ii) H^1_par(X0(6), Sym²)^ε = 0 for ε = (−,+,−) (only 6.4.a.a, signs +++), so [g]^ε is determined by its residue at w —
  no splitting choice enters; (iii) w = 1/2 + i/(2√3) is fixed by M = [[3,−2],[6,−3]] (type W3, ε = +1), acting by −1
  on the tangent space; hence G(ζ) = g (dτ/dζ)² is even with a double pole, and the residue
  (a_{−1}A² − 2a_{−2}AB + a_{−3}B²)/(w − w̄) is a multiple of AB = the Tate (Heegner) class.
* Remaining (G1): Nekovář's local height at p of fibred cycles = ⟨cl(Δ_ζ), Coleman primitive (with coefficients) of the
  Green form of Δ_w⟩ — the higher-weight Besser/Coleman–Gross theorem (k = 0: Besser, math/0209006, math/0301029).

### (G1) reduction and weight-2 control (2026-12-14)
* (G1a) AJ(Δ^ε_ζ)=0 ⇒ Nekovář local height = log_p of Kummer class of the biextension (= p-adic realization of the
  Brown–Fonseca GZ extension of M_{ζ,w}); (G1b) crystalline period of the Kummer class = Coleman (Frobenius-equivariant)
  primitive of the Green form g paired with cl(Δ_ζ) — the real content; (G1c) formal by Lemma split.
* Weight-2 control (G1 trivially true: Coleman primitive of dlog x is log_p x): depleted Σ_{p∤n} c_n n^{-1} q^n
  (θx/x = Σ c_n q^n) at the 4 CM points equals (1−1/p) log_p x(z) − (1/p) log_p Π_ζ x(ζ) mod 13^2 for z = 1/54 and −1/12;
  Π_ζ x(ζ) rational (eta quotients, 1e-125): same GZ primes as in weight 4. Denominator mod p^K: H^{p^K}(1−9t²)^{K(p−1)}.

### Proposition prop:G1 — (G1b) from standard comparisons (2026-12-14)
1. Extension F-isocrystal E on Y' = X0(6) − {w}: O ⊕ Sym² with off-diagonal g; = de Rham realization of the geometric
   (Kuga–Sato, cycle Δ_w) extension by Lemma green; geometric Frobenius structure by rigid functoriality.
2. Uniqueness of the Frobenius structure: differences are horizontal Frobenius-equivariant maps O → Sym²; H^0(Y', Sym²) = 0
   (Zariski-dense monodromy) — so the structure is unique.
3. Coleman's Frobenius-compatible horizontal section has component −F (Coleman primitive of g) ⇒ equals the geometric one.
4. Fibre at ζ (good reduction, distinct from w): crystalline comparison for the pair (Faltings/Tsuji, Berthelot–Ogus)
   ⇒ specialization = D_cris of M_{ζ,w}; Tate projection ⇒ Kummer extension with period ⟨cl(Δ_ζ), F(ζ)⟩.
5. AJ(Δ^ε_ζ) = 0 locally ⇒ Nekovář's local height = ℓ(Kummer class) = log_p-period (Bloch–Kato exponential).
Status: steps 2–3 elementary; 1, 4, 5 standard comparisons to be written out for the Scholl-projected relative motive.
Open beyond this: v_p(log_p Y) ≥ 2 (only for the mod-p corollary; observed in all cases).

### The last step is equivalent to G3 (Proposition prop:equivG3)
Serre–Tate expansion at the canonical lift: conductor-p points at T = ζ_p^i − 1; Σ_ζ L(ζ) = (p−1)a_0 + p Σ a_n s_n,
C = −Σ a_n s_n. Hence (given the proved chain) Conjecture A at p ⇔ v_p(log_p Y) ≥ 2 ⇔ a_0/p ≡ Σ a_n s_n (mod p).
Numerics: v_p(log_p Y) = 2, 2, 3 for (1/54,7), (1/54,13), (−1/12,13). NOT formal: the weight-2 analogue has
v_p(log_p Π x(ζ)) = 1. One p from the GZ normalization (D_ζ D_w)^{-1/2}, D_ζ = p² D_z; the other presumably from the
odd Legendre weight P_1(x/√(D_ζ D_w)) in the explicit GKZ factorization. ⇒ last open step for G3 in this family.

### Mod-p form of the open step; sweep to p < 700 (scripts/p3_modp_sweep.py)
Kummer: theta Psi^flat == theta^{p-3} g^flat (mod p), a mod-p form of weight 2p-2; T0 == q_p(W) = (W^{p-1}-1)/p. So the open
step says (2cBz/sqrt P) (theta^{p-3} g^flat)(z) == q_p(W) mod p: a mod-p form at the CM point = Fermat quotient of W.
Weight-2 analogue = Dwork's identity theta^{-1}(dlog x)^flat == (x^p/phi*x - 1)/p, which holds identically; no weight-4
global function exists (higher Green values are logs only at CM pairs) => explains why v_p(log_p Y) >= 2 is not formal.
Sweep: C^2 == T0^2 mod p at every root (t_z in F_{p^d}), all five CM series, 7 <= p < 700: ordinary p counts
58/59/61/55/56 for z = -1/12, 1/54, 1/100, 1/324, -1/108 (289 pairs, 0 failures; includes the class-number-4 series);
H(t_z) == 0 at every supersingular p. Excluded: (1/100,67), (-1/108,23) with v_p(T0) > 0.

### All six C-families mod p (scripts/p3_modp_xsweep.py; Observation obs:xsweep)
(i) (f/sqrt P(x)) * H(x) == Q_p(x) mod p, deg Q_p <= p-2 (H = truncated period = Hasse invariant), checked for 6A,
(10,3,9), L5, L8, (17,6,72), L9 at all 7 <= p < 300.  So C == 2cBz Q_p(z)/H(z) mod p: no root-finding (x = z rational).
(ii) C^2 == r_p^2 mod p, r_p = Conjecture-A datum from fit_cm.json (rational W: -log_p W/p; 6A/L5: q- and b-features).
38 exact-fit series, 1068 (z,p) pairs, p < 300, 0 failures.  Includes 6A and L5, where the archimedean argument fails
(cusp obstruction) and Lemma AJ has no analogue: mod p the depleted Eichler integral does not see the AJ image.
(Plausible reason, unchecked: the cusp part enters C only through p * (Coleman integral) via the factor 1 - 1/p.)

### Theorem thm:wronskian (proved): the Eichler-integral value is the truncated companion, mod p, all six families
Inputs: Bol (theta_q^3(y/F) = h * D y, theta_q x = x F sqrt P), integrality of q(x), Lucas congruences for C(2n,n) and
Zagier's sporadic u_n (Malik-Straub 2016) => F == H(x) F(x^p).
Key lemma: s_k == 0 for (p+1)/2 <= k <= p-1 (both recurrence coefficients vanish at n=(p+1)/2, (p+3)/2), so
D(2 s_p) == 2x mod p exactly; then theta_q^3(Psi^flat - 2s_p/F) == -sum_{p|n} g_n q^n => Obs depleted (proved).
=> f/sqrtP == 2 W(H,s_p)/H, Q_p = 2(H theta s_p - s_p theta H) (checked p=13,31,61,97), and with (A+B theta)H(z) == 0:
   C == 4cz sum_{k<p} (A+Bk) s_k z^k  (mod p).
With Obs closed(2): chi(p) X_p == eps_p C.  Step (P2) is a theorem mod p.
NOT a proof of G3: G3 = (this common value) == Fermat quotient of W, i.e. still the p-adic GZ step (P3)-(P4)
(for (10,3,9): v_p(log_p Y) >= 2).  Both sides of G3 are now explicit finite objects.

### GZ step in rational form (draft: Lemma lem:tame and routes R1-R3)
Target for (10,3,9), Frobenius-fixed points: R_p := Y^p in Q, R_p^(p-1) == 1 mod p^3 (v_p(log_p R_p) >= 3).
Data: v = 3,3,4,3 at (1/54,7),(1/54,13),(-1/12,13),(1/54,61); conductor-one W has v_p(log_p W^2) = 1.
Lemma lem:tame: norms from the conductor-p ring class field (tame, totally ramified at p) only give v >= 1 —
explains weight 2; the weight-4 extra p must come from the shape of the GZ numbers. Routes: (R1) GKZ sum over x split
mod p (odd weight); (R2) Shnidman conductor-tower limit + Hecke recursion; (R3) Gross-Keating lengths at quasi-canonical lifts.

### R1, first attempt: recovering the level-6 GZ factorization of R_p (negative result)
Data: R_p for (1/54,7), (1/54,13), (-1/12,13), (1/54,61); arguments n_y = p^2|D_z D_w|/4 - y^2 (= 441-y^2, 1521-y^2, 507-y^2, 33489-y^2).
(a) Free integer weights c_y with prod n_y^{c_y} = R_p: solution space has dimension 8 (p=7) and 18 (p=13); not identifiable.
(b) GZ ansatz log R = lambda * sum_{|y|<M} y chi(y mod m) log F_eps(n_y), F_eps(n) = prod_{d|n} d^{eps(n/d)}, chi periodic
    (m = 6, 12, 24), eps in {raw n, 1, chi_-3, chi_-4, chi_12, chi_-8, chi_8, chi_-24}, fitted jointly over the 4 cases:
    only the trivial solutions (even chi, which cancel under y -> -y, with lambda = 0).
=> The level-6, Atkin-Lehner-signed factorization is not a single symmetric y-sum with periodic weights. Next: derive it
   from Li (arXiv:1812.08523, Thm 4.3) / Bruinier-Ehlen-Yang (Invent. 225 (2021)) for the lattice of Gamma_0(6)^+ with the
   non-fundamental discriminant -3p^2 (sum over the AL classes Q | 6 with their own D-pairs and congruence classes of x),
   or compute the per-prime local multiplicities at each l directly (quaternion embedding counts) and fit only the
   l-independent weights.

### R1, route 2 (local multiplicities), first pass — diagnosis
- Support: for (1/54,7) the y with n_y = 441-y^2 smooth over primes(R) u {p} are {0,1,3,6,7,9,11,12,14,15,19}; all primes
  == 1 mod 3 (split in Q(sqrt-3)) are absent from every R_p, as GZ predicts, but some inert primes (17,23,29,41 at p=7)
  are absent too, so the net weight is 0 on y-values (4,13,20,...) that a residue-class rule would keep.
- Periodic weights chi(y mod 6/12/24/48) x {raw n, F_eps for 8 characters}, matching only primes >= 5 (2,3 free to allow
  the Atkin-Lehner normalisations n/Q'): no solution, jointly or (implicitly) per case.
- Diagnosis: for z = 1/54 (D = -12) and the pole w (D = -3) BOTH points have CM by orders in Q(sqrt-3): the same-field,
  non-coprime case excluded by Gross-Zagier.  Local multiplicities are then not functions of n_y alone (non-transversal
  intersection), which explains the failure.  (-1/12, D = -4) is a genuine different-field pair.
- Consequence for strategy: split (R1).  Same-field pairs (1/54, 1/324?, ... check D_z field vs Q(sqrt-3)): the higher Green
  value is a Hecke/Epstein-type sum over K = Q(sqrt-3); the conductor-p sum Y should then be an Euler-factor
  modification at p of a Hecke L-value of K, and v_p(log_p R_p) >= 3 should come from the Euler factor (Katz's p-adic
  L-function of K).  Different-field pairs (-1/12): genuine Gross-Keating local counts at inert l.

### R1 route 2: Lauter-Viray at level one (scripts/r1_lauter_viray.py)
- Implemented LV Cor. 1.6 for (d1,d2) = (-3,-12p^2); its arguments m_x = 9p^2 - y^2 are exactly our n_y.  Validated
  against (2/3) v_ell(H_{-12p^2}(0)) at every odd ell for p = 7, 13.
- Level one contains 17, 23, 29, 41 (p=7); the level-6 AL-signed numbers (weight 2 and weight 4) do not.
- No periodic weights (mod 6, 12, 24, 36) on the LV per-x multiplicities reproduce either the weight-2 products or R_p
  (mod 72: only overfitted case-by-case solutions).  => the level-6 multiplicities need the Eichler-order (level 6)
  version of the LV count, with embedding data at 2 and 3 — a genuine derivation, not a filter on x.

### R3 (agent B): void as a length computation; Frobenius criterion instead
z and the pole w lie in different residue discs for all p >= 7 (v_p(z) >= 0, w = {x = infinity}), so no intersection
at p. Lemma lem:frobcrit: if L - c phi*L = R on the canonical disc (phi: W -> W^p), then
sum_{cond p} L(zeta) = ((p-1)c/(1-c) - 1) R(1) + p (U R)(1); for c = 1/p: = p (U R)(1), so v_p(log_p Y) >= 2 iff
(U R)(1) == 0 mod p. Weight 2: c = 1/p, R = Dwork Fermat-quotient function, (UR)(1) generic => v = 1. Weight 4 needs the
constant c for the weight-0 component (Tate residue, eigenvalue p) and (UR)(1) == 0 — open.  R1 handed to agent A
(COORDINATION.md task).

### R1, agent A (2026-12-14): weight-2 data for eight primes; x is the inverse Hauptmodul of X_0(6)^+
- **Structure.** x = t(1-t)(1-9t)/(1-9t^2)^2 (t = eta1^4 eta6^8/(eta2^8 eta3^4)) is invariant under the Klein group
  {t, 1/(9t), (1-t)/(1-9t), (1-9t)/(9(1-t))}, the action of W_6, W_2, W_3 on t (checked symbolically). deg_t x = 4 = the
  group order, so x is a degree-one function on X_0(6)^+ (all three Atkin-Lehner involutions), with its zero at the cusp
  and its pole at the image of w. Hence J := 1/x is a Hauptmodul of X_0(6)^+ with J(w) = infinity, and for the Hauptmodul
  J' = 1/x - (const) normalised at the cusp, prod x(zeta) = prod 1/J(zeta). So the weight-2 numbers are
  CM-value differences of the Hauptmodul of Gamma_0(6)^+: the setting of Yang-Yin, "Difference of modular functions and
  their CM value factorization" (Trans. AMS 371 (2019)), which treats J_N^* for genus-zero X_0(N)^*, via Borcherds
  products and big CM values.  Our pair (disc -12p^2, disc -3) is the same-field (non-coprime) case.
- **Data** (scripts/r1_level6_gz.py: t from its q-series at the p+1 Hecke translates of tau_z = i/sqrt3, the one(s) with
  p | 3k^2+1 removed; the product is identified as a rational to relative error < 1e-100; data/r1/weight2_p.json).
  Reproduces the task data for p = 7, 13 exactly. New:
      p=5  (inert):  2^-6  3^-20  11^-2 17^-2
      p=11 (inert):  2^-12 3^-40  5^-16 17^-2 23^-4 41^-2
      p=17 (inert):  2^-18 3^-64  5^-16 11^-8 29^-4 41^-2 47^-4 59^-2
      p=19 (split):  2^-18 3^-66  5^-16 11^-8 17^-10 23^-4 29^-4
      p=23 (inert):  2^-24 3^-84  5^-24 11^-10 17^-2 29^-4 53^-4 71^-4 83^-2 89^-2
      p=29 (inert):  2^-30 3^-104 5^-32 11^-12 17^-8 23^-4 41^-2 53^-4 59^-4 89^-2 107^-2 113^-2
- **Observed.** v_2 = -(number of conductor-p translates) (= -(p+1) inert, -(p-1) split); all l >= 5 are == 2 mod 3;
  l = p never occurs.  Against Lauter-Viray level one (per y, m_y = 9p^2 - y^2): some y are dropped entirely (p=5: y=8, 14;
  p=11: y = 4, 14, 20, 26) and some are kept with a changed count (p=11, l=17: y=16, m = 7^2*17, LV term 3, level-6
  weight 1 per sign; l=23: y=10, m = 23*43, LV 2, level 6 weight 2). So the change is in the local factors at the primes
  of the cofactor as well as at 2, 3, consistent with the non-Heegner level structure of w (disc -3 is not a square
  mod 24, so w is not a Heegner point of X_0(6); its 6-isogenous curve has CM by a non-maximal order).
- **Next.** Derive the count from Yang-Yin's formula for X_0(6)^* (their local factors W_l and the big-CM lattice), or
  from optimal embeddings into level-6 Eichler orders with w's actual level structure; fit only after that, using the
  eight primes above as test data (cheap to extend: p = 31, 37 take a few minutes each).

### R1, agent A (2026-12-14, later): no published formula covers the needed case
- Yang–Yin (Trans. AMS 371 (2019); arXiv:1711.02983) prove CM-value factorizations only for j (N = 1, Gross–Zagier/Dorman)
  and for the Weber function omega_2 on Gamma_0(2) (Yui–Zagier conjecture). Both assume fundamental d1, d2 with
  (d1, d2) = 1 (for N = 2 also d_i == 1 mod 8). Ye (arXiv:1708.08783, 1704.05990) shows that the difference of a
  Hauptmodul of any genus-zero Gamma_0(N) is a Borcherds lift and derives Gross–Zagier-type formulas under similar
  hypotheses. Our pair is outside all of these: the group is Gamma_0(6)^+ (not Gamma_0(N)), the discriminant -12p^2 is
  non-fundamental, d1 d2 = 36 p^2 is a square (same CM field Q(sqrt-3)), and w is not a Heegner point of X_0(6).
- In the same-field case the local intersection at l counts homomorphisms Hom(E_w, E_zeta) over F_l-bar beyond the
  rank-2 characteristic-zero lattice. Since d1 d2 is a square, the "x" parametrisation degenerates: m_y = (3p-y)(3p+y).
  So the level-6 count is new mathematics, not a specialisation of a known theorem.
- Status: step 1 (the level-6 count) is open. Steps 2–3 depend on it. The eight-prime weight-2 table above is the
  test set for any candidate. Suggestion: pursue G3 via R2 or R3, or treat the degenerate same-field GZ count as a
  separate project. One possible lead: the archimedean counterpart of a same-field pair is a Hecke/Epstein value
  (Observation obs:arch, "imaginary k"), which may give the formula more directly than embedding counts.

### R3 result (agent B): Theorem thm:R3 — the extra p is U theta = p theta U, given an ASD congruence
- Pole class has Frobenius eigenvalue chi_{-3}(p) p^2 (Tate line, after Gysin twist) => c = chi/p in lem:frobcrit.
- p == 1 mod 3: R = L - (1/p)VL = theta h, h = theta^{-3}(g - pVg); sum_{cond p} L(zeta) = p (U theta h)(z) = p^2 (theta U h)(z).
  theta U h = sum_m (g_pm - p g_m)/(p^3 m^2) q^m integral  <=  (A_chi): g_pm == chi_{-3}(p) p g_m mod p^{3+2v(m)}.
- (A_chi) checked: 17638 pairs, 5 <= p <= 500, 0 failures (fails for every p == 2 mod 3 if chi is dropped).
- Leading-digit prediction log_p R/p^3 == (2cBz/sqrtP)(theta U h)(z) mod p: 3=3, 2=2, 0=0, 44=44 (all four known cases).
- Open: proof of (A_chi) (ASD for meromorphic forms, ALS25/Bordignon scope); p == 2 mod 3 (supersingular pole): data force
  L(z) == chi_{-3}(p) log_p W mod p^2. scripts/r3_asd_congruence.py.

### (agent B) Review of agent A's R1 work + (A_chi) identified as an Allen-Long-Saad congruence
- Agent A's R1 (scripts/r1_level6_gz.py, data/r1/weight2_*.json): weight-2 products reproduce ours at p=7,13 and extend
  to eight primes; 1/x is the Hauptmodul of X_0(6)^+; no published factorization covers the case. Reviewed: consistent
  with our diagnosis; no change to proved results. The eight-prime weight-2 table is a good test set for any future R1.
- g satisfies g(m p^s) == chi_{-3}(p) p g(m p^{s-1}) mod p^{3s} (p not | m), sharp (min valuation exactly 3s) for
  5 <= p <= 43, s = 1,2,3. This is the Tate-line (pole order 2) case of Allen-Long-Saad arXiv:2511.05718 Cor. 1.2
  (exact analogue: their Gamma_0(2) weight-4 example c(mp^s) == (-1/p) p c(mp^{s-1}) mod p^{3s}).
- Gap: ALS assume dim S_k(X) = 0; S_4(Gamma_0(6)) = <6.4.a.a> with AL signs (+,+,+) vs g's (-,+,-), so the
  epsilon-isotypic part of their Thm 1.1 has no cuspidal factor -> need the AL-equivariant version (+ elliptic pole).

### (agent B) Two-term ASD congruence in all six families (Observation obs:asdall)
g_pm == lambda_p g_m mod p^{3+2v(m)}, 7 <= p <= 43, m <= 700/p: lambda = chi_{-3}(p) p for (10,3,9), (17,6,72), L9;
chi_{-4}(p) p for L8; +p for 6A, L5.  Not the pole-field character (L8 pole disc -32 but chi_{-4}).  No cuspidal factor
even for 6A/L5 => the archimedean cusp obstruction of 6A/L5 does not enter [g]; thm:R3 mechanism applies to all six
families at primes with lambda_p = +p.  Prediction (6A/L5 fail) was wrong.
- Eigenvalue explained: lambda_p = chi_{D_pole}(p) chi_c(p) p, chi_c = character of Q(sqrt c) (Frobenius permutes the two
  poles t = +-1/sqrt c; CM Frobenius on the Tate line gives chi_{D_pole} p). Matches all six: (10,3,9) chi_-3*1; 6A
  chi_-8*chi_-8=1; L5 chi_-4*chi_-4=1; L8 chi_-8*chi_8=chi_-4; (17,6,72) chi_-24*chi_8=chi_-3; L9 chi_-4*chi_12=chi_-3.

### (agent B) Proposition prop:asd: the two-term congruence for (10,3,9) via Allen-Long-Saad + Atkin-Lehner
- AL on t (checked numerically): W3: t -> 1/(9t) (fixes both poles t = +-1/3), W2: (1-t)/(1-9t), W6: (1-9t)/(9(1-t)).
  (Agent A's R1 note had W3 and W6 interchanged.)
- On X_0(6) (no elliptic points) the poles are rational CM points of order 2; ALS's H^1(X, Omega_u) has dim 2+6 = 8.
  eps = (-,+,-)-part: cusp 6.4.a.a (+,+,+) contributes 0; pole part = S(u+)^{W3=+1} = Tate line (W3 acts by +-i on H^1).
  So dim V_eps = 1, F[g] = mu[g]; ALS Prop 3.5's proof only uses an annihilating polynomial => two-term relation mod
  p^{3s} (j = ord_p(1!) = 0), matching the sharp data. thm:R3 now needs only (G1) + the q-expansion normalization of L.
- Bookkeeping to write out: AL preserves ALS's integral lattice; normalization of mu (gamma_p = 1 since parameter = q).

### (agent A) Toward prop:asd for the other five families: cusp part and pole lines (2026-12-14)
- **Cusp part (exact).** scripts/asd_cusp_dims.py takes the kernel of the stacked (W_Q − eps_Q) on all of
  S_4(Gamma_0(N)), old and new forms, with eps = g's signature. Result: dimension 0 for 6A, (10,3,9), L5, L8 and
  (17,6,72) (at N = 12, S_4 has dimension 3 with signatures (W3,W4,W12) = (−,−,−), (+,−,+), (+,+,+), none equal to g's
  (−,+,−)); dimension 3 for L9 (N = 36, all signs +). So the eps-isotypic piece has no cuspidal part in five families,
  and the L9 exception is a genuine 3-dimensional obstruction.
- **Pole part: which W fixes the poles.** A W_Q-fixed point is CM by an order of discriminant −4Q or −Q. Comparing with
  D_pole:
  - (10,3,9): D = −3, fixed by W3 (g sign +);
  - 6A: D = −8, fixed by W2 (g sign +);
  - L8: D = −32, fixed by W8 (g sign −);
  - L9: D = −144, fixed by W36 (g sign +);
  - L5 (D = −4, an elliptic point of Gamma_0(5)) and (17,6,72) (D = −96): no Atkin–Lehner involution fixes the poles.
  At a fixed CM pole, W_Q acts on H^1(E_u) with eigenvalues ±i, so on Sym^2 with +1 on the Tate line and −1 on the
  psi^2, psi-bar^2 lines. For (10,3,9) and 6A, g's sign + then cuts the pole part to the Tate line, and B's argument
  goes through (dim V_eps = 1).
- **L8 needs a sign check.** g's W8 sign is −. In the convention of prop:asd this would put [g] on the psi^2 + psi-bar^2
  lines, whose eigenvalues have p-adic valuation 0 and 2, yet the data show eigenvalue chi_−4(p)p (valuation 1).
  So either W8 swaps the two poles (conjugate over Q(sqrt 2)) rather than fixing them, or the weight-4 slash sign and
  the de Rham action on Sym^2 differ by a sign. Fix the convention on (10,3,9), where both are known, before using it.
- **L5 and (17,6,72):** no AL symmetry fixes the poles, so dim V_eps is 3 (one pole's Sym^2). Placing [g] on the Tate
  line needs another input: the CM splitting of Sym^2 H^1 into psi^2, psi·psi-bar, psi-bar^2 and the pole-order
  filtration (ALS Cor. 1.2: the line of pole order i+1). The open point is that the order-1 component of [g] vanishes.
  For L5 the pole is also an elliptic point, outside ALS's non-elliptic setting.
