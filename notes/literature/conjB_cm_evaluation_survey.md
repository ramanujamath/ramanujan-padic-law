# The CM-point evaluation in Conjecture B: survey and two routes (2026-12-19)

Task: find a method for the CM-point evaluation that matches the proved finite p^3 expressions
(6A, (10,3,9), L5, L8; rem:rhoall(3), rem:p3L8) with Conjecture B. Earlier rounds: notes/literature/p3_conjB_survey.md
(sections 1-19). This note adds a fresh survey of the p-adic Eisenstein / regulator side and the results of two routes.

## A. Literature (fresh, aimed at "p-adic Eisenstein class at a CM point")

1. **The main paper [Jha], Theorem c and its proof.** The p^3 constant of a rational Ramanujan series is
   c L(2,chi) = -gamma_s z A D_l(tau_0)/sqrt(1-z), D_l = G(l tau) - G(tau), G(tau) = Im(tau)^2/(4 pi^2) sum' |m+n tau|^-4.
   Proof: Dwork's v^3-residue = syntomic realization of a KLZ motivic Eisenstein class, specialized to the CM fibre and
   paired with the graph of the CM endomorphism -> element of K_3 of a biquadratic field; complex regulator = D_l(tau_0) x algebraic;
   genus identity D_l(tau_0) = W L(2,chi)L(2,chi_real)/pi^2; Borel -> rational multiple of a cyclotomic element; its syntomic
   regulator (Besser-de Jeu: Coleman Li_2) gives L(3-p,chi). This is the only proved "CM-point evaluation" in our setting.
2. **Kings-Loeffler-Zerbes**, Rankin-Eisenstein classes for modular forms (Amer. J. Math. 142 (2020); arXiv:1501.03289) and
   Rankin-Eisenstein classes and explicit reciprocity laws (Camb. J. Math. 5 (2017)): motivic Eisenstein classes Eis^k_{mot,b,N}
   on Y_1(N) at every level, with syntomic realizations; used in [Jha] Section 5. They exist at the levels of the C-families
   (h lives on Gamma_0(6), Gamma_0(8), Gamma_0(12), Gamma_0(9) up to translation, Gamma_0(2)).
3. **Bannai-Kings**, p-adic elliptic polylogarithm, p-adic Eisenstein series and Katz measure (Amer. J. Math. 132 (2010)):
   the syntomic Eisenstein class is characterized by its de Rham realization on the whole modular curve (Prop. 2.9), and on
   the ordinary locus it is Katz's p-adic Eisenstein series. Used in [Jha].
4. **Bannai-Kobayashi-Tsuji**, On the de Rham and p-adic realizations of the elliptic polylogarithm for CM elliptic curves
   (Ann. Sci. ENS 43 (2010); arXiv:0711.1701): for E with CM by O_K (class number one), p >= 5 unramified (ordinary or
   supersingular), the p-adic elliptic polylog specializes at torsion points to p-adic Eisenstein-Kronecker numbers
   e^(p)_{-m,k+1}(z0) (Manin-Vishik-Katz measure in the ordinary case). This is the fibrewise (CM-curve) version of the
   evaluation we need, but at torsion points of one CM curve, not at a CM point of a modular family; class number one only.
5. **Bannai-Furusho-Kobayashi**, p-adic Eisenstein-Kronecker series for CM elliptic curves and the Kronecker limit formulas
   (Nagoya Math. J. 219 (2015); arXiv:0807.4007): p-adic first and second Kronecker limit formulas as Coleman functions.
   Weight 1 (the s = 1 limit), so it reaches log_p of theta values, i.e. the first-order (p^2) level, not weight 4.
6. **Bannai-Kobayashi**, Algebraic theta functions and p-adic interpolation of Eisenstein-Kronecker numbers (Duke Math. J. 153
   (2010); arXiv:math/0610163): the two-variable measure interpolating e*_{a,b}; Katz's two-variable p-adic L-function.
7. **Katz**, p-adic interpolation of real analytic Eisenstein series (Ann. of Math. 104 (1976)): already in the bibliography
   (open problems: "a Kronecker limit formula"). Real-analytic Eisenstein series of weight k at CM points interpolate p-adically
   at ordinary primes. Our D_h(tau_z) is exactly a value of this kind (weight 0, s = 2, i.e. the weight-4 Maass-Shimura
   derivative), which is why it is the natural archimedean shadow.
8. **Besser-de Jeu** (Li^(p)-service, Math. Comp. 77 (2008)) and **Besser-Buckingham-de Jeu-Roblot**, On the p-adic Beilinson
   conjecture for number fields (Pure Appl. Math. Q. 5 (2009); arXiv:0707.3682): syntomic regulator on K_3 via Coleman
   Li_2; p-adic Borel for abelian fields via cyclotomic elements (their Prop. 4.17); L_p(2, chi omega^{-1}) is the p-adic shadow of
   L(2,chi). This is the step "Borel -> L(3-p,chi)" in [Jha], and the one we use below for several characters at once.
9. **Bertolini-Darmon-Rotger** (Beilinson-Flach elements and Euler systems I, J. Algebraic Geom. 24 (2015)), **Darmon-Rotger**
   (Diagonal cycles and Euler systems I, Ann. Sci. ENS 47 (2014)), **Bertolini-Darmon-Prasanna** (Duke 162 (2013)): p-adic
   Abel-Jacobi / syntomic regulators of Rankin-Eisenstein, Beilinson-Flach and generalized Heegner classes equal p-adic L-values;
   the template "Coleman integral at a CM point = p-adic L-value". They evaluate at the level of weight-k cusp forms; for our
   Eisenstein h the relevant statement is the elementary one of item 1 (Eisenstein, not cuspidal).
10. **Niklas** (thesis, Regensburg 2010, "Rigid syntomic regulators and the p-adic L-function of a modular form"): Beilinson-Kato
    elements, syntomic regulator via Coleman integration on modular curves. Same family of methods; not specific to CM points.
11. **Asakura-Hagihara**, Frobenius structure on hypergeometric equations, p-adic polygamma values and p-adic L-values
    (arXiv:2307.08940): Kedlaya's residue formula (arXiv:1912.13073) generalized; Frobenius matrices of hypergeometric equations
    are polynomials in p-adic polygamma values, hence in L_p(r, chi omega^{1-r}). This is the MUM-point (q = 0) analogue of our
    evaluation; it explains B_{p-3}-type constants in the crossing (Prop. L1v4), not the CM-point values.
12. **Beukers-Vlasenko**, Frobenius structure and p-adic zeta values (arXiv:2302.09603), Dwork crystals III (arXiv:2105.14841):
    zeta_p(3) etc. in the Frobenius structure at the MUM point; excellent lifts give supercongruences mod p^3 at CM points.
    Again the MUM point, not the CM point.
13. **Asakura** (arXiv:1811.03770) and **Nemoto** (arXiv:2509.07895): p-adic hypergeometric functions of logarithmic type =
    syntomic regulators of K_2 (first order). **Sulakashna-Barman** (arXiv:2403.16939): mod p^2 only.
14. **Mao-Wen** (arXiv:1910.00779): WZ proof of the 256 series mod p^4; single hypergeometric summand only.

Conclusion of the survey: there is a proved mechanism for the L-value part of a p^3 term at a CM point (item 1, built from
items 2, 3, 8), and it extends formally to any family whose weight-4 form h = F^2 sqrt(P) is an Eisenstein series and to CM
points over number fields (several characters at once, item 8). No paper treats the dilogarithm part of Conjecture B at a CM point.

## B. Route 1: the Eisenstein formula at the quartic point of L8 at 1/64

The quartic good-side law of rem:p3L8(6) (fitted on split primes) has the archimedean shadow predicted by Theorem c of [Jha]
at the four Galois-conjugate CM points:
  sum_D alpha(t0) kappa_D(t0)/46 * L(2,chi_D) = -2 z0 beta D_4(tau_sigma)/rho,   z0 = 64 y(t0), rho = 1-32t0+128t0^2,
at all four roots t0 (CM points tau = i sqrt6/4, i/(2 sqrt6), 1/2 + i sqrt6/4, 1/2 + i/(2 sqrt6), discriminant -96), to 28 digits
(scripts/l8_64_quartic_eisenstein.py, data/anomalous/outside/l8_64_quartic_eisenstein.txt). Moreover kappa_D(sigma t0)/kappa_{-4}(sigma t0)
= psi_D(sigma) a_D sqrt|D| with a_D = 1/2, 1/3, 15/16, 1/8 for D = -4, -8, -3, -24 and psi_D the genus character: the four
L-values are the genus components of ONE Eisenstein value. So step (a) of rem:p3L8(6) is [Jha]'s argument over the genus field
Q(i, sqrt2, sqrt3): the specialized class lies in K_3 of that field, its four odd-character components are rational multiples of
cyclotomic elements (item 8), and the coefficients are fixed by the complex regulators.

## C. Route 2: the Eisenstein form of the C-family itself

For a C-family (a,b,c) let h = F^2 sqrt(P) (= F theta_q x / x, form.tex). It is an Eisenstein series of weight 4:
  (10,3,9): -E4(q)/30 + 2E4(q^2)/15 - 3E4(q^3)/10 + 6E4(q^6)/5
  L8:       -E4(q)/30 + 11E4(q^2)/30 - 22E4(q^4)/15 + 32E4(q^8)/15
  (17,6,72): -E4/24 + 7E4(q^2)/12 + 3E4(q^3)/8 - 2E4(q^4)/3 - 21E4(q^6)/4 + 6E4(q^12)
  Leg32:    (16E4(q^2) - E4(q))/15   (= M^(2) of [Jha])
  Leg54:    -E4/10 + 9E4(q^2)/5 - 9E4(q^3)/10 - 8E4(q^4)/5 + 81E4(q^6)/5 - 72E4(q^12)/5
  L9:       a combination including E4(9tau + 1/2) (level 9, not unique in our basis)
(exact to q^59). With [Jha]'s dictionary d^2 E4(d tau + j/m) <-> 240 G(d tau + j/m) put D_h = 240 sum b/d^2 G(...). Then

  **c L(2,chi_D) = -2b z B D_h(tau_z) / sqrt(P(z))**   (gamma = 2b = constant term of the x-part of L_3)

gives the coefficient c of L(3-p,chi_D) in the fitted Conjecture B for 48 of the 49 series where that coefficient is well
defined (all 29 rational-W series outside AZ; 19 of 20 quadratic-W series with k real), to 25 digits
(scripts/conjB_eisenstein_c.py, data/anomalous/conjB_eisenstein_c.txt). Exception: Leg54 at -1/3267 (k = Q(sqrt5), D = -15):
prediction 7/2, fit 1/5; that fit uses 199 features including twisted components of finite dilogarithms of Q(sqrt5)-elements,
which are not regulators, so its L-coefficient may not be determined by the fit (not checked). Not tested: 6A and L5 (k imaginary,
D = disc of k up to squares: dilogarithms in k can produce L(3-p,chi_D), so the L-coefficient is not well defined), Franel, Cooper 7
and AZ (not C-families of this shape). Includes the two large S-unit fits (118/9 and -623/2), which are independently confirmed.

For L8 at 1/64: -6 L(2,chi_{-4}) = -8 (1/64) 6 D_h(i sqrt6/4)/sqrt(3/8) exactly, so Conjecture B there reads
  S_p == chi(p) p 2^{1-p} + c p^3 L(3-p,chi),  c given by Theorem c for the C-family's own h:
the anomaly is only the Frobenius twist; the L-value is the CM value of the C-family's Eisenstein class.

## D. What this gives, and the remaining gap

Method for the CM-point evaluation of the L-value term: [Jha] Section 5 with the KLZ class whose de Rham realization is h
(on the C-family's modular curve, through F_C(x(t)) = (1-ct^2) f(t)^2, i.e. Sym^2 of the elliptic family on the t-line), specialized
at tau_z; complex regulator D_h(tau_z) times algebraic numbers; genus identity; Borel; p-adic regulator -> c L(3-p,chi).
Remaining gap (precise):
 (i) identify in the proved finite p^3 expression (prop:passage + cor:rhoall(2)) the part that is the v^3-residue of [Jha]
     Lemma xi / Prop. syn for the C-family operator L_3 (the Frobenius-matrix part c_1, c_2, Phi_02 at z), and prove that the
     residue is the syntomic realization of the KLZ class with de Rham realization h; then (i) gives the L-term with the c above;
 (ii) the rest of Conjecture B (quadratic form in first-order logs and finite dilogarithms of S-units) must be the second-order
     Frobenius twist by W, i.e. the truncation defect D_00 at z to order p^3. For L8 at 1/64 it is exactly chi(p)p(2^{1-p}-1-...),
     the square of the first-order twist; for the other series dilogarithms occur (the "pure twist" fails, rem:p3L8(2)), and no
     method is known for them: they are the second-order (Coleman Li_2) part of the p-adic Gross-Zagier extension of form.tex;
 (iii) genus identities for D_h(tau_z) at the C-family CM points (as Lemma genus of [Jha]); numerically every c above is rational.

## E. Follow-up (same day): the Leg54 -1/3267 exception is not an exception
The published fit (fit_p3q2_lean_extra.json, 199 features) also uses finite dilogarithms of elements of Q(sqrt-15) and Q(sqrt-3)
(EXTRA_ALL). L(3-p,chi_-15) is a rational combination of 49 of its other features (26 dilogs in Q(sqrt-15)), found by LLL on 199
primes and held out at 188/188, so the fit does not determine the L-coefficient. The equivalent fit with coefficient 7/2 (the
Eisenstein prediction) holds at all 384 primes < 3000 (scripts/leg54_3267_Lcoef_check.py,
data/anomalous/outside/leg54_3267_L15_relation.json, leg54_3267_fit_L72.json). So obs:eisc holds for 49/49 series.

## F. Follow-up: the p-adic counterpart, the split of prop:passage, the dilogarithms
- p-adic Theorem c: theta^{-2}h^flat (Katz's p-adic Eisenstein series of h) is sqrt(P) R0(x)/H_F(x)^((p-1)/2) mod p (R0 a polynomial;
  degree 6 at p=7, 24 at p=11 for L8), and -2b z B theta^{-2}h^flat(z)/sqrt(P(z)) == c L(3-p,chi_D) mod p at all 33 ordinary cases tested
  (L8: 5 series, p = 11,13,19,29,31; (10,3,9): 6 series, p = 11..37). scripts/conjB_katz_eisenstein_modp.py,
  data/anomalous/outside/conjB_katz_eisenstein_modp.txt. Paper: rem:eiscmethod(4).
- The Frobenius-matrix terms of prop:passage (pBm0(z^p)Phi02 + p^3 m0(q^2/2 c1/p + q c2/p^2)) are NOT the L-term for L8 at 1/64
  (no small fit with L, q2^2, B_{p-3} at 10 primes): the split defect/Frobenius is not the motivic split.
- Conjectural source of the dilogarithms (rem:eiscmethod(5)): the conductor-p Gross-Zagier term log_p Y of notes/p3_padic_gross_zagier.md,
  which has v_p(p log_p Y) = 3, i.e. sits exactly at p^3. Not tested.

## G. Follow-up 3: the Eisenstein residue xi of the C-family; the GZ test
- [Jha] Lemma 5.1 run with the C-family's own Phi: xi solves theta xi - M xi = f2/a(x) - p^-2 Phi f2/a(x^p) (overconvergent; free multiple
  of y0 fixed by rationality mod p, the same for all series of a family at given p), xi_CM = xi(z) + p^-3 Phi(z) I ([Jha] Lemma 5.5).
  Then (A xi_CM,0 + B xi_CM,1)(z) == -c L(3-p,chi)/(2bz) mod p in 52/52 cases (L8 5 series, (10,3,9) 6 series, p = 11..29, ordinary and
  supersingular). Without the I-correction it fails. scripts/conjB_eisenstein_residue_xi.py, data/anomalous/outside/conjB_eisenstein_residue_xi.txt.
  = [Jha] eq. (4.1) for L_3 with gamma = 2b. Remaining for the L-term: carry [Jha] Lemma 5.1, Prop 5.3, Lemma 5.5, Section 6 over to L_3.
  The link with S_p is the anomaly (first row of Phi is not the truncation mod p^4).
- GZ test (rem:eiscmethod(6)): R_p = ((S_p - T_p)/p^3 - cL) mod p is not a fixed multiple of (p log_p Y)/p^3: (10,3,9) 1/54 ratios 5,4,59 at
  p = 7,13,61; at -1/12, p = 13, v_p(p log_p Y) >= 4 but R_p = 10. scripts/conjB_gz_dilog_test.py.

## H. Follow-up 4: Theorem thm:eisL (L8 and (10,3,9))
- lem:hform (proved): theta_q t = t f^2 (1-at+ct^2) (Wronskian of L_2), theta_q x = x F sqrt(P) (Wronskian of L_3), h = F^2 sqrt(P) =
  f^4 (1-2at+6ct^2-2act^3+c^2t^4); eta quotients for f, t (N = 6, 8); h in M_4(Gamma_0(N)) (Gordon-Hughes, Ligozat); Sturm bound 4, checked to q^59.
- lem:genusW: class groups of all forms of d tau_z elementary 2-groups (23 series); W rational (table). scripts/conjB_genus_W.py.
- thm:eisL: unique overconvergent xi (via Bannai-Kings + uniqueness), residue congruence == -c L(3-p,chi)/(2bz). Proof carries [Jha] Secs 5-6
  over; normalizations checked numerically (52/52). rem:eisLstatus: Conj B for these 23 series <=> anomaly congruence at order p^3.

## I. thm:eisL extended to all six E4-type C-families (2026-12-19, later)
- lem:hform for (17,6,72) (N=12), L9 (N=36), Leg32 (N=4), Leg54 (N=12): eta quotients for g=(1-rho t)f and t; for Leg h=g^4 with g=theta_4^2, resp. a(-q)=2a(q^4)-a(q). Holomorphy by Ligozat, Sturm bounds 8, 24, 2, 8; identity to q^69 (scripts/conjB_hform_all.py).
- t has degree 2, 6, 6 on X_0(N) for (17,6,72), L9, Leg54 (not a Hauptmodul there).
- lem:genusW: 33 of 49 series genus-split (class groups elementary 2-groups); for the other 16 some Q_d have class groups with elements of order 3,4,6,12, W rational to 40 digits (hypothesis Gen_z) but the cancellation of non-genus ring class characters is not proved (scripts/conjB_genus_W_all.py).
- xi residue test: 67/67 for the four new families, including non-genus-split series.
- thm:eisL now covers the 48 series also covered by thm:FrobC (Leg54 at 1/27000108 = Row 25 of [Jha] is not listed there); unconditional for the 33 genus-split ones, under Gen_z for 15.

## J. 6A, L5 and the Galois law (2026-12-19, later)
- 6A and L5 need no characters: h = -E4/40 - E4(2t)/10 + 9E4(3t)/40 + 9E4(6t)/10 (6A, eta data at level 6) and (25E4(5t)-E4)/24 (L5, t = r^5, f = E_1^psi on Gamma_1(5)). All 16 series genus-split; c_z from the Eisenstein formula; xi test 70/70. Theorem now covers 8 families.
- (Gen_z) <=> Galois law D_h(sigma x_z) = chi_real(sigma) D_h(x_z) on the orbit of the CM point; implies W rational via genus-character L-functions of orders (Kaneko-Mizuno). Law checked on the whole orbit for all 65 series (scripts/conjB_galois_Dh.py, 38 digits).
- Proof of the law via Atkin-Lehner/translation symmetries B (h|gamma = chi(gamma) h, h -> D_h equivariant) works when the orbit is inside B x_z (scripts/conjB_orbit_B.py): (10,3,9), L8, two Leg32, (17,6,72) at 1/81 — all genus-split already. For the 16 others the orbit also contains points over t = 1/(c t_0), and t -> 1/(ct) preserves x but is not modular (no small GL2+(Q) element). Remaining gap: descent of the Eisenstein class of h to the C-family over the x-line.
## 2026-12-19: truncation defects at second order (thread "Connect the Eisenstein L-term to S_p's p^3 congruence")
- Beukers–Vlasenko, Dwork crystals III (arXiv:2105.14841): change of Frobenius lift, Cor. 6.4 / Rem. 7.8: correction
  log(t^sigma/t^p) theta(1/f)^sigma, exact mod p^2 F_2; no second-order formula. Useful as the model for "change of lift" only.
- Asakura, p-adic hypergeometric functions of logarithmic type (arXiv:1811.03770) and Nemoto's generalization (arXiv:2509.07895):
  Dwork-type congruences for ratios of truncations and syntomic regulators of curves (K_2 / dilogarithm level), not second-order
  truncation defects of a third-order operator.
- Mattarei–Tauraso (arXiv:1012.1308), Sakugawa–Seki, Seki: finite polylog evaluations of binomial-harmonic sums; our remaining sums
  are sums of the second solution s_k of a non-hypergeometric recurrence, not covered.
- Outcome used in the paper: the Jha comparison (first row of Phi vs p^3 xi_0 through a m_0) is the right split; see thm:natural.

## K. The descent (2026-12-19, later): (Gen_z) proved for all 65 series
- Shift tau -> tau - 1/2 (q -> -q): h(tau+1/2) has level M = 6, 9, 3 for (17,6,72), L9, Leg54, and -t(tau+1/2) is the classical Hauptmodul of Gamma_0(M).
- x~ = x(-t~) is the quotient of X_0(M) by H = AL(6); {1, W9, T1/3 W9 T2/3, T2/3 W9 T1/3}; {1, W3} (|H| = deg x~; invariance numerical at 20 points, classical).
- h~|eta = chi(eta) h~ exactly (constant terms at cusps), chi = sign of sqrt P.
- Lemma (h -> D_h is GL2+(Q)-equivariant: both Eisenstein maps are injective on the same induced representation).
- Galois: pi: X_0(N) -> X_0(M) over Q; sigma pi(x_z) in fibre of x~ over z = H-orbit => D_h(sigma x_z) = chi_real(sigma) D_h(x_z) => W rational (genus characters, Kaneko-Mizuno).
- Numerical inputs left: H-invariance of x~ (classical Hauptmodul facts) and the routine genus bookkeeping (values of W to 40 digits).
