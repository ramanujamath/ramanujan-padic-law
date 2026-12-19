# Literature survey: supercongruences and Coleman integration at supersingular (inert) primes

Written 2026-12-19 for the task "Prove the Leg32/Leg54 p² law at supersingular primes" (claim S in
`notes/COORDINATION.md`). Question: the Coleman chain of the journal paper (thm:legchain, cor:legremain in
`manuscript/journal/sec/digits.tex`) evaluates the Coleman primitive at the CM point τ_z through the canonical
lift, which exists only when τ_z is ordinary, i.e. when p splits in K_z. What does the literature offer when p
is inert in K_z, so that τ_z is supersingular?

"Checked" means the statement below was read in the paper itself (abstract and theorem statements); "not
read" means the item is listed from its title, abstract or from secondary citations only.

## 1. Supercongruences at inert primes: what is proved and how

| Work | What it gives at inert / supersingular p | Method | Status here |
|---|---|---|---|
| Zudilin, *Ramanujan-type supercongruences*, J. Number Theory 129 (2009), arXiv:0805.2788 | p-analogues mod p³ of Ramanujan series, right side (−d/p)·c·p; the Legendre symbol is observed, not explained; suggests overconvergent forms as the source | WZ for some cases, numerics | checked |
| Chisholm, Deines, Long, Nebe, Swisher, *p-adic analogues of Ramanujan type formulas for 1/π*, Mathematics 1 (2013) | mod p²: the truncation is sgn·((1−λ)/p)·p with sgn = −1 exactly when the CM curve is supersingular | Coleman/Katz Frobenius on H¹_dR of the CM curve, formal groups | checked through the restatement in Babei et al. (Thm 2.1 there) |
| Kibelbek, Long, Moss, Sheller, Yuan, *Supercongruences and complex multiplication*, J. Number Theory 164 (2016), arXiv:1210.4489 | ₃F₂(λ)_{(p−1)/2} ≡ ((λ−1)/p)α² mod p², with α = 0 at supersingular p, i.e. ≡ 0 mod p² there | formal groups (Stienstra), Coster–van Hamme; the supersingular case from the ASD congruence for P_{(p−1)/2} upgraded by Clausen | checked |
| Long, Ramakrishna, *Some supercongruences occurring in truncated hypergeometric series*, Adv. Math. 290 (2016), arXiv:1403.5232 | mod p³ congruences valid at all p, with Γ_p-values that vanish or change sign at the "supersingular" primes | p-adic Gamma function, hypergeometric evaluations (Dougall, Whipple) | abstract checked; needs hypergeometric terms, not Apéry-like ones |
| Guo, Zudilin, *A q-microscope for supercongruences*, Adv. Math. 346 (2019) | q-analogues proved for all p at once; the sign (−d/p) comes out of the q-analogue at roots of unity | creative microscoping, q-WZ | not read in full; applies only where a q-WZ pair exists (no C-family sum has one, rem:legroutes) |
| Babei, Roy, Swisher, Tobin, Tu, *Supercongruences arising from Ramanujan–Sato series*, arXiv:2408.08844 (2024–25) | mod p² for truncated products at CM points, both split and inert; the inert branch gives −p, or 0; their §6 notes that mod p³ generally fails at supersingular primes for those truncations | Katz's Frobenius on de Rham cohomology, formal groups, Chowla–Selberg periods | checked |
| Beukers, *Supercongruences using modular forms*, Algebra Number Theory 20 (2026), arXiv:2403.03301 (`\cite{Beu}`) | mod p² and p³ at CM values **only for p split**; Remark 1.8: the method does not give the inert case | mirror map as Hauptmodul, excellent Frobenius lift t ↦ t(q^p) | checked |
| Beukers, Vlasenko, *Dwork crystals I–III* (III: arXiv:2105.14841) (`\cite{BV-III}`) | supercongruences from excellent Frobenius lifts | Cartier operator | abstract checked; the excellent lift is the canonical lift, defined on the ordinary locus only |
| Z.-W. Sun, *Conjectures and results on x² mod p² with 4p = x² + dy²*, arXiv:1103.4325; *Conjectures on congruences involving binomial coefficients and Apéry-like numbers*, arXiv:2007.12042 | many conjectures of the form Σ_{k<p} a_k ≡ 0 mod p² when (−d/p) = −1, including Apéry-like a_k; many proved case by case | WZ, combinatorial identities | abstract checked |
| Qi, *Proof of two supercongruences of Guillera and Zudilin*, arXiv:2604.04006 (2026) | mod p⁵, p³ for two hypergeometric sums, uniform in p, Fermat quotients q_p(2) on the right | WZ (Feng–Hou pairs), Dixon, Morley, Granville | checked; elementary, hypergeometric only |
| Mao–Wen, *Proof of two supercongruences conjectured by Z.-W. Sun* (`\cite{MaoWen}`); J.-C. Liu, *Supercongruences involving Apéry-like numbers and Bernoulli numbers* (`\cite{MaoBern}`) | congruences valid at all p ≥ 5, split or inert | hypergeometric and harmonic-sum identities | cited in the paper already; not re-read for this survey |

**Pattern.** Every proof that reaches inert primes for a *non-hypergeometric* sum either (a) works with the
Frobenius on de Rham cohomology of the *fibre* (CDLNS, KLMSY, Babei et al.), which is defined whatever the
reduction type, or (b) is elementary/WZ (Sun, Qi, Guo–Zudilin), which needs a hypergeometric term or a WZ pair.
Proofs through the excellent/canonical lift (Beukers 2026, Beukers–Vlasenko) stop at split primes; Beukers says
so explicitly. None of these works treats a p² *anomaly* (an extension class, a p-adic logarithm of an S-unit);
they all concern the first-order term.

## 2. Coleman integration and p-adic values at supersingular CM points

| Work | Relevance | Status here |
|---|---|---|
| Coleman, *Reciprocity laws on curves* (1989), *Classical and overconvergent modular forms* (1996) (`\cite{Col96}`) | Coleman integration on wide opens, which may contain supersingular residue discs; Frobenius-equivariant primitives exist on any residue disc | cited in the paper |
| Besser, *Coleman integration using the Tannakian formalism* (2002), syntomic regulators (`\cite{Bes02,Bes04,Bes05}`) | independence of the Frobenius lift; any overconvergent lift (e.g. Dwork's x ↦ x^p) computes the same Coleman function | cited in the paper |
| Dwork / Katz, *Travaux de Dwork* (`\cite{KatzDwork}`), Dwork 1969 (`\cite{Dw69}`) | Dwork's Frobenius x ↦ x^p is overconvergent on the complement of the singular discs and is the Frobenius of the F-crystal, at ordinary and supersingular points alike | cited in the paper |
| Kobayashi, *The p-adic Gross–Zagier formula for elliptic curves at supersingular primes*, Invent. Math. 191 (2013) (`\cite{Kob13}`) | here "supersingular" refers to the elliptic curve E; p splits in K (Heegner hypothesis), so the CM points are ordinary. Coleman integration of the weight-2 form along Heegner divisors, with the Frobenius of de Rham cohomology replacing the unit-root splitting | cited; **not** a supersingular-CM-point result |
| Andreatta, Iovita, *Katz type p-adic L-functions for primes p non-split in the CM field*, arXiv:1905.00792 (`\cite{AI19}`) | p inert or ramified in K, CM points supersingular; overconvergent splitting of the Hodge filtration near the supersingular CM points, values of nearly overconvergent forms there | abstract checked |
| Kriz, *Supersingular p-adic L-functions, Maass–Shimura operators and Waldspurger formulas*, Ann. of Math. Studies 212 (2021), arXiv:1805.03605 | a p-adic Maass–Shimura operator on the perfectoid supersingular locus; evaluation at supersingular CM points through the CM splitting of H¹_dR | abstract checked |
| Kriz, *Supersingular main conjectures, Goldfeld's conjecture and Sylvester's conjecture*, arXiv:2002.04767 | applications of the operator above, p ramified in K | abstract checked |
| Franc, *Nearly rigid analytic modular forms and their values at CM points*, PhD thesis, McGill (2011) | values of nearly rigid forms at supersingular CM points are algebraic multiples of p-adic CM periods | not read (title and secondary citations) |
| Disegni, *The p-adic Gross–Zagier formula on Shimura curves II: nonsplit primes*, arXiv:1907.13040 | p nonsplit in K: no Coleman integration on the ordinary locus; local heights from Gross's quasi-canonical liftings and intersection numbers on a regular integral model | checked |
| Papas, *Local values of G-functions at CM points*, arXiv:2510.11814 (2025) | relations of degree ≤ 2 among values of G-functions at CM points at places of supersingular reduction, from André's p-adic Betti lattices; existence, not explicit periods | checked |

## 3. Atkin–Swinnerton-Dyer congruences

Scholl (1985, `\cite{Sch85a}`) proves ASD congruences from a log F-crystal; the proof is uniform at good primes and
does not see the reduction type of individual points. Kazalicki–Scholl (2016, `\cite{KS16}`) extend this to
weakly holomorphic and meromorphic forms; Allen–Long–Saad (`\cite{ALS25}`) give the sharp form used in the
paper (prop:asd, prop:asdfam, lem:leggeom(e)). These are inputs of the Dwork route below and are already proved for
Leg32/Leg54 (lem:leggeom(e)).

## 4. Consequences for this task

1. **The tool that works at inert primes is the Frobenius structure of the extension computed with a Frobenius lift
   defined on supersingular discs.** The paper already has this for (10,3,9) (sec:inert: prop:Wexact, prop:Wover,
   lem:extfrob, lem:tatefunc, thm:SpDwork, prop:LD), with Dwork's x ↦ x^p. Nothing in it uses the family beyond the
   ASD congruence, the symmetric-square structure, the integrality of the mirror map, a finite étale cover of the
   x-line by a modular curve, and the 1/π identity. All of these are available for Leg32/Leg54. This is Strategy 1.
2. **Supersingular CM theory (Andreatta–Iovita, Kriz, Franc) replaces the unit-root splitting by the CM splitting.**
   For our purpose this is exactly the step "δ_z = Aω² + B∇ω² spans the Tate line" of lem:tatefunc, which is
   algebraic and needs no p-adic input. Applying the Kriz/AI operator to 𝓛 = θ𝓕 would give the same pairing of the
   Frobenius-eigen primitive with δ_z, with more machinery (perfectoid or overconvergent splittings). This is
   Strategy 2; it gives no new information beyond Strategy 1.
3. **Elementary routes** (WZ, q-microscope) reach inert primes only where a terminating WZ pair exists: Leg32 at
   −1/192 (thm:leg192). For the other eleven series none is known (rem:legroutes).
4. No reference treats a p² anomaly at inert primes for a non-hypergeometric sum; the (10,3,9) section of the paper
   and its Leg port are, as far as we found, the first.
