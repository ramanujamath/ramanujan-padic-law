# d = 163: removing [F':H] by Galois descent (agent-B, task B(i))

**Result.** For the Inose curve, the factor [F':H] in the denominator bound can be replaced by
12·w(F')^2, where w(F') = #mu(F'). Here w(F') divides 240, as certified by
`scripts/d163_descent_galois.py`. With #K_2(O_H) | 2312 (d9380d2), the rational
D_chi(beta)/(sqrt(40020) L(2,chi_-40020)) has denominator at most about 6.4e9. Its numerical
value agrees with 3335/578 to 45 digits, so it equals 3335/578 exactly, and c' = c = 5/36992 at d = 163.
The degree-41 Hesse section (task A) is not needed; it becomes a cross-check.
As a by-product, the same integrality forces 17^2 | #K_2(O_H), so **#K_2(O_H) = 2312** (with 8 | #K_2 | 2312).

## 1. Setting

- H = Q(lambda), lambda^2 = -640320 (H = Q(sqrt(-10005)), Delta = -40020).
- Z is the pulled-back Inose curve. It is defined over H and parametrised by s.
- x, y, z lie in H(s).
- beta = sum_s b_s - h(x ^ y ^ z) is Goncharov's pushforward (`scripts/curve_beta.gp`).
- F' is the splitting field over H of the irreducible factors over H of the numerators and denominators of x, y, z. It is Galois over H; let G = Gal(F'/H).
- D_chi(beta) = (D(beta)(+) - D(beta)(-))/2 (`scripts/d163_beta.py`). Here D(beta)(±) is the Bloch–Wigner value at one complex embedding of F' over lambda -> ±sqrt(-640320). It is not an average over embeddings. In the run, the trivial part D(+) + D(-) vanishes to 60 digits.

## 2. The descent argument

1. **beta is G-invariant in the pre-Bloch group P(F').** beta is a formal sum over all roots of each factor over H, with coefficients built from H-rational data. These are the valuations, the leading coefficients, and the products over the other roots that give x0 in `dopoint`. So sigma in G permutes the terms of beta. Consequently D(sigma beta) = D(beta) at every embedding of F' over a fixed embedding of H.
2. **The residues.** δ(3 beta) is a sum of "2-term torsion" residues: torsion elements of (F'^* ⊗ F'^*)_sigma, of exponent dividing 2w with w = w(F'). Hence 6w·beta lies in B(F'), Suslin's Bloch group B(F) = ker(p(F) -> (F^* ⊗ F^*)_sigma).
3. **Lifting.** Suslin's exact sequence (Suslin 1991, Thm 5.2) is
   0 -> Tor(mu_F, mu_F)^~ -> K_3^ind(F) -> B(F) -> 0.
   Here Tor^~ is the extension of Tor(mu_F, mu_F) = Z/w by Z/2, so its exponent divides 2w. Lift 6w·beta to x in K_3^ind(F').
   Then sigma(x) - x lies in Tor^~ for every sigma in G, so 2w·x is G-invariant.
4. **Descent.** Merkurjev–Suslin give K_3^ind(F')^G = K_3^ind(H) for Galois F'/H (as quoted in Zickert, arXiv:0910.4005, §7.3; see also Levine, "The indecomposable K_3 of fields"). So 2w·x = res(gamma) for some gamma in K_3^ind(H).
   With M = 12 w^2 this gives M·D(beta)(ι') = D(gamma)(ι) for every ι' over ι.
5. **The regulator lattice.** In the Lichtenbaum normalisation of the notes, the values of K_3^ind(H) form (1/2)R_2(H)Z, where R_2(H) = |Delta|^{3/2} L(2,chi)/(2 h_2) and h_2 = #K_2(O_H). The factor 1/2 is kept for safety.
   Hence M·D_chi(beta) = k·R_2 with k in (1/2)Z, and
   r := D_chi(beta)/(sqrt|Delta| L(2,chi)) = k |Delta| / (2 h_2 M).
   The denominator of r therefore divides 4 h_2 M. Read as integrality of k, this is r·2h_2M/|Delta| ∈ Z.
6. **Numbers.**
   - M = 12 w^2 ≤ 12·240^2 = 691200 and h_2 | 2312, so the denominator of r is at most 4·2312·691200 ≈ 6.4e9.
   - Two distinct rationals with such denominators differ by more than 2.4e-20.
   - r agrees with 3335/578 to 45 digits, so r = 3335/578.
7. **Consequence for h_2.**
   - k = 2 h_2 M r/|Delta| = h_2 M/3468 (since 40020 = 12·3335) must lie in (1/2)Z, so 1734 = 2·3·17^2 divides h_2 M.
   - w | 240 is prime to 17, so 17^2 | h_2. With 8 | h_2 | 2312 this gives **h_2 = 2312**.
   - So descent does not remove the 2^3·17^2: it lives in h_2, not in [F':H]. The value 3335/578 is consistent with it, and in fact forces it.

## 3. Roots of unity in F': w(F') | 240

- **Factors** (`data/k2_10005_check/descent_galois.json`): over H, the polynomials factor into degrees 1, 1, 1, 20, 38, 60, 122.
  - The degree-20, 38 and 60 factors have rational coefficients and are palindromic, f(s) = s^m g(s + 1/s).
  - The degree-122 factor (of z) is not palindromic.
- **Galois groups.** Each g (degrees 10, 19, 30), and the degree-122 factor, is irreducible over H, because f is irreducible. At a prime P of H of degree one, the reduction mod P is separable and has one irreducible factor of prime degree l, with all other degrees prime to l and n/2 < l < n - 2:

  | test degree n | P above p | l |
  |---|---|---|
  | 10 | 1181 | 7 |
  | 19 | 1021 | 13 |
  | 30 | 1097 | 19 |
  | 122 | 1049 | 103 |

  So the Galois group is transitive and contains an l-cycle with l > n/2 prime. It is therefore primitive, and by Jordan's theorem (l ≤ n - 3) it contains A_n.
- **Structure of G.**
  - Let L be the splitting field of g_10, g_19, g_30 and f_122. Gal(L/H) is a subdirect product of groups Γ_k with A_{n_k} ⊂ Γ_k ⊂ S_{n_k}.
  - Its intersection with the product of the A_{n_k} is subdirect in that product. A_10, A_19, A_30, A_122 are pairwise non-isomorphic nonabelian simple groups, so Gal(L/H) contains their full product.
  - That product is perfect, so the abelianisation of Gal(L/H) is a quotient of (Z/2)^4.
  - F'/L is generated by square roots (s^2 - t s + 1 = 0 for the roots t of the g's), so Gal(F'/L) is elementary abelian of exponent 2.
  - Hence every abelian quotient of G has exponent dividing 4.
- **Roots of unity.** If zeta_n ∈ F', then H(zeta_n)/H is abelian, so Gal(H(zeta_n)/H) has exponent dividing 4.
  - Since Q(sqrt(-10005)) ⊄ Q(zeta_n) for n | 480, Gal(H(zeta_n)/H) = (Z/n)^*.
  - (Z/n)^* has exponent dividing 4 exactly when n | 2^4·3·5 = 240.

## 4. What still needs a careful citation

- The Lichtenbaum normalisation (Huber–Kings for the odd part, Rognes–Weibel for the 2-part). This input is the same as for d ≤ 67.
- Merkurjev–Suslin's descent theorem: the exact statement and its hypotheses (number fields; Galois).
- Suslin's Thm 5.2, including that Tor^~ has exponent 2w.

Steps 1–3 should also be checked in `curve_beta.gp`:
- every residue is either torsion of exponent dividing 2w or exactly cancelled by the (1/3)[p] nullhomotopies;
- no step of the formula depends on a choice that G does not permute. Branch choices enter only D, not the element of P(F').
