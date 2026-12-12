# d = 163 via the Inose model (December 12, 2026; summarized in level1_construction.tex, Remark rem:d163inose)

## 1. X_lambda is the Inose surface of E x E, explicitly

On x + y + z + 1/(x y z^3) = lambda the monomial T = xz is an elliptic parameter with Weierstrass model
y_W^2 - lambda x_W y_W = x_W^3 - T x_W^2 + x_W/T, x_W = -yz, y_W = -yz^2 (fibres III* + I6* + 3 I1).
On that model, u = X = T^2 x_W = -x^2 y z^3 is a second elliptic parameter, with fibres II* (u = 0), II* (u = oo), I2 (u = 1) and 2 I1.
Its fibre is a plane cubic in (T, Y), with Y = T^3 y_W = -x^3 y z^5.
Put T' = u(1-u) T and Y' = u(1-u) Y, then complete the square and the cube. This gives

    eta^2 = xi^3 - (lambda^4/48) u^4 xi + u^5 (u^2 - 2(1 - j/1728) u + 1),     lambda^6 = j,
    xi  = u(1-u) x z + lambda^2 u^2/12,
    eta = -u(1-u) x^3 y z^5 - lambda u^2 (1-u) x z / 2.

The identity was checked numerically at random points, to 1e-32.
With X = xi/u^2 and Y = eta/u^3 the equation is Y^2 = X^3 - (lambda^4/48) X + (u + 1/u - 2(1 - j/1728)).
This is Shioda's / Utsumi's F^(1) for E1 = E2 = E with j(E) = lambda^6, and s = u. The generic NS lattice is U + E8^2 + A1 (from the I2), of discriminant 2, as it should be.
The inverse map is z = Y/(uT), x = T/z, y = -u/(x^2 z^3).
The monomial fibrations were found with `scripts/toric_fibrations.gp`; the map was checked numerically (60 digits).

## 2. The section from the CM endomorphism

Let alpha = (1+sqrt(-d))/2, of degree N = (d+1)/4.
- **Utsumi's construction** (arXiv:2209.02463, Thm 5.1). Take the Kummer cubic C_u: x2^3 + A x2 + B = u^6 (x1^3 + A x1 + B), with origin O = (1:u^2:0). A curve of degree (N+1)/2 through the 3(N-1)/2 points coming from alpha and through O and Obar meets C_u in one further point Q+. Then P = Q+ - Q- (`scripts/utsumi_section.gp`).
- **Weierstrass model of C_u with origin O.** Use the pencil of lines through Obar (`scripts/kummer_cubic_w.gp`). The group law on C_u was checked against `ellsub`. Its j-invariant agrees with F^(1) at s = u^6, and the isomorphism is a scaling defined over K.
- **d = 19** (N = 5). X(s) = N10/(s^2 (s+1)^2 (s^2 + 118/5 s + 1)^2), with N10 palindromic and **rational** coefficients. Y is rational too.

## 3. d = 163 (N = 41)

- **Evaluation modulo primes.** Work modulo primes p with (-163/p) = 1, using the exact kernel polynomial `data/level1_d163_kernel41.gp` (`scripts/utsumi_modp.gp`). One evaluation takes 0.28 s.
- **Degrees.** X(s) = N(s)/(s^2 E(s)), with N palindromic of degree 82 and E palindromic of degree 78. E = (s+1)^2 g^2, with deg g = 38.
- **Independence of the choice of alpha.** X is the same for alpha and alpha-bar, so X lies in Q(s).
- **Reconstruction.** CRT plus rational reconstruction over 60 primes of about 1e18 (`scripts/d163_section_crt.py`). It was already stable at 28 primes. The coefficients have up to 261 digits. Data: `data/level1_section_d163_inose.json`.
- **Exact checks** (`scripts/d163_beta.py`):
  - E is a square, and Y = Yn/(s^3 sqrt(E)^3) with Yn an exact square root of degree 123;
  - the Inose equation holds identically;
  - the pulled-back curve Z satisfies x + y + z + 1/(x y z^3) = lambda (lambda^2 = -640320) identically;
  - x, y, z have degrees (162/161), (199/203), (122/121); Z is defined over H = Q(lambda) = Q(sqrt(-10005)).
- **Pushforward** (`scripts/curve_beta.gp`). Goncharov's formula for an arbitrary rational curve: the triple sum for h(x ^ y ^ z), plus nullhomotopies of residues read off from the dominant monomials. Every residue is either torsion (two dominant terms) or (1/3)[p] or -[p] (three dominant terms). So 3 beta lies in B(F'). Validation:
  - on the d = 19 Hesse section it reproduces -40;
  - on the d = 19 Inose curve it also gives -40 (`scripts/inose_d19_check.py`).
- **Results at 60 digits**:
  - trivial part 0;
  - D_chi(beta)/(y0 R(h1)(tau0)) = 40.000... (44 digits);
  - D_chi(beta) = (3335/578) sqrt(40020) L(2, chi_-40020) (45 digits; 3335/578 = 5·23·29/(2·17^2));
  - R(h1)((1+sqrt(-163))/2) = (667 sqrt(1630815)/188428) L(2, chi_-40020) (difference 5e-45; 1630815 = 3·5·23·29·163);
  - c' = 5/36992 = c (45 digits).

## 4. Status of the argument for d = 163

- **Archimedean side: rigorous, as for d = 43, 67.** h(Z) = 2 mu^2 y0^2 = mu^2 · 163/2 lies in (1/2)Z, so mu^2 lies in (1/163)Z. The numerics give mu^2 = 1 to 44 digits, so mu^2 = 1 and |D_chi(beta)| = 40 y0 R(h1)(tau0) exactly. By Theorem `thm:final`, c' is rational. So D_chi(beta)/(sqrt(40020) L(2,chi)) is rational.
- **Identifying the rational exactly needs a denominator bound.**
  - For the other ten series this came from |K2(O_H)| (Belabas–Gangl tables) and [F':H]. For H = Q(sqrt(-10005)), |Delta| = 40020, which is outside those tables.
  - Alternatives:
    - compute K2(O_H) (or at least its order) for this field;
    - prove the exact Bloch-group identity N·3beta = M·c_H by S-unit linear algebra (route (c), item (2));
    - feed the 45-digit agreement into the bad-prime reduction of Subsection `subsec:item1`.
  - The numerical value 3335/578 has exactly the exceptional prime 17 in its denominator, as c = 5/(2^7·17^2) does.
