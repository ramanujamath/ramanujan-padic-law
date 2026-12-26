\\ Identify an order-2 endpoint found by microscope_search2.c (form W):
\\ g(0;h) for  W Pi:m0=0 den(1,j,m=2) num(1,M-1,m=1), i.e.
\\   g0(h) = sum_{j<M<=h} T(M,j) (-h)_M/(1/2)_M * (1/2-h)_{M-1}/(M-1)! * j!/(-2h)_j .
\\ Finds its order-2 recurrence over Q[h] and tests the recurrence for hypergeometric solutions by
\\ trying all ratios r(h) = c * prod (h+a_i)/(h+b_i) built from the factors of the leading and trailing coefficients.
read("/home/claude/ramanujan-padic-law/scripts/leg_hatY_576/microscope_verify.gp");
g0(h) = sum(M = 1, h, sum(j = 0, M - 1, T(M, j) * poch(-h, M)/poch(1/2, M) * poch(1/2 - h, M - 1)/(M - 1)! * j!/poch(-2*h, j)));
N = 30; G = vector(N, h, g0(h));
print("first values: ", G[1..6]);
R = 0; for (d = 0, 6, R = guessrec(G, 2, d); if (R, print("order-2 recurrence, degree ", d, " (checked on all ", N, " terms):"); break));
if (!R, print("no order-2 recurrence of degree <= 6"); quit);
print("  p0 = ", factor(R[1])); print("  p1 = ", factor(R[2])); print("  p2 = ", factor(R[3]));
\\ characteristic roots at h -> infinity: leading coefficients of p0, p1, p2
dd = poldegree(R[3]); print("characteristic polynomial: ", factor(polcoeff(R[1], dd) + polcoeff(R[2], dd)*'t + polcoeff(R[3], dd)*'t^2));
\\ does G satisfy a first-order recurrence on a subsequence of length 20? (hypergeometric test, degree <= 8)


\\ closed form: g0(h) = 4^h (alpha + beta * sum_{j<h} 4^-j/(2j+1))
Y(h) = sum(j = 0, h - 1, 4^(-j)/(2*j + 1));
sol = matsolve([4, 4*Y(1); 16, 16*Y(2)], [G[1]; G[2]])[, 1];
print("alpha, beta = ", sol~, ";  closed form checked on all ", N, " terms: ", vector(N, h, 4^h*(sol[1] + sol[2]*Y(h))) == G);
\\ the midpoint congruence for this deformation, and (W_p) as control
verify(0, [[2, 1, 2, 1], [2, 3, 1, 0]], 14, 400);
