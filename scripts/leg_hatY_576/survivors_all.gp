\\ The five distinct one-endpoint survivors of microscope_search2.c (form W, m0 = 0), up to m -> -m.
\\ For each: the closed endpoint g(0) (exact order-2 recurrence; fit to 4^h(alpha + beta Y(h)), Y(h) = sum_{j<h} 4^-j/(2j+1)),
\\ and the midpoint congruence g(1/2) == (g(0)+g(1))/2 (mod p^2) at primes 7 <= p < PMAX.
read("/home/claude/ramanujan-padic-law/scripts/leg_hatY_576/microscope_verify.gp");
Y(h) = sum(j = 0, h - 1, 4^(-j)/(2*j + 1));
S = [["A", [[2,1,2,1],[2,3,1,0]]], ["B", [[2,1,2,1],[3,4,1,0]]], ["C", [[2,3,1,0],[2,6,2,1]]], ["D", [[2,3,2,0],[2,6,2,1]]], ["E", [[2,6,2,1],[3,4,1,0]]]];
{
for (i = 1, #S,
  my(name = S[i][1], fc = S[i][2], N = 26, G = vector(N, h, g(0, h, 0, fc)), R = 0, dR = -1);
  for (d = 0, 6, R = guessrec(G, 2, d); if (R, dR = d; break));
  my(sol = matsolve([4, 4*Y(1); 16, 16*Y(2)], [G[1]; G[2]])[, 1]);
  my(fits = vector(N, h, 4^h*(sol[1] + sol[2]*Y(h))) == G);
  my(okmid = 0, n = 0);
  forprime (p = 7, 160, my(h = (p - 1)/2, w = g(1/2, h, 0, fc), a = g(0, h, 0, fc), b = g(1, h, 0, fc)); n++;
    if (valuation(denominator(a), p) == 0 && valuation(denominator(b), p) == 0 && Mod(w, p^2) == Mod((a + b)/2, p^2), okmid++));
  printf("%s %s: order-2 rec degree %d; g(0) = 4^h(%s + %s*Y(h)): %s; midpoint mod p^2 at %d/%d primes\n",
         name, fc, dR, sol[1], sol[2], fits, okmid, n));
}
