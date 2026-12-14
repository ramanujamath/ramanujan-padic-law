\\ L5 at p = 5: check g | U_5 = 5 g exactly, and the data behind Proposition prop:L5five.
\\ g = 2 N(t) (theta t)^2 / ( t (1 - 11 t - t^2) (1 + t^2)^2 ), t = q prod (1-q^n)^(5 (n/5)) on X_1(5).
\\ Exact integer arithmetic. Usage: gp -q -s 4G scripts/l5_p5_trace.gp
NT = 2000;
e(n) = 5*kronecker(n,5);
sig = vector(NT, k, -sumdiv(k, d, e(d)*d));
Tv = vector(NT+1); Tv[1] = 1;
for(N=1, NT, Tv[N+1] = sum(k=1, N, sig[k]*Tv[N-k+1])/N);   \\ t/q via q dlog
T = q*Ser(Tv, q) + O(q^(NT+1));
a = 11; c = -1;
x = y*(1-a*y+c*y^2)/(1-c*y^2)^2; Np = numerator(deriv(x,y)); Np = Np/polcoef(Np,0);
th = q*deriv(T, q);
G = 2*subst(Np, y, T)*th^2/(T*(1-a*T+c*T^2)*(1-c*T^2)^2);
gv = vector(NT, n, polcoef(G, n));
if(denominator(gv) != 1, error("non-integral g"));
print("g_1..g_10 = ", gv[1..10]);
bad = select(n -> gv[5*n] != 5*gv[n], [1..NT\5]);
print("g(5n) = 5 g(n) for 1 <= n <= ", NT\5, ": failures = ", #bad);
\\ trace to level one: Tr(g) = g + 5^{-1} (g|W_5)|U_5; with g|W_5 = eps g, its q-coefficients are g_n + eps g_{5n}/5
tr(eps) = vector(10, n, gv[n] + eps*gv[5*n]/5);
print("Tr(g), eps = -1: ", tr(-1));
print("Tr(g), eps = +1: ", tr(1));
\\ the alternative eps = +1 would force Tr(g) = 4 Delta E4/E6^2:
Dl = q*eta(q+O(q^12))^24; E4 = 1+240*sum(n=1,11,sigma(n,3)*q^n)+O(q^12); E6 = 1-504*sum(n=1,11,sigma(n,5)*q^n)+O(q^12);
print("4 Delta E4/E6^2 = ", Vec(4*Dl*E4/E6^2)[1..6]);
\\ the four L5 series: K_z and P(z) at 5
zs = [[1/147,-3],[-1/828,-23],[-1/15228,-47],[1/72,-8]];
{for(i=1,#zs, my(z=zs[i][1], D=zs[i][2], P=1-44*z-16*z^2);
  print("z = ", z, ":  P(z) = ", P, ",  v_5(P(z)) = ", valuation(P,5), ",  (D/5) = ", kronecker(D,5), ",  z mod 5 = ", z*Mod(1,5)));}
write("data/anomalous/families/l5_p5.txt", [NT, #bad, gv[1..20], tr(-1)]);
quit;
