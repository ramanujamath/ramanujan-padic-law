\\ Exact identities g(5n) = 5 g(n) (Franel^4) and g(7n) = 7 g(n) (Cooper 7), integer arithmetic.
\\ Run: gp -q -s 4G < scripts/outside_chain_identities.gp > data/anomalous/outside/chain/identities.log
N = 2100;
E(d) = subst(eta(x+O(x^(N\d+2))), x, x^d) + O(x^(N+1));
th(s) = x*deriv(s);
gfrom(xx, ss) = 2*th(xx)^2/(xx*ss);
h = x*E(2)*E(10)^3/(E(1)^3*E(5)); t = h/(1+4*h);
gF = gfrom(t*(1-3*t-4*t^2)/(1+4*t^2)^2, (1+2*t-4*t^2)*(1-8*t-4*t^2)/(1+4*t^2)^2);
u = x*E(7)^4/E(1)^4;
gC = gfrom(u/(1+13*u+49*u^2), (1-49*u^2)/(1+13*u+49*u^2));
{
print("Franel^4: g_1..g_10 = ", vector(10,n,polcoeff(gF,n)));
print("Franel^4: g(5n) = 5 g(n) for all n <= ", N\5, ": ", vector(N\5, n, polcoeff(gF,5*n) - 5*polcoeff(gF,n)) == vector(N\5,n,0));
print("Cooper 7: g_1..g_10 = ", vector(10,n,polcoeff(gC,n)));
print("Cooper 7: g(7n) = 7 g(n) for all n <= ", N\7, ": ", vector(N\7, n, polcoeff(gC,7*n) - 7*polcoeff(gC,n)) == vector(N\7,n,0));
}
\q
