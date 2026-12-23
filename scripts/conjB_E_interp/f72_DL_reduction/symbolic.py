"""(17,6,72), thm:f72DLred: symbolic bookkeeping.  Starting from formula (*) of the theorem (checked numerically in
block_check.py), inserts the twisted law (G_p), Lemma defjac4 for C°(Np,Kp), 8^{ap}=8^a(1+pq)^a and G_{jp-1}(pv) == G_{j-1}(v)
mod p, writes all weights as polynomials in a=m-j (K=N-a), applies the Pascal identities, and prints the coefficients c_i of
rho_{m-i}, the conditions (C0)-(C3) and the constants a_p, kappa_p.  Symbols: A0,A1,A2,BKK,BaK,Baa,sigma = the sums of the
theorem, q = q_p(8), B = B_{p-3}, p a formal symbol, truncated at p^3."""
import sympy as sp
p,q,A0,A1,A2,BKK,BaK,Baa,Bn,sg,N,a,v=sp.symbols('p q A0 A1 A2 BKK BaK Baa B sigma N a v')
def trunc(e,deg=3):
    e=sp.expand(e); return sum(e.coeff(p,i)*p**i for i in range(deg+1))
K=N-a
powa=sum(sp.expand_func(sp.ff(a,i))/sp.factorial(i)*(p*q)**i for i in range(4))   # (1+pq)^a
inner=A0+p*(A1*K+A2*a)+p**2*(BKK*K**2+BaK*a*K+Baa*a**2)
W=trunc(powa*(1+a*p*inner))
# p^3 corrections: coefficient of G_j and of G_{j-1}
Yj=-(Bn/3)*((N**3+2*K**3-a**3)/3-v**3)
Yjm1_overK2=-(sp.Rational(7,6))*Bn*K + a*sg       # times K^2 G_{j-1}
vterm=-(sp.Rational(14,9))*Bn*v**3               # times (g_j-(-8)^j): gives u_m at v^0
coefG=sp.expand(W+p**3*Yj)
# falling factorial decomposition in a: poly(a) = sum c_i a^(i)
def ff_decomp(expr,var,maxdeg=6):
    P=sp.Poly(sp.expand(expr),var); out={}
    rem=sp.expand(expr)
    for d in range(P.degree(),-1,-1):
        c=sp.Poly(rem,var).coeff_monomial(var**d) if sp.Poly(rem,var).degree()>=d else 0
        if c!=0:
            out[d]=sp.expand(c); rem=sp.expand(rem-c*sp.expand_func(sp.ff(var,d)))
    return out
# G_j part: sum_j C(N,K)8^a a^(i) G_j = N^(i) 8^i rho_{m-i}
cG=ff_decomp(coefG,a)
res={}
for i,cf in cG.items():
    res[i]=res.get(i,0)+cf*sp.expand_func(sp.ff(N,i))*8**i
# G_{j-1} part: sum_j C(N,K)8^a K^2 F(a) G_{j-1} = N sum_{j'} C(N-1,K')8^{a'}(K'+1)F(a') G_{j'},  K'=N-1-a'
F=Yjm1_overK2
expr2=sp.expand((N-a)*F)   # (K'+1)F with K'+1 = N-a'
c2=ff_decomp(expr2,a)
for i,cf in c2.items():
    res[i+1]=res.get(i+1,0)+p**3*N*cf*sp.expand_func(sp.ff(N-1,i))*8**i
res={i:sp.expand(trunc(c)) for i,c in res.items()}
for i in sorted(res):
    print('coefficient of rho_{m-%d}:'%i)
    print(sp.collect(res[i],p))
c0=sp.expand(res[0] - sp.Rational(14,9)*p**3*Bn*v**3)   # G-law v^3 term (u_m == rho_m at v^0)
c1,c2,c3=[sp.expand(res[i]) for i in (1,2,3)]
L2,r2=sp.div(sp.Poly(c2,N),sp.Poly(N*(N-1),N)); assert r2.is_zero
L3,r3=sp.div(sp.Poly(c3,N),sp.Poly(N*(N-1)*(N-2),N)); assert r3.is_zero
L2=L2.as_expr(); kap3=sp.factor(L3.as_expr())
print('c3 = N(N-1)(N-2) *',sp.collect(sp.expand(L3.as_expr()),p))
print('c2 = N(N-1) * (',sp.collect(sp.expand(L2),[p,N]),')')
lam2=sp.expand(L2).coeff(N,1); L2at1=sp.expand(L2.subs(N,1))
print('L2(1) =',sp.collect(L2at1,p)); print('lambda2 =',lam2)
c=72; b=6
c1n=sp.expand(c1+lam2*(17*N**3-17*N**2+b*N)/c)   # after eliminating rho_{m-2}
print('N-coefficient of c1 after elimination:',sp.collect(c1n.coeff(N,1),p))
print('N^0 coefficient:',c1n.coeff(N,0))
print('rho_m: N^3 coefficient =',sp.expand(c0.coeff(N,3) - lam2/c),'; v^3 coefficient =',c0.coeff(v,3))
print('N^2 coeff of c1n (=(a-k)/2):',sp.collect(c1n.coeff(N,2),p))
print('N^3 coeff of c1n (=k/2):',sp.collect(c1n.coeff(N,3),p))
