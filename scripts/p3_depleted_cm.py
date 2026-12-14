"""P3 experiment: the depleted Eichler derivative at ordinary CM points, family (10,3,9).

Setting (draft, section "Toward a p-adic proof of (G3)"): g = 2 x h = 2 F theta_q x is a meromorphic weight-4 form
(poles at x = oo, i.e. t = +-1/sqrt(c)), Psi = y/F = theta_q^{-3} g.  The archimedean anomaly is
V = Re[delta_{-2}(Psi - p0)](tau_z).  Its BDP-type p-adic counterpart is the weight-0 p-adic modular function
    f = theta Psi^flat = sum_{p does not divide n} a_n n^{-2} q^n ,   g = sum a_n q^n .
Pipeline:
  * t(q) = eta(1)^4 eta(6)^8 / (eta(2)^8 eta(3)^4),  f0(t(q)) = eta(2)^6 eta(3) / (eta(1)^3 eta(6)^2)
    (Zagier Hauptmodul and weight-1 form; fitted, see notes), x = t(1-at+ct^2)/(1-ct^2)^2, F = (1-ct^2) f0^2;
  * f as a t-series mod p^K by composition with q(t);
  * rational structure: f * H(t)^(Kp) * (1-ct^2)^(K(p-1)) is a polynomial mod p^K, H(t) = sum_{n<p} u_n t^n
    (checked p = 7, 13, 19 for K = 1, 2);
  * evaluate at the four CM points (roots of den(z) t(1-at+ct^2) = num(z)(1-ct^2)^2 in Q_p) and compare
    C = 2 c B z f(t_z)/sqrt(P(z)) with T0 = -log_p(W)/p and with e = (S_p - A p)/p^2.
Requires cypari2 (run in the Claude Science kernel).  Output: data/anomalous/p3_cm_values.json.
"""
import json, sys, os, time
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2 * 10**9)
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

pari('a=10; b=3; c=9; N0=60;')
pari('u=vector(N0+1); u[1]=1; u[2]=b; for(n=1,N0-1, u[n+2]=((a*n^2+a*n+b)*u[n+1]-c*n^2*u[n])/(n+1)^2);')
pari('Etaq(d,L)=subst(eta(q+O(q^(ceil(L/d)+1))),q,q^d)+O(q^L);')
pari('''build(L)=my(E1=Etaq(1,L),E2=Etaq(2,L),E3=Etaq(3,L),E6=Etaq(6,L));
 tq=q*E1^4*E6^8/(E2^8*E3^4); f0q=E2^6*E3/(E1^3*E6^2);
 xq=tq*(1-a*tq+c*tq^2)/(1-c*tq^2)^2; Fq=(1-c*tq^2)*f0q^2; gq=2*Fq*q*deriv(xq); qt=serreverse(subst(tq,q,t));''')

def depleted_t_series(p, K, L):
    pari(f'pK={p}^{K}; ff=sum(n=1,{L}-1, if(n%{p}, Mod(polcoef(gq,n,q),pK)/n^2, 0)*q^n)+O(q^{L});')
    pari('ft=Mod(1,pK)*subst(lift(ff),q,lift(Mod(1,pK)*qt));')

def polynomial_part(p, K, L):
    M, E = K * p, K * (p - 1)
    pari(f'Hp=sum(n=0,{p}-1,u[n+1]*t^n); G=ft*Mod(1,{p}^{K})*Hp^{M}*(1-c*t^2)^{E}+O(t^{L}); Pg=truncate(lift(G));')
    deg = int(pari('poldegree(Pg)'))
    assert deg < L - 50, 'not a polynomial: increase L or the denominator'
    return M, E, deg

def logW_expr(W, p):
    return '+'.join(f'({c})*log({l[1:]}+O({p}^8))' for l, c in W.items())

def run(p, series, K=2):
    M0 = K * p * (p - 1) + 2 * K * (p - 1) + 60
    L = int(M0 * 1.15) + 50
    pari(f'build({L})'); depleted_t_series(p, K, L)
    M, E, deg = polynomial_part(p, K, L)
    rows = []
    for r in series:
        pari(f'zz={r["z"]}; Qz=denominator(zz)*t*(1-a*t+c*t^2)-numerator(zz)*(1-c*t^2)^2; Pz=1-4*a*zz+16*c*zz^2;')
        pari(f'sq=sqrt(Pz+O({p}^8)); LW={logW_expr(r["W"], p)}; T0=-LW/{p};')
        pari(f'NN={p}; uu=vector(NN+1); uu[1]=1; uu[2]=b; for(n=1,NN-1, uu[n+2]=((a*n^2+a*n+b)*uu[n+1]-c*n^2*uu[n])/(n+1)^2);')
        pari(f'SP=sum(n=0,{p}-1,({r["A"]}+{r["B"]}*n)*binomial(2*n,n)*uu[n+1]*zz^n)+O({p}^4);')
        rts = pari(f'polrootspadic(Qz,{p},8)')
        C = [str(pari(f'my(TT={T}); 2*c*{r["B"]}*zz*subst(Pg,t,TT)/(subst(Hp,t,TT)^{M}*(1-c*TT^2)^{E})/sq+O({p}^{K})')) for T in rts]
        rows.append(dict(p=p, i=r['i'], z=r['z'], W=r['W'], C=C, T0=str(pari(f'T0+O({p}^{K})')),
                         e=str(pari(f'(SP-{r["A"]}*{p})/{p}^2+O({p}^{K})')), deg=deg, M=M, E=E))
    return rows

if __name__ == '__main__':
    fam = [r for r in json.load(open(os.path.join(ROOT, 'data/anomalous/fit_p3dilog.json'))) if r['fam'].startswith('(10,3,9)')]
    plan = {13: [23, 24], 19: [12], 31: [13], 37: [23, 24, 18]}
    out = []
    for p, ids in plan.items():
        out += run(p, [r for r in fam if r['i'] in ids])
        print(out[-1], flush=True)
    json.dump(out, open(os.path.join(ROOT, 'data/anomalous/p3_cm_values.json'), 'w'), indent=1)
