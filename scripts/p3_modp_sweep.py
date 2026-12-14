"""Mod-p sweep of the (P3)/(G3) congruence for the five CM series of (10,3,9):  C^2 == T0^2 (mod p).

C = 2cBz f(t_z)/sqrt(P(z)), f = theta Psi^flat = sum_{p not | n} a_n n^-2 q^n (g = 2F theta_q x = sum a_n q^n), mod p:
f*H(t)^2(1-9t^2)^(p-1) is a polynomial mod p (H = sum_{n<p} u_n t^n).  The CM values t_z are taken in F_{p^d} for each
irreducible factor of the quartic x(t)=z mod p (ffgen).  T0 = -log_p(W)/p.  Squares remove the sign of sqrt(P(z)).
Result (2026-12-14), primes 7 <= p < 700:
  -1/12: 58 ordinary p, all roots ratio^2 = 1;  1/54: 59;  1/100: 61;  1/324: 55;  -1/108: 56.   0 failures (289 pairs).
  At every p with (D_cm/p) = -1 (supersingular CM point) H(t_z) = 0 mod p at all roots.
  Excluded: (1/100, 67) and (-1/108, 23), where v_p(T0) > 0.
Run in the Claude Science kernel (cypari2): about 8 min per sweep to p=700.
"""
import cypari2, json, sys
pk = cypari2.Pari(); pk.allocatemem(3 * 10**9)
pk('a=10;b=3;c=9;')
pk('EtaM(d,L,m)=my(s=Mod(1,m)*eta(q+O(q^(ceil(L/d)+1)))); subst(s,q,q^d)+O(q^L)')
pk('revN(T,L)=my(Qs=t+O(t^2),k=2,Tp=deriv(T,q)); while(k<L, k=min(2*k,L); Qs=truncate(Qs)+O(t^k); Qs=Qs-(subst(T,q,Qs)-t)/subst(Tp,q,Qs)); Qs')
SERIES = {'-1/12': (8, {2: '2'}, -4), '1/54': (5, {2: '-1', 3: '1/2'}, -12), '1/100': (16, {2: '2', 5: '-1'}, -8),
          '1/324': (80, {2: '-2', 3: '1'}, -120), '-1/108': (56, {2: '-2', 3: '2'}, -84)}   # z: (B, W exponents, D_cm)

def build(p):
    E = p - 1; L = int((2 * (p - 1) + 2 * E + 60) * 1.1) + 80
    pk(f'm={p};L={L}')
    pk('E1=EtaM(1,L,m);E2=EtaM(2,L,m);E3=EtaM(3,L,m);E6=EtaM(6,L,m)')
    pk('tq=q*E1^4*E6^8/(E2^8*E3^4); f0q=E2^6*E3/(E1^3*E6^2); xq=tq*(1-a*tq+c*tq^2)/(1-c*tq^2)^2; Fq=(1-c*tq^2)*f0q^2; gq=2*Fq*q*deriv(xq)')
    pk(f'gv=Vec(gq); ff=Ser(vector(L-1,n,if(n%{p},gv[n]/n^2,0)),q)*q+O(q^L); qt=revN(tq,L); ft=subst(ff,q,qt)')
    pk(f'u=vector({p}+1); u[1]=1; u[2]=b; for(n=1,{p}-1, u[n+2]=((a*n^2+a*n+b)*u[n+1]-c*n^2*u[n])/(n+1)^2); Hp=sum(n=0,{p}-1,u[n+1]*t^n)')
    pk(f'G=ft*Hp^2*(1-c*t^2)^{E}+O(t^L); Pg=lift(truncate(G))')
    assert int(pk('poldegree(Pg)')) < L - 50, 'not a polynomial mod p'

def ratio_squares(p, z, B, W):
    pk(f'zz={z}; Qz=denominator(zz)*t*(1-a*t+c*t^2)-numerator(zz)*(1-c*t^2)^2; Pz=(1-4*a*zz+16*c*zz^2)')
    if int(pk(f'valuation(Pz,{p})')) > 0: return 'Pz0'
    pk('T0=-(' + '+'.join(f'({e})*log({l}+O({p}^4))' for l, e in W.items()) + f')/{p}')
    if int(pk(f'valuation(T0,{p})')) != 0: return 'vT0'
    pk(f'T0m=truncate(T0)%{p}'); out = []
    for fa in pk(f'factormod(Qz,{p})[,1]'):
        pk(f'TT=ffgen(Mod(1,{p})*lift({fa}),\'w)')
        if pk('subst(Hp,t,TT)==0'): out.append('H0'); continue
        pk(f'RR=(2*c*{B}*zz)^2*subst(Pg,t,TT)^2/(subst(Hp,t,TT)^4*(1-c*TT^2)^(2*{p}-2))/Pz/T0m^2')
        out.append(str(pk('RR')))
    return out

if __name__ == '__main__':
    pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 700
    for p in [int(x) for x in pk(f'primes([7,{pmax}])')]:
        build(p)
        for z, (B, W, D) in SERIES.items():
            if any(int(pk(f'valuation({x},{p})')) != 0 for x in [z, B]) or p in W: continue
            print(p, z, int(pk(f'kronecker({D},{p})')), ratio_squares(p, z, B, W), flush=True)
