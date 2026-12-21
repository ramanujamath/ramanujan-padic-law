"""Round 1 of the conj:P3 thread, p-adic side: C/T0 modulo p^2 at the four points of Z_z = x^{-1}(z), which may be
defined over Q_p or over its unramified quadratic extension (class-number-four points, z < 0), using
kappa = 2cBz/s(tau) with s(t) = sqrt(P(x(t))), a rational function on X_0(6) (Lemma lem:ALfrob), and compares with the
prediction 1 - p + eps_p log_p Y / log_p W of (P3_{z,p}) (sec/cycles.tex, subsec:P3kummer).
Usage: python3 p3_kummer_padic_check.py z B p W_json pLogY_json, e.g.
  python3 p3_kummer_padic_check.py 1/100 16 19 '{"2":2,"5":-1}' '{"2":-36,"5":2,"23":-50,...}'
W_json gives log W = sum c_l log l; pLogY_json gives p log Y = sum c_l log l (from p3_kummer_support.py).
Needs cypari2."""
import sys, json, cypari2
from fractions import Fraction
z, B, p, W, rel = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), json.loads(sys.argv[4]), json.loads(sys.argv[5])
import os
K = int(os.environ.get("P3K", 2))
pk = cypari2.Pari(); pk.allocatemem(6 * 10**9)
pk('a=10;b=3;c=9;')
pk('EtaM(d,L,m)=my(s=Mod(1,m)*eta(q+O(q^(ceil(L/d)+1)))); subst(s,q,q^d)+O(q^L)')
pk('revN(T,L)=my(Qs=t+O(t^2),k=2,Tp=deriv(T,q)); while(k<L, k=min(2*k,L); Qs=truncate(Qs)+O(t^k); Qs=Qs-(subst(T,q,Qs)-t)/subst(Tp,q,Qs)); Qs')
Mh, E = 2 * p**(K - 1), K * (p - 1); L = int((Mh * (p - 1) + 2 * E + 60) * 1.1) + 80
pk(f'm={p**K}; L={L}')
pk('E1=EtaM(1,L,m);E2=EtaM(2,L,m);E3=EtaM(3,L,m);E6=EtaM(6,L,m)')
pk('tq=q*E1^4*E6^8/(E2^8*E3^4); f0q=E2^6*E3/(E1^3*E6^2); xq=tq*(1-a*tq+c*tq^2)/(1-c*tq^2)^2; Fq=(1-c*tq^2)*f0q^2; gq=2*Fq*q*deriv(xq)')
pk(f'gv=Vec(gq); ff=Ser(vector(L-1,n,if(n%{p},gv[n]/n^2,0)),q)*q+O(q^L); qt=revN(tq,L); ft=subst(ff,q,qt)')
pk(f'u=vector({p}+1); u[1]=1; u[2]=b; for(n=1,{p}-1, u[n+2]=((a*n^2+a*n+b)*u[n+1]-c*n^2*u[n])/(n+1)^2); Hp=sum(n=0,{p}-1,u[n+1]*t^n)')
pk(f'G=ft*Hp^{Mh}*(1-c*t^2)^{E}+O(t^L); Pg=truncate(lift(G))')
assert int(pk('poldegree(Pg)')) < L - 50
pk(f'zz={z}; xt=t*(1-a*t+c*t^2)/(1-c*t^2)^2; Pt=1-4*a*xt+16*c*xt^2; st=sqrtint(1)*0+ (()->my(N=numerator(Pt),D=denominator(Pt)); issquare(N,&n1); issquare(D,&d1); n1/d1)()')
pk('Qz=denominator(zz)*t*(1-a*t+c*t^2)-numerator(zz)*(1-c*t^2)^2')
Wexpr = '(' + '+'.join(f'({c})*log({l}+O({p}^12))' for l, c in W.items()) + ')'
pk(f'T0=-({Wexpr})/{p}')
vals = []
for fa in pk(f'factorpadic(Qz,{p},{K+10})[,1]'):
    pk(f'fa={fa}; TT=Mod(t,fa)')
    pk(f'CC=2*c*{B}*zz*subst(Pg,t,TT)/(subst(Hp,t,TT)^{Mh}*(1-c*TT^2)^{E})/subst(st,t,TT); RR=lift(CC/T0)')
    vals.append(str(pk(f'[polcoef(RR,0,t)+O({p}^{K}), polcoef(RR,1,t)+O({p}^{K})]')))
logY = '(' + '+'.join(f'({c})*log({l}+O({p}^12))' for l, c in rel.items()) + f')/{p}'
zf = Fraction(z); Pz = 1 - 40*zf + 144*zf*zf
eps = int(pk(f'kronecker({Pz.numerator*Pz.denominator},{p})'))
pred = pk(f'1-{p}+({eps})*({logY})/({Wexpr})+O({p}^{K})')
print(json.dumps({'z': z, 'p': p, 'eps_p': eps, 'measured_C_over_T0 [Q_p part, t-part]': vals, 'predicted': str(pred), 'predicted_neg': str(pk(f'-({pred})'))}))
