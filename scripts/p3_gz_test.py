"""(P3) test: depleted Eichler derivative at an ordinary CM point vs. Gross-Zagier numbers, family (10,3,9).

p-adic side (mod p^2, fast): theta Psi^flat = sum_{p not | n} a_n n^-2 q^n (g = 2 F theta_q x = sum a_n q^n), built from
  t = eta1^4 eta6^8/(eta2^8 eta3^4), f(t(q)) = eta2^6 eta3/(eta1^3 eta6^2), all series mod p^2, q(t) by Newton reversion;
  f*H(t)^{2p}(1-9t^2)^{2(p-1)} is a polynomial mod p^2; evaluate at the roots of x(t)=z in Q_p.
  Output: C/T0 mod p^2, C = 2cBz f(t_z)/sqrt(P(z)), T0 = -log_p(W)/p.
archimedean side: log Y = (2cBz/sqrt P(z)) * sum_{z' in T_p(tau_z), conductor p} V(z'), V = Re delta_{-2}(Psi - p0),
  evaluated after Gamma_0(6)^+ reduction (Atkin-Lehner signs W2 -, W3 +, W6 -), q-series of g from eta products;
  then lindep against log 3, log p and logs of Gross-Zagier-admissible primes.
Prediction (unfolding of 1 - VU at a Frobenius-fixed canonical lift):  C/T0 = 1 - p + log_p(Y)/log_p(W)  (mod p^2).

Results (2026-12-14):
  z=1/54  (tau=i/sqrt3, D=-12), p=13: 13 log Y = -12l2-64l3+80l5+14l11+9l17-40l23;            pred 1+10*13 = meas 1+10*13
  z=-1/12 (tau=(1+i)/2, D=-4),  p=13: 13 log Y = 24l2+40l11+44l23-40l107+32l251-28l311-16l443+8l491-4l503;
                                                                                         pred 1+12*13 = meas 1+12*13
  z=1/54, p=61: 61 log Y = 660l2-158l3+140l5+658l11-482l17+64l23+186l29+81l41+94l47+126l59+182l71-176l83-320l101-208l113;
                                                                                         pred 1+16*61 = meas 1+16*61
  In all three v_p(p log_p Y) = 3.  Pairs where a Hecke translate reduces below the pole height (Im 0.2887) are not computable
  with the q-series (e.g. z=-1/12 at p=37).
Usage (Claude Science kernel, cypari2):  padic_ratio(p, z, B, Wexpr);  arch_logY(z, B, p, prec, NT)
"""
import os, time, runpy
import cypari2
HERE = os.path.dirname(os.path.abspath(__file__))

def padic_ratio(p, z, B, Wexpr, K=2, M=None, E=None):
    pk = cypari2.Pari(); pk.allocatemem(6 * 10**9)
    pk('a=10;b=3;c=9;')
    pk('EtaM(d,L,m)=my(s=Mod(1,m)*eta(q+O(q^(ceil(L/d)+1)))); subst(s,q,q^d)+O(q^L)')
    pk('revN(T,L)=my(Qs=t+O(t^2),k=2,Tp=deriv(T,q)); while(k<L, k=min(2*k,L); Qs=truncate(Qs)+O(t^k); Qs=Qs-(subst(T,q,Qs)-t)/subst(Tp,q,Qs)); Qs')
    m = p**K; M = M or 2 * p**(K - 1); E = E or K * (p - 1); L = int((M * (p - 1) + 2 * E + 60) * 1.1) + 80   # H-exponent 2p^(K-1), pole order K(p-1)
    pk(f'm={m}'); pk(f'L={L}')
    pk('E1=EtaM(1,L,m);E2=EtaM(2,L,m);E3=EtaM(3,L,m);E6=EtaM(6,L,m)')
    pk('tq=q*E1^4*E6^8/(E2^8*E3^4); f0q=E2^6*E3/(E1^3*E6^2); xq=tq*(1-a*tq+c*tq^2)/(1-c*tq^2)^2; Fq=(1-c*tq^2)*f0q^2; gq=2*Fq*q*deriv(xq)')
    pk(f'gv=Vec(gq); ff=Ser(vector(L-1,n,if(n%{p},gv[n]/n^2,0)),q)*q+O(q^L)')   # Vec(gq)[n] = coeff of q^n
    pk('qt=revN(tq,L); ft=subst(ff,q,qt)')
    pk(f'u=vector({p}+1); u[1]=1; u[2]=b; for(n=1,{p}-1, u[n+2]=((a*n^2+a*n+b)*u[n+1]-c*n^2*u[n])/(n+1)^2); Hp=sum(n=0,{p}-1,u[n+1]*t^n)')
    pk(f'G=ft*Hp^{M}*(1-c*t^2)^{E}+O(t^L); Pg=truncate(lift(G)); dg=poldegree(Pg)')
    assert int(pk('dg')) < L - 50, 'not a polynomial mod p^K'
    pk(f'zz={z}'); pk('Qz=denominator(zz)*t*(1-a*t+c*t^2)-numerator(zz)*(1-c*t^2)^2; Pz=1-4*a*zz+16*c*zz^2')
    pk(f'sq=sqrt(Pz+O({p}^8)); T0=-({Wexpr})/{p}')
    out = []
    for T in pk(f'polrootspadic(Qz,{p},8)'):
        pk(f'TT={T}'); pk(f'CC=2*c*{B}*zz*subst(Pg,t,TT)/(subst(Hp,t,TT)^{M}*(1-c*TT^2)^{E})/sq')
        out.append(str(pk(f'CC/T0+O({p}^{K})')))
    return out

def arch_logY(z, B, p, prec=140, NT=1500):
    Gm = runpy.run_path(os.path.join(HERE, 'g3_archimedean_green.py')); pari = Gm['pari']
    GL = runpy.run_path(os.path.join(HERE, 'g3_green_lattice.py'))
    pari.set_real_precision(prec)
    pari('a=10;b=3;c=9;'); pari('Etaq(d,L)=subst(eta(q+O(q^(ceil(L/d)+1))),q,q^d)+O(q^L)'); pari(f'LL={NT}')
    pari('E1=Etaq(1,LL);E2_=Etaq(2,LL);E3_=Etaq(3,LL);E6=Etaq(6,LL)')
    pari('tq=q*E1^4*E6^8/(E2_^8*E3_^4); f0q=E2_^6*E3_/(E1^3*E6^2); xq=tq*(1-a*tq+c*tq^2)/(1-c*tq^2)^2; Fq=(1-c*tq^2)*f0q^2; gq=2*Fq*q*deriv(xq)')
    pari('Gv=concat([0],Vec(gq)); XT=subst(truncate(xq),q,X)')   # Gv[n+1] = coeff of q^n (E2/E3 convention)
    pari('p0=lfun(-3,2)/2'); pari('Vf(tt)=real(E2(tt)+(E3(tt)-p0)/(2*Pi*imag(tt)))')
    W = {Q: GL['wmat'](6, Q) for Q in (2, 3, 6)}; W[1] = (1, 0, 0, 1); EPS = {1: 1, 2: -1, 3: 1, 6: -1}
    reps = GL['coset_reps'](6, 60)
    act = lambda M, t: (M[0] * t + M[1]) / (M[2] * t + M[3])
    def best_move(t):
        best = (t.imag, (1, 0, 0, 1), None, 0, 1)
        for g in reps:
            w = act(g, t)
            for Q, M in W.items():
                n = -round(w.real) if M[2] == 0 else -round(w.real + M[3] / M[2])
                for dn in (-1, 0, 1):
                    u = act(M, w + n + dn)
                    if u.imag > best[0] + 1e-12: best = (u.imag, g, M, n + dn, EPS[Q])
        return best
    pari(f'zz={z}')
    pari('qz=(()->my(q=1.*zz); for(it=1,800, q=q-(subst(XT,X,q)-zz)/subst(deriv(XT),X,q)); q)(); tz=log(qz+0.*I)/(2*Pi*I); if(imag(tz)<0,tz=conj(tz))')
    pari(f'Pz=1-4*a*zz+16*c*zz^2; nrm=2*c*{B}*zz/sqrt(Pz); V0=Vf(tz); S=0')
    t = complex(pari('tz')); ims = []
    for j in [None] + list(range(p)):
        tt = p * t if j is None else (t + j) / p
        im, g, M, n, s = best_move(tt); ims.append(im)
        expr = f'{p}*tz' if j is None else f'(tz+{j})/{p}'
        pari(f'w=({g[0]}*({expr})+{g[1]})/({g[2]}*({expr})+{g[3]})+{n}')
        if M is not None: pari(f'w=({M[0]}*w+{M[1]})/({M[2]}*w+{M[3]})')
        pari(f'S=S+({s})*Vf(w)')
    pari('lam=nrm*(S-2*V0); LW=nrm*V0')
    return pari, min(ims)

def padic_ratio_quadratic(p, z, B, Wexpr, sqrtPz, K=2):
    """As padic_ratio, but the CM points t (roots of the quartic, factored over Q into quadratics) are taken in
    Q_p(sqrt disc) when disc is not a square mod p.  sqrtPz: exact sqrt(P(z)) when rational (e.g. '30/54' for z=1/54).
    Returns, for each root, [Q_p-part, sqrt-part, kronecker(disc,p)] of C/T0 (the sqrt-part must vanish)."""
    pk = cypari2.Pari(); pk.allocatemem(6 * 10**9)
    pk('a=10;b=3;c=9;')
    pk('EtaM(d,L,m)=my(s=Mod(1,m)*eta(q+O(q^(ceil(L/d)+1)))); subst(s,q,q^d)+O(q^L)')
    pk('revN(T,L)=my(Qs=t+O(t^2),k=2,Tp=deriv(T,q)); while(k<L, k=min(2*k,L); Qs=truncate(Qs)+O(t^k); Qs=Qs-(subst(T,q,Qs)-t)/subst(Tp,q,Qs)); Qs')
    M, E = 2 * p**(K - 1), K * (p - 1); L = int((M * (p - 1) + 2 * E + 60) * 1.1) + 80
    pk(f'm={p**K}'); pk(f'L={L}')
    pk('E1=EtaM(1,L,m);E2=EtaM(2,L,m);E3=EtaM(3,L,m);E6=EtaM(6,L,m)')
    pk('tq=q*E1^4*E6^8/(E2^8*E3^4); f0q=E2^6*E3/(E1^3*E6^2); xq=tq*(1-a*tq+c*tq^2)/(1-c*tq^2)^2; Fq=(1-c*tq^2)*f0q^2; gq=2*Fq*q*deriv(xq)')
    pk(f'gv=Vec(gq); ff=Ser(vector(L-1,n,if(n%{p},gv[n]/n^2,0)),q)*q+O(q^L); qt=revN(tq,L); ft=subst(ff,q,qt)')
    pk(f'u=vector({p}+1); u[1]=1; u[2]=b; for(n=1,{p}-1, u[n+2]=((a*n^2+a*n+b)*u[n+1]-c*n^2*u[n])/(n+1)^2); Hp=sum(n=0,{p}-1,u[n+1]*t^n)')
    pk(f'G=ft*Hp^{M}*(1-c*t^2)^{E}+O(t^L); Pg=truncate(lift(G))')
    assert int(pk('poldegree(Pg)')) < L - 50
    pk(f'zz={z}'); pk('Qz=denominator(zz)*t*(1-a*t+c*t^2)-numerator(zz)*(1-c*t^2)^2')
    pk(f'T0=-({Wexpr})/{p}; sq={sqrtPz}')
    res = []
    for fac in pk('factor(Qz)[,1]'):
        pk(f'fa={fac}; A2=polcoef(fa,2,t); B1=polcoef(fa,1,t); disc=B1^2-4*A2*polcoef(fa,0,t)')
        for sgn in (1, -1):
            pk(f'TT=Mod(((-B1)+({sgn})*s)/(2*A2)*(1+O({p}^{K+8})), s^2-disc)')
            pk(f'CC=2*c*{B}*zz*subst(Pg,t,TT)/(subst(Hp,t,TT)^{M}*(1-c*TT^2)^{E})/sq; RR=lift(CC/T0)')
            res.append(str(pk(f'[polcoef(RR,0,s)+O({p}^{K}), polcoef(RR,1,s)+O({p}^{K}), kronecker(disc,{p})]')))
    return res
