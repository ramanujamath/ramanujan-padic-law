"""G3, nondegenerate archimedean test: family (10,3,9) at x0 = 1/100 (tau0 = i/sqrt2), pole of x at disc -3.
g = x h = F * theta_q x (weight 4, meromorphic). Higher-Green-type value at tau0:
   T = theta^{-2} g (tau0) + theta^{-3} g (tau0)/(2 pi y0)      (delta_{-2} of the triple Eichler integral),
and the same quantity T_f for the weight-4 newform f of level 6 (the cusp obstruction).  PSLQ of T against logs of
small units/primes (and T_f).  Usage: python3 g3_green_test.py"""
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2 * 10 ** 9); pari.set_real_precision(90)
a, b, c, NT = 10, 3, 9, 70
pari(f'a={a}; b={b}; c={c}; NT={NT};')
pari('u=vector(NT+1); u[1]=1; u[2]=b; for(k=1,NT-1, u[k+2]=((a*k^2+a*k+b)*u[k+1]-c*k^2*u[k])/(k+1)^2);')
pari("s=vector(NT+1,k,binomial(2*k-2,k-1)*u[k]); F=Ser(s,'X);")
# second Frobenius solution from the operator theta^3 - X P1(theta) - X^2 P2(theta) found by levels_scan.guess_ode
import levels_scan as L
S, P = L.setup(a, b, c, K=NT + 1)
pari("G = Ser(Gv, 'X); F = Ser(S~, 'X);")
pari("q = X*exp(G/F); xq = serreverse(q); xq = subst(xq,'X,'q); Fq = subst(F,'X,xq); g = Fq*'q*deriv(xq,'q);")
print('g q-expansion starts:', pari("Vec(g)[1..8]"))
pari("tau0 = I/sqrt(2); y0 = imag(tau0); q0 = exp(2*Pi*I*tau0);")
print('x(q0) =', pari("subst(truncate(xq),'q,q0)"), ' (expect 1/100)')
pari("eich(ser,m) = my(v=Vec(ser), val=valuation(ser,'q)); sum(n=1,#v, my(e=n-1+val); if(e>0, v[n]*q0^e/e^m, 0));")
pari("T = eich(g,2) + eich(g,3)/(2*Pi*y0);")
pari("f = Ser(mfcoefs(mfeigenbasis(mfinit([6,4],0))[1], NT), 'q)/'q*'q; T_f = eich(f,2) + eich(f,3)/(2*Pi*y0);")
print('T   =', pari('T')); print('T_f =', pari('T_f'))
basis = "[real(T), 1, log(2), log(3), log(1+sqrt(2)), log(2+sqrt(3)), log(5+2*sqrt(6)), log(2)/Pi^2, log(3)/Pi^2, log(1+sqrt(2))/Pi^2, log(2+sqrt(3))/Pi^2, 1/Pi^2]"
print('PSLQ (logs):', pari(f'lindep({basis}, 60)'))
print('PSLQ (logs + T_f):', pari(f'lindep(concat({basis}, [real(T_f)]), 60)'))
