\\ The twisted chain for Franel^4, Cooper 7 and AZ(14,6,192,-12): modular models.
\\ Run: gp -q -s 4G < scripts/outside_chain_models.gp > data/anomalous/outside/chain/models.log
\\ (1) eta models of the mirror maps, (2) the routes of thm:outside as identities of modular
\\ functions, (3) action of the involutions and their signs eps, (4) poles, (5) CM points of the nine series.
read("scripts/outside_chain_common.gp");
N=200;
E(d) = subst(eta(x+O(x^(N\d+2))), x, x^d) + O(x^(N+1));
rec = [famg([6,2,-64,4],N+5)[2], famg([13,4,-27,3],N+5)[2], famg([14,6,192,-12],N+5)[2]];
ok(a,b) = my(d=a-b); if(d==0, Str("agree to q^",N), Str("differ at q^",valuation(d,x)));
print("== (1),(2) models and routes, q-expansions to q^", N);
u = x*E(2)^4*E(10)^4/(E(1)^4*E(5)^4);
h = x*E(2)*E(10)^3/(E(1)^3*E(5)); t1 = h/(1+4*h);
xF = u/(1+4*u)^2;
print("Fr4  x = u/(1+4u)^2, u=eta2^4eta10^4/(eta1^4eta5^4), vs recurrence mirror map: ", ok(xF+O(x^N), rec[1]+O(x^N)));
print("Fr4  C-shape x = t(1-3t-4t^2)/(1+4t^2)^2, t=h/(1+4h), h=eta2eta10^3/(eta1^3eta5): ", ok(xF, t1*(1-3*t1-4*t1^2)/(1+4*t1^2)^2));
tL = 4*u/(1+4*u); print("Fr4  thm:outside parameter t=4u/(1+4u): t(1-t)/4 = x: ", ok(tL*(1-tL)/4, xF));
r5 = x*prod(n=1,N, (1-x^n+O(x^(N+1)))^(5*kronecker(n,5)));
print("Fr4  route to L5: t(1-t)^2/(4(1+t)^2) = x_L5(r5): ", ok(tL*(1-tL)^2/(4*(1+tL)^2), r5*(1-11*r5-r5^2)/(1+r5^2)^2));
v = x*E(7)^4/E(1)^4; xC = v/(1+13*v+49*v^2);
print("C7   x = v/(1+13v+49v^2), v=(eta7/eta1)^4, vs recurrence: ", ok(xC+O(x^N), rec[2]+O(x^N)));
tC = v/(2+13*v); print("C7   thm:outside parameter t=v/(2+13v): 2t(1-13t)/(1+27t^2) = x: ", ok(2*tC*(1-13*tC)/(1+27*tC^2), xC));
j = (1+240*sum(n=1,N,sigma(n,3)*x^n)+O(x^(N+1)))^3 / (x*E(1)^24);
print("C7   route to F_{1/6}: W(t) = 1/j: ", ok(2*tC*(1-13*tC)^7/((1+27*tC^2)*(1+464*tC+3403*tC^2)^3), 1/j));
T = x*E(1)*E(2)*E(6)^2*E(9)*E(18)/E(3)^6; xA = T*(1-7*T+12*T^2)/(1-12*T^2)^2;
print("AZ   C-shape x = T(1-7T+12T^2)/(1-12T^2)^2, T=eta1eta2eta6^2eta9eta18/eta3^6, vs recurrence: ", ok(xA+O(x^N), rec[3]+O(x^N)));
tA = 4*T*(1-3*T)/(1-12*T^2); print("AZ   thm:outside parameter t=4T(1-3T)/(1-12T^2): t(1-t)/4 = x: ", ok(tA*(1-tA)/4, xA));
r9 = -x*E(9)^3/E(1)^3;
print("AZ   route to L9: -t(1-t)^2/(4(1-3t)^2) = x_L9(r9): ", ok(-tA*(1-tA)^2/(4*(1-3*tA)^2), r9*(1-9*r9+27*r9^2)/(1-27*r9^2)^2));
\\ g from the models vs recurrence
th(s) = x*deriv(s);
gfrom(xx, ss) = 2*th(xx)^2/(xx*ss);
gF = gfrom(xF, (1+2*t1-4*t1^2)*(1-8*t1-4*t1^2)/(1+4*t1^2)^2);
gC = gfrom(xC, (1-49*v^2)/(1+13*v+49*v^2));
gA = gfrom(xA, (1-2*T)*(1-6*T)*(1-6*T+12*T^2)/(1-12*T^2)^2);
L = [[6,2,-64,4],[13,4,-27,3],[14,6,192,-12]]; GG=[gF,gC,gA];
{for(i=1,3, my(gr=famg(L[i],N+5)[4]); print("g = 2F theta_q x from model vs recurrence, family ",i,": ", ok(GG[i]+O(x^N), gr+O(x^N))));}
{print("s = sqrt(P(x)) from model: ", ok(((1+2*t1-4*t1^2)*(1-8*t1-4*t1^2)/(1+4*t1^2)^2)^2, 1-12*xF-64*xF^2), ", ",
  ok(((1-49*v^2)/(1+13*v+49*v^2))^2, 1-26*xC-27*xC^2), ", ", ok(((1-2*T)*(1-6*T)*(1-6*T+12*T^2)/(1-12*T^2)^2)^2, 1-28*xA+192*xA^2));}
\\ (3) involutions, numerically at a generic tau (50 digits)
\p 50
et(d, tau) = eta(d*tau, 1);
t10(tau) = my(hh=et(2,tau)*et(10,tau)^3/(et(1,tau)^3*et(5,tau))); hh/(1+4*hh);
u7(tau)  = (et(7,tau)/et(1,tau))^4;
t18(tau) = et(1,tau)*et(2,tau)*et(6,tau)^2*et(9,tau)*et(18,tau)/et(3,tau)^6;
act(M,tau) = (M[1,1]*tau+M[1,2])/(M[2,1]*tau+M[2,2]);
WQ(Q,NN) = { my(M=NN/Q); for(a=1,50, for(c=1,200, for(d=-30,30, my(r = Q*a*d - 1); if(r % (M*c)==0, return([Q*a, r/(M*c); NN*c, Q*d])))))};
XF(t)=t*(1-3*t-4*t^2)/(1+4*t^2)^2;
SF(t)=(1+2*t-4*t^2)*(1-8*t-4*t^2)/(1+4*t^2)^2;
XC(v)=v/(1+13*v+49*v^2);
SC(v)=(1-49*v^2)/(1+13*v+49*v^2);
XA(t)=t*(1-7*t+12*t^2)/(1-12*t^2)^2;
SA(t)=(1-2*t)*(1-6*t)*(1-6*t+12*t^2)/(1-12*t^2)^2;
tau0 = 0.123 + 0.71*I;
{
print("== (3) involutions: value of the model coordinate at gamma(tau0), and eps = s(gamma tau)/s(tau)");
my(t=t10(tau0));
foreach([2,5,10], Q, my(t2=t10(act(WQ(Q,10),tau0))); print("Fr4 W",Q,": t -> ", t2, "  x fixed: ", abs(XF(t2)-XF(t))<1e-40, "  eps=", round(real(SF(t2)/SF(t))), "  equals -1/(4t): ", abs(t2+1/(4*t))<1e-40));
my(v0=u7(tau0), v2=u7(act(WQ(7,7),tau0)));
print("C7  W7: v -> ", v2, "  x fixed: ", abs(XC(v2)-XC(v0))<1e-40, "  eps=", round(real(SC(v2)/SC(v0))), "  equals 1/(49v): ", abs(v2-1/(49*v0))<1e-40);
my(T0=t18(tau0), Tr=[1,1/3;0,1], Ti=[1,-1/3;0,1], W2=WQ(2,18), W9=WQ(9,18), A=Tr*W9*Ti);
foreach([["W2",W2],["W9",W9],["W18",WQ(18,18)],["A",A],["W2*A",W2*A],["A*W2",A*W2]], e, my(t2=t18(act(e[2],tau0)));
  print("AZ  ", e[1], ": T -> ", t2, "  x fixed: ", abs(XA(t2)-XA(T0))<1e-40, "  eps=", round(real(SA(t2)/SA(T0))), "  equals 1/(12T): ", abs(t2-1/(12*T0))<1e-40));
}
\\ (4) poles
fix(M) = my(a=M[1,1],b=M[1,2],c=M[2,1],d=M[2,2], r=polroots(c*'z^2+(d-a)*'z-b)); if(imag(r[1])>0, r[1], r[2]);
{
print("== (4) poles");
my(M=[2,-1;10,-4]); print("Fr4: W2 fixes tau=",fix(M),", t there = ", t10(fix(M)), " (pole of x at t=+-i/2; disc of tau: ", poldisc(10*'z^2-6*'z+1), ")");
my(M=[2,-1;7,-3]); print("C7: elliptic point of order 3 tau=",fix(M),", v there = ", u7(fix(M)), "; roots of 1+13v+49v^2: ", polroots(1+13*'v+49*'v^2));
my(M=[9,1;-90,-9]); print("AZ: W9 fixes tau=",fix(M),", T there = ", t18(fix(M)), " (1/sqrt12 = ", 1/sqrt(12), ")");
print("resultants pole/cusps: Fr4 ", polresultant(1+4*'t^2, 't*(1-3*'t-4*'t^2)), "  C7 ", polresultant(1+13*'v+49*'v^2, 'v), " (leading coeff 49)  AZ ", polresultant(1-12*'t^2, 't*(1-7*'t+12*'t^2)));
}
\\ (5) CM points of the nine series via q(z) (precision 60)
\p 60
{
print("== (5) CM points tau_z: q(z) from the mirror map, then lindep");
my(R = vector(3, i, famg(L[i], 300)), S = [[1,-1/20],[1,1/36],[1,1/196],[1,1/1296],[1,1/5776],[2,1/125],[3,1/36],[3,1/144],[3,1/2916]]);
for(k=1,#S, my(i=S[k][1], z=S[k][2], qx = serreverse(R[i][2]), q0 = subst(truncate(qx), x, z*1.), tau = log(q0)/(2*Pi*I), f = lindep([tau^2, tau, 1]));
  print(["Fr4","C7","AZ"][i], " z=", z, "  q=", q0, "  form ", f~, "  disc ", f[2]^2-4*f[1]*f[3]));
}
\q
