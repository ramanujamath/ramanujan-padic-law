\\ Line pencil through Obar on the Kummer cubic x2^3 + A x2 z^2 + B z^3 = u^6 (x1^3 + A x1 z^2 + B z^3):
\\ the line la = xx*lT (lT = tangent at O = (1:u^2:0), la = line through Obar and (0:1:0)) meets the cubic
\\ in Obar and two points t = X2/X1 with CUB_a2 t^2 + CUB_a1 t + CUB_a0 = 0.  Then w = 2 CUB_a2 t + CUB_a1
\\ satisfies w^2 = CUB_a1^2 - 4 CUB_a2 CUB_a0 (a cubic in xx), a Weierstrass model with origin O.
CUB_a2(A,B,u,xx) = (u^2 - u + 1)*(u^2 + u + 1)*(A*xx^2 + B^2*u^8 + 2*B^2*u^6 + 3*B^2*u^4 + 2*B^2*u^2 + B^2 - u^2*xx^3 + xx^3);
CUB_a1(A,B,u,xx) = u^2*(u^2 - u + 1)*(u^2 + u + 1)*(-2*A^2*u^2*xx - 2*A^2*xx + 2*A*u^4*xx^2 - 4*A*xx^2 + B^2*u^8 + 2*B^2*u^6 + 3*B^2*u^4 + 2*B^2*u^2 + B^2 + 2*u^2*xx^3 - 2*xx^3);
CUB_a0(A,B,u,xx) = u^4*(u^2 - u + 1)*(u^2 + u + 1)*(A^3*u^4 + 2*A^3*u^2 + A^3 - A^2*u^6*xx - A^2*u^4*xx + 3*A^2*u^2*xx + 3*A^2*xx - 2*A*u^4*xx^2 + 3*A*xx^2 + B^2*u^8 + 2*B^2*u^6 + 3*B^2*u^4 + 2*B^2*u^2 + B^2 - u^2*xx^3 + xx^3);
Wpt(S,u0,P,k3) = { my(A=S[3],B=S[4],Ob,lT,la,xv,tv); Ob = [-B*(1+u0^2+u0^4), -B*u0^2*(1+u0^2+u0^4), A*u0^2*(1+u0^2)]; P = pnorm(P); lT = P[2]-u0^2*P[1]; la = Ob[3]*P[1]-Ob[1]*P[3]; if(lT==0, return([0])); xv = la/lT; tv = P[2]/P[1]; [k3*xv, k3*(2*CUB_a2(A,B,u0,xv)*tv + CUB_a1(A,B,u0,xv))] }
