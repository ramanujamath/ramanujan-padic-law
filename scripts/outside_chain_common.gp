\\ (n+1)^3 u_{n+1} = (2n+1)(a n^2+a n+b) u_n - n(c n^2+d) u_{n-1}; Frobenius at e: values and e-derivatives
fam(a,b,c,d,N) = {
  my(V = vector(N+1), Dv = vector(N+1), n, A0, A1, B0, B1, L0, L1, r0, r1, pv, pd);
  V[1] = 1; Dv[1] = 0;
  for(n=0, N-1,
    A0 = (2*n+1)*(a*n^2+a*n+b); A1 = 2*(a*n^2+a*n+b) + (2*n+1)*(2*a*n+a);
    B0 = n*(c*n^2+d); B1 = (c*n^2+d) + n*2*c*n;
    L0 = (n+1)^3; L1 = 3*(n+1)^2;
    pv = if(n==0, 0, V[n]); pd = if(n==0, 0, Dv[n]);
    r0 = A0*V[n+1] - B0*pv; r1 = A1*V[n+1] + A0*Dv[n+1] - B1*pv - B0*pd;
    V[n+2] = r0/L0; Dv[n+2] = (r1 - V[n+2]*L1)/L0);
  my(F0 = Ser(V, x), G = Ser(Dv, x));
  my(qx = x*exp(G/F0), xq = serreverse(qx), Fq = subst(F0, x, xq));
  [F0, xq, Fq];
}
famg(v, N) = {
  my(r = fam(v[1],v[2],v[3],v[4],N), xq = r[2], Fq = r[3], thx = x*deriv(xq,x));
  [r[1], xq, Fq, 2*Fq*thx, thx];
}
