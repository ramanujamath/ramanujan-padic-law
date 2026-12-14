\\ The sign part of S_4 for Franel^4 (Gamma_0(10)), Cooper 7 (Gamma_0(7)), AZ (Gamma_0(18), group <W2,A>).
\\ Run: gp -q -s 2G < scripts/outside_chain_cusp.gp > data/anomalous/outside/chain/cusp.log
\\ Matrices of the slash action on a basis (mfslashexpansion), then the eps-projector.
\p 60
WQ(Q,N) = { my(M=N/Q); for(a=1,50, for(c=1,200, for(d=-30,30, my(r = Q*a*d - 1); if(r % (M*c)==0, return([Q*a, r/(M*c); N*c, Q*d])))))};
setup(N) = {
  my(mf=mfinit([N,4],1), B=mfbasis(mf), d=#B, n=60, E=matrix(n,d,i,j,mfcoefs(B[j],n)[i+1]));
  [mf, B, d, n, E];
}
tob(S, v) = matsolve(S[5][1..S[3],], v[1..S[3]]~);
slash(S, g) = { my(M = matrix(S[3],S[3])); for(j=1,S[3], my(A, s = mfslashexpansion(S[1], S[2][j], g, S[4], 0, &A)); if(A[2]!=1, error("width")); M[,j] = tob(S, vector(S[4],i,s[i+1]))); M };
{
\\ Franel^4: eps = (+,-,-) on (W2, W5, W10)
my(S = setup(10), Id = matid(S[3]), a = slash(S, WQ(2,10)), b = slash(S, WQ(5,10)), c = slash(S, WQ(10,10)), P);
P = (Id + a - b - c)/4;
print("Gamma_0(10): dim S_4 = ", S[3], ", newforms ", mfdim(mfinit([10,4],0)), ";  W2,W5,W10 eigenvalues: ", round(real(polroots(charpoly(a)))), " ", round(real(polroots(charpoly(b)))), " ", round(real(polroots(charpoly(c)))));
print("  eps-projector (1+W2-W5-W10)/4: |P|^2 = ", norml2(P));
\\ Cooper 7: eps(W7) = -1
my(S = setup(7), Id = matid(S[3]), w = slash(S, WQ(7,7)));
print("Gamma_0(7): dim S_4 = ", S[3], ";  W7 = ", round(real(w)), ";  (1-W7)/2: |P|^2 = ", norml2((Id-w)/2));
\\ AZ: dihedral group <a=W2, b=A>, eps(a)=eps(b)=-1
my(S = setup(18), d=S[3], Id = matid(d), a = slash(S, WQ(2,18)), w9 = slash(S, WQ(9,18)), z3 = exp(2*Pi*I/3), MT = matrix(d,d), b, P);
for(j=1,d, MT[,j] = tob(S, vector(S[4],i, S[5][i,j]*z3^i)));
b = MT^-1*w9*MT;
P = (Id - a - b + a*b + b*a - a*b*a - b*a*b + a*b*a*b)/8;
print("Gamma_0(18): dim S_4 = ", d, ", newforms ", mfdim(mfinit([18,4],0)), ";  |(ab)^2-W9|^2 = ", norml2((a*b)^2-w9), ", |(ab)^4-1|^2 = ", norml2((a*b)^4-Id));
print("  eps-projector over <W2,A> = D4: |P|^2 = ", norml2(P));
\\ nebentypus pieces on X_1(10), X_1(7): killed by averaging over diamonds (eps trivial there)
print("Gamma_1(10) S_4 dim ", mfdim([10,4,-1],1), " = Gamma_0(10) part ", mfdim([10,4],1), " + chi_5 part ", mfdim([10,4,Mod(9,10)],1)+mfdim([10,4,Mod(3,10)],1), " (chi(3) = -1 or of order 4)");
print("Gamma_1(7) S_4 dim ", mfdim([7,4,-1],1), " = Gamma_0(7) part ", mfdim([7,4],1), " + nontrivial even characters (order 3)");
}
\q
