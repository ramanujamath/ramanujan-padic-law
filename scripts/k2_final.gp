K2_RELS_ONLY = 0;
K2_LAST = 0;
\\ k2_final.gp -- upper bound for #K_2 O_F, F = Q(sqrt(-d)), from a set S0 of prime
\\ ideals with K_2 O_F inside K_2^{S0} F.
\\
\\ M = (symbols on an S0-unit basis)/(Steinberg + torsion relations) ->> K_2^{S0} F,
\\ K_2 O_F = ker(tame: K_2^{S0} F -> (+)_{v in S0} k(v)^*), so
\\      #K_2 O_F <= #ker(tame | M) = #M / #tame(M).
\\ Coordinates: (i,j), i<j<=r : {u_i,u_j};  (i,0): {u_i,-1};  (0,0): {-1,-1}.

famval(nf, fa, P) =
{
  if(type(fa) != "t_MAT", return(nfeltval(nf, fa, P)));
  sum(k = 1, #fa~, fa[k,2] * nfeltval(nf, fa[k,1], P));
}

k2_coords(r) =
{
  my(C = Map(), n = 0);
  for(i = 1, r, for(j = i+1, r, n++; mapput(C, [i,j], n)));
  for(i = 1, r, n++; mapput(C, [i,0], n));
  n++; mapput(C, [0,0], n);
  [C, n];
}

\\ symbol {x,y} for exponent vectors e,f on (u_1..u_r, -1)
k2_symvec(e, f, r, C, N) =
{
  my(v = vector(N), R1 = r+1, c);
  for(i = 1, R1, if(e[i], for(j = 1, R1, if(f[j],
     c = e[i]*f[j];
     if(i <= r && j <= r,
        if(i < j, v[mapget(C,[i,j])] += c,
           if(i > j, v[mapget(C,[j,i])] -= c, v[mapget(C,[i,0])] += c)),
        if(i <= r, v[mapget(C,[i,0])] += c,
           if(j <= r, v[mapget(C,[j,0])] += c, v[mapget(C,[0,0])] += c)))))));
  v;
}

k2_expo(bnf, x, U, r) =
{
  my(e = bnfisunit(bnf, x, U));
  concat(vector(r, k, e[k]), [lift(e[r+1]) % 2]);
}

\\ S: vector of prime ideals.  T: vector of triples [a,b,c] with a+b=c, all S-units.
\\ Returns [orderM, orderImage, bound, rankM, N, r].
k2_bound(bnf, S, T) =
{
  my(U = bnfunits(bnf, S), u, r, CN, C, N, rows, ea, eb, ec, M, H, ordM, D, mods, q, modpr, pi, g, al, lam, x, col, A, Hi, ordIm);
  u = U[1]; r = #u - 1;
  CN = k2_coords(r); C = CN[1]; N = CN[2];
  rows = List();
  for(i = 1, r, my(w = vector(N)); w[mapget(C,[i,0])] = 2; listput(rows, w));
  my(w0 = vector(N)); w0[mapget(C,[0,0])] = 2; listput(rows, w0);
  for(t = 1, #T,
    if(T[t][1] + T[t][2] != T[t][3], error("bad triple ", t));
    ea = k2_expo(bnf, T[t][1], U, r); eb = k2_expo(bnf, T[t][2], U, r); ec = k2_expo(bnf, T[t][3], U, r);
    listput(rows, k2_symvec(ea - ec, eb - ec, r, C, N)));
  M = matrix(#rows, N, i, j, rows[i][j]);
  if(K2_RELS_ONLY, ordM = 0,
    H = mathnf(M~);
    if(#H < N, return([0, 0, 0, #H, N, r]));
    ordM = abs(matdet(H)));
  \\ tame symbol matrix: N x #S, entries are discrete logs mod q_v - 1
  D = matrix(N, #S); mods = vector(#S);
  for(k = 1, #S,
    my(P = S[k]);
    q = idealnorm(bnf, P); mods[k] = q - 1;
    modpr = nfmodprinit(bnf, P);
    pi = P.gen[2]; if(nfeltval(bnf, pi, P) != 1, pi = P.p);
    if(nfeltval(bnf, pi, P) != 1, error("no uniformizer"));
    g = ffprimroot(nfmodpr(bnf, y, modpr));
    al = vector(r, i, famval(bnf, u[i], P));
    lam = vector(r, i,
      x = nfmodpr(bnf, matconcat([u[i]; Mat([pi, -al[i]])]), modpr);
      fflog(x, g));
    my(h = (q-1)/2);
    for(i = 1, r, for(j = i+1, r,
      D[mapget(C,[i,j]), k] = (al[i]*al[j]*h + al[j]*lam[i] - al[i]*lam[j]) % (q-1)));
    for(i = 1, r, D[mapget(C,[i,0]), k] = (al[i]*h) % (q-1));
    D[mapget(C,[0,0]), k] = 0;
  );
  \\ image of Z^N in A = (+) Z/(q_v - 1): index of <rows of D, (q_v-1) e_v> in Z^#S
  A = matconcat([D; matdiagonal(mods)]);
  Hi = mathnf(A~);
  ordIm = prod(k = 1, #mods, mods[k]) / abs(matdet(Hi));
  K2_LAST = [M, D, mods];
  if(K2_RELS_ONLY, return([0, ordIm, 0, 0, N, r]));
  [ordM, ordIm, ordM / ordIm, #H, N, r];
}
