\\ Task F: exact checks for the five C-families (6A, L5, L8, (17,6,72), L9) and (10,3,9).
\\ x(t) = t(1-at+ct^2)/(1-ct^2)^2, P(x) = 1-4ax+16cx^2, sqrtP := N(t)/(1-ct^2)^2 with N = numerator of x'(t), N(0) = 1.
\\ (1) numerator(P(x(t))) = N(t)^2, so sqrtP is a rational function of t;
\\ (2) iota: t -> 1/(ct) fixes x and sqrtP (sign +); its fixed points are the poles ct^2 = 1;
\\ (3) the swapping involutions fix x and change the sign of sqrtP;
\\ (4) Res(1-ct^2, 1-at+ct^2): primes where a pole meets a cusp.
\\ The Moebius actions of the modular involutions on t were identified numerically to 60 digits from the eta quotients
\\ (tau' coordinates, tau' = tau + 1/2 for (17,6,72) and L9); here they are checked exactly as maps of the t-line.
\\ Usage: gp -q scripts/families_al.gp
fams=[["(10,3,9)",10,9],["6A",7,-8],["L5",11,-1],["L8",12,32],["(17,6,72)",17,72],["L9",9,27]];
xs(a,c)=t*(1-a*t+c*t^2)/(1-c*t^2)^2;
sq(a,c)={my(N=numerator(deriv(xs(a,c),t)));N=N/polcoef(N,0);N/(1-c*t^2)^2};
{for(i=1,#fams,my(nm=fams[i][1],a=fams[i][2],c=fams[i][3],x=xs(a,c),sP=sq(a,c),Px=numerator(1-4*a*x+16*c*x^2),N=numerator(sP));
  if(Px!=N^2*polcoef(Px,0), error(nm," P not a square"));
  if(subst(x,t,1/(c*t))!=x || subst(sP,t,1/(c*t))!=sP, error(nm," iota"));
  print(nm,": P(x(t)) = N(t)^2/(1-ct^2)^4 ok; iota t->1/(ct) fixes x and sqrtP; Res(1-ct^2,1-at+ct^2) = ",
   factor(polresultant(1-c*t^2,1-a*t+c*t^2))))}
chk(nm,a,c,W)={my(x=xs(a,c),sP=sq(a,c),e1=simplify(subst(x,t,W)-x),e2=simplify(subst(sP,t,W)/sP));
 if(e1!=0||e2!=-1,error(nm," swap check failed"));print(nm,": x o W = x, sqrtP o W = -sqrtP")};
chk("(10,3,9) W2",10,9,(1-t)/(1-9*t)); chk("(10,3,9) W6",10,9,(1-9*t)/(9*(1-t)));
chk("6A W3",7,-8,(t+1)/(8*t-1)); chk("6A W6",7,-8,(1-8*t)/(8*(t+1)));
chk("L8 W8",12,32,(1-8*t)/(8*(1-4*t))); chk("L8 W8.m",12,32,(1-4*t)/(4*(1-8*t)));
chk("(17,6,72) W2",17,72,(1-8*t)/(8*(1-9*t))); chk("(17,6,72) W3",17,72,(1-9*t)/(9*(1-8*t)));
r3=quadgen(-12); be=(1-r3/3)/6;  \\ r3 = sqrt(-3)
chk("L9 A",9,27,(-t+be)/(1-27*be*t)); chk("L9 B",9,27,(-t+conj(be))/(1-27*conj(be)*t));
r5=quadgen(20); be5=(5*r5-11)/2;  \\ r5 = sqrt(5)
chk("L5 W5",11,-1,(-t+be5)/(be5*t+1)); chk("L5 W5<2>",11,-1,(-t+conj(be5))/(conj(be5)*t+1));
quit;
