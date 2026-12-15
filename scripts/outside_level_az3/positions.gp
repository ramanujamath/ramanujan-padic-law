L=[16*w^8 + 224*w^7 + 64*w^6 + 32*w^5 + 196*w^4 - 16*w^3 + 16*w^2 - 28*w + 1, 16*w^8 + 1088*w^7 + 64*w^6 + 32*w^5 + 952*w^4 - 16*w^3 + 16*w^2 - 136*w + 1, 16*w^8 + 23264*w^7 + 64*w^6 + 32*w^5 + 20356*w^4 - 16*w^3 + 16*w^2 - 2908*w + 1];
{for(i=1,3, my(cp=polcompositum(L[i],2*w^2-2*w-1,1)[1], Rc=cp[1], at=cp[2], bt=cp[3]);
  my(F=factorpadic(Rc,3,60)[,1]); print("ser ",i,": ",#F," places");
  for(j=1,#F, my(h=F[j]/pollead(F[j]),k=poldegree(h),hy=subst(truncate(h),w,y), emb(E)=subst(lift(E),w,Mod(y,hy)), a=emb(at), b=emb(bt));
    print("   deg ",k," ord(w_tau-w_u)=",valuation(norm(a-b),3)/k," ord(eps_tau)=",valuation(norm(a+1),3)/k)));}
