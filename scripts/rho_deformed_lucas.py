"""Checks, for C-families v_n = binom(2n,n)u_n, the v-deformed digit congruences behind (rho):
 (J_v)  beta_{mp}(pv) == beta_m(v)                                   mod (p^3, v^3)
 (L1_v) rho_{mp}(pv)  == rho_m(v) + (m+v)^2 (u_p-u_1) rho_{m-1}(v)    mod (p^3, v^3)
 (B_v)  r_{mp-1}(pv)  == -eps_p p (2m+2v-1) r_{m-1}(v)                mod (p^2, v^3)
 (rho') r_{mp+k}(pv)  == r_m(v) r_k(p(m+v)) + 2(u_p-u_1)(m+v)(2m+2v-1) R_k r_{m-1}(v)/p^2 * p^2  mod (p^3, v^3)
for 1 <= m <= M and 0 <= k < p. With the exact identity
  sum_j Phi_0j(x) sum_m (m+v)^j r_m(v) x^{pm} == sum_n r_n(pv) x^n   mod v^3
(Proposition rhored of the draft), (rho') gives (rho) in degrees < (M+1)p.
Here r_n(v), rho_n(v), beta_n(v) are the Frobenius-deformed sequences (n -> n+v), as truncated power series in v.
Usage: python3 scripts/rho_deformed_lucas.py [maxp] [M]"""
import sys
from fractions import Fraction as F
TRIPLES=[(7,2,-8),(10,3,9),(11,3,-1),(12,4,32),(9,3,27),(17,6,72),(1,0,-16),(2,1,1),(6,2,-16)]
V=3  # truncate mod v^3
def smul(a,b): return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(V)]
def sinv(a):
    r=[F(0)]*V; r[0]=1/a[0]
    for k in range(1,V): r[k]=-sum(a[i]*r[k-i] for i in range(1,k+1))/a[0]
    return r
def lin(c0,c1): return [F(c0),F(c1)]+[F(0)]*(V-2)   # c0 + c1 v
def deformed(a,b,c,N,scale):
    """rho_n(scale*v), beta_n(scale*v), n<=N, as v-series"""
    rho=[[F(1)]+[F(0)]*(V-1)]; prev=[F(0)]*V; beta=[[F(1)]+[F(0)]*(V-1)]
    for n in range(1,N+1):
        t=lin(n,scale); tm=lin(n-1,scale)
        t2=smul(t,t); tm2=smul(tm,tm)
        coef=[a*t2[i]-a*t[i]+(b if i==0 else 0) for i in range(V)]
        num=[x-y for x,y in zip(smul(coef,rho[-1]),smul([c*q for q in tm2],prev))]
        new=smul(num,sinv(t2)); prev=rho[-1]; rho.append(new)
        beta.append(smul(beta[-1],smul([2*q for q in lin(2*n-1,2*scale)],sinv(t))))
    return rho,beta
def val(x,p):
    if x==0: return 99
    n,d=x.numerator,x.denominator; v=0
    while n%p==0: n//=p; v+=1
    while d%p==0: d//=p; v-=1
    return v
def ok(series,p,e): return all(val(x,p)>=e for x in series)
def run(maxp,M):
    from sympy import primerange
    tot=bad=0
    for (a,b,c) in TRIPLES:
        for p in primerange(5,maxp):
            if c%p==0: continue
            N=(M+1)*p
            rp,bp=deformed(a,b,c,N,p); r1,b1=deformed(a,b,c,M+1,1)
            R=[smul(x,y) for x,y in zip(rp,bp)]; R1=[smul(x,y) for x,y in zip(r1,b1)]
            up,u1=rp[p][0],rp[1][0]; D=up-u1
            if val(D,p)<2: continue

            # u_{p-1} mod p
            ups=deformed(a,b,c,p-1,1)[0][p-1][0]
            vpm1=R[p-1][0]
            # R_k = alpha v_k - 4c eps s_k  where s_k from rational solution (s0=0,s1=1)
            s=[F(0),F(1)]
            for n in range(2,p):
                m=n-1; s.append((2*(2*n-1)*(a*m*m+a*m+b)*s[-1]-4*c*m*(4*m*m-1)*s[-2])/F(n**3))
            vk=[R1x for R1x in [x[0] for x in deformed(a,b,c,p-1,0)[0]]]
            bk=[x[0] for x in deformed(a,b,c,p-1,0)[1]]
            vk=[x*y for x,y in zip(vk,bk)]
            alpha=2*D/p**2
            for m in range(1,M+1):
                tot+=4
                d1=[x-y for x,y in zip(bp[m*p],b1[m])]
                if not ok(d1,p,3): bad+=1; print('J_v fails',a,b,c,p,m)
                d2=[x-y-D*z for x,y,z in zip(rp[m*p],r1[m],smul(smul(lin(m,1),lin(m,1)),r1[m-1]))]
                if not ok(d2,p,3): bad+=1; print('L1_v fails',a,b,c,p,m,[val(x,p) for x in d2])
                d3=[x+ups*p*y for x,y in zip(R[m*p-1],smul(lin(2*m-1,2),R1[m-1]))]
                if not ok(d3,p,2): bad+=1; print('B_v fails',a,b,c,p,m,[val(x,p) for x in d3])
                # rho' for all k
                okk=True
                # compute r_k(p(m+v)) by running recurrence with shift pm + pv
                rho_s=[[F(1)]+[F(0)]*(V-1)]; prev=[F(0)]*V; beta_s=[[F(1)]+[F(0)]*(V-1)]
                for n in range(1,p):
                    t=lin(n+p*m,p); tm=lin(n-1+p*m,p); t2=smul(t,t); tm2=smul(tm,tm)
                    coef=[a*t2[i]-a*t[i]+(b if i==0 else 0) for i in range(V)]
                    num=[x-y for x,y in zip(smul(coef,rho_s[-1]),smul([c*q for q in tm2],prev))]
                    new=smul(num,sinv(t2)); prev=rho_s[-1]; rho_s.append(new)
                    beta_s.append(smul(beta_s[-1],smul([2*q for q in lin(2*(n+p*m)-1,2*p)],sinv(t))))
                for k in range(p):
                    rk=smul(rho_s[k],beta_s[k])
                    Rk=alpha*vk[k]-4*c*ups*s[k]
                    rhs=smul(R1[m],rk)
                    extra=smul(smul(lin(m,1),lin(2*m-1,2)),R1[m-1])
                    rhs=[x+p**2*Rk*y for x,y in zip(rhs,extra)]
                    dd=[x-y for x,y in zip(R[m*p+k],rhs)]
                    if not ok(dd,p,3): okk=False; print("rho' fails",a,b,c,p,m,k,[val(x,p) for x in dd]); break
                if not okk: bad+=1
    print('checks',tot,'failures',bad)
if __name__=='__main__':
    run(int(sys.argv[1]) if len(sys.argv)>1 else 30, int(sys.argv[2]) if len(sys.argv)>2 else 3)
