import sys; sys.path.insert(0,'.')
from fractions import Fraction as Fr
import h1_frobenius as H
def vp(x,p): return H.vp(x,p)
for name,abc in [('6A',(7,2,-8)),('L8',(12,4,32)),('(10,3,9)',(10,3,9))]:
    for p in (7,11):
        K=4
        r=H.r_coeffs(*abc,3*p,K)            # r_n(v)
        rp=H.r_coeffs(*abc,3*p,K,scale=p)   # r_n(p v)
        # r_k(p(m+v)) as series in v: substitute v -> m+v in r_k(p w): need r_k(p w) as polynomial-ish; compute via recurrence with shift
        out=[]
        for m in (1,2):
            for k in range(0,p):
                # r_k(p(m+v)): recurrence in n with n+p(m+v)
                rk=H.r_coeffs(*abc,k+1,K,scale=p) if False else None
                # direct: build r_j(p*(m+v)) using the recurrence with n -> n + p*m + p*v? Not the same: r_k(w) uses n+w.
                # we compute r_k(w) at w = p(m+v) by recurrence with offset w0=p*m and scale p
                def rshift(kk,off):
                    a,b,c=abc
                    def mulv(P,Q):
                        R=[Fr(0)]*K
                        for i in range(K):
                            for j in range(K-i): R[i+j]+=P[i]*Q[j]
                        return R
                    def invv(P):
                        R=[Fr(0)]*K; R[0]=1/P[0]
                        for q in range(1,K): R[q]=-sum(P[i]*R[q-i] for i in range(1,q+1))/P[0]
                        return R
                    lin=lambda n0:[Fr(n0),Fr(p)]+[Fr(0)]*(K-2)
                    rr=[[Fr(1)]+[Fr(0)]*(K-1)]
                    for n in range(1,kk+1):
                        w=lin(n+off); w1=lin(n-1+off)
                        q=[a*x for x in mulv(w1,w1)]; q=[q[i]+a*w1[i] for i in range(K)]; q[0]+=b
                        t1=mulv([Fr(2*(2*(n+off)-1)),Fr(4*p)]+[Fr(0)]*(K-2),q)
                        prev=rr[n-1]; prev2=rr[n-2] if n>=2 else [Fr(0)]*K
                        s2=[4*x for x in mulv(w1,w1)]; s2[0]-=1
                        t2=[4*c*x for x in mulv(w1,s2)]
                        rhs=[mulv(t1,prev)[i]-mulv(t2,prev2)[i] for i in range(K)]
                        rr.append(mulv(rhs,invv(mulv(mulv(w,w),w))))
                    return rr[kk]
                lhs=rp[m*p+k]
                prod=[sum(r[m][i]*rshift(k,p*m)[j-i] for i in range(j+1)) for j in range(K)]
                dif=[lhs[j]-prod[j] for j in range(K)]
                out.append(min(vp(x,p) for x in dif))
        print(name,p,'min v_p of r_{mp+k}(pv)-r_m(v) r_k(p(m+v)) over m=1,2, k<p:',min(out), ' first few:',out[:8])
