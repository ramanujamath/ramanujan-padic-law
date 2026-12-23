import sys; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','leg_hatY'))
from fractions import Fraction as Fr
from yhat_modp import D, md, SER, yhat_direct
GOOD={'Leg32':(64,lambda t:8*(2*t+1)*(2*t+1)*(2*t+1)),'Leg54':(108,lambda t:6*(2*t+1)*(3*t+1)*(3*t+2))}
def pieces(ser,p):
    fam,a,R,abc,z,A,B=ser; lam,Rp=GOOD[fam]
    D.p=p; w=D(0,1); h=(p-1)//2; zz=md(z,p); half=md(Fr(1,2),p); thr=md(Fr(3,2),p)
    w0q=-z/(1-lam*z); w0=md(w0q,p); U=pow((1-lam*zz)%p,h,p)
    al=md(A-Fr(lam,2)*B*w0q,p); be=md(B*(1-lam*w0q),p)
    Z=[D(0)]; f=D(md(-1,p)); 
    for k in range(1,p):
        if k>1: f=f*D(lam)*(D(thr+k-2)+w)/D(k-1)
        Z.append((Rp(D(k-1)+w)*Z[-1]+f)/((D(k)+w)*(D(k)+w)*(D(k)+w)))
    E=[]
    for k in range(p):
        Ek=D(0); coef=D(1)
        for i in range(0,p-k):
            n=k+i
            Ek=Ek+(D(A+B*n)+B*w)*coef*D(pow(lam,i,p)*pow(zz,n,p))
            if i+1<p-k: coef=coef*(D(k+half+i)+w)/D(i+1)
        E.append(Ek)
    full=(1+2*w)*sum(((-1)**k*Z[k]*E[k] for k in range(p)),D(0))
    PA=sum((Z[k]*D(U*pow(w0,k,p))*(D(al+be*k)+be*w) for k in range(1,h+1)),D(0)).b
    P3=sum(((-1)**k*Z[k].a*(E[k].b-(-1)**k*U*pow(w0,k,p)*be) for k in range(1,h+1)))%p
    P4=sum(((-1)**k*Z[k].b*E[k].a for k in range(h+1,p)))%p
    return full.a, full.b, PA%p, P3, P4
if __name__=='__main__':
    ser=SER[int(sys.argv[1])]
    for p in [13,17,19,23,29,31,37,41,43]:
        if any(x%p==0 for x in (ser[4].numerator,ser[4].denominator)): continue
        T1,Y,PA,P3,P4=pieces(ser,p); T1d,Yd=yhat_direct(ser,p)
        print(p, (T1-T1d)%p==0 if isinstance(T1d,int) else (T1,T1d), Y, Yd, (2*T1+PA+P3+P4-Y)%p)
