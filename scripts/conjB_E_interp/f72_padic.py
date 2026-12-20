class Pd:
    # p-adic number p^v * u, u unit mod p^K (or zero)
    __slots__=('v','u')
    p=None;K=None;M=None
    def __init__(s,v,u): s.v=v; s.u=u
    @classmethod
    def frac(c,num,den=1):
        if num==0: return c(10**9,0)
        v=0
        while num%c.p==0: num//=c.p; v+=1
        while den%c.p==0: den//=c.p; v-=1
        return c(v,(num*pow(den,-1,c.M))%c.M)
    def __add__(a,b):
        if a.u==0: return b
        if b.u==0: return a
        if a.v>b.v: a,b=b,a
        d=b.v-a.v
        if d>=Pd.K: return a
        u=(a.u+b.u*pow(Pd.p,d,Pd.M))%Pd.M
        if u==0: return Pd(10**9,0)
        v=a.v
        while u%Pd.p==0: u//=Pd.p; v+=1
        # precision loss ignored (K large)
        return Pd(v,u)
    def __mul__(a,b):
        if a.u==0 or b.u==0: return Pd(10**9,0)
        return Pd(a.v+b.v,(a.u*b.u)%Pd.M)
    def __neg__(a): return Pd(a.v,(-a.u)%Pd.M)
    def __sub__(a,b): return a+(-b)
    def inv(a): return Pd(-a.v,pow(a.u,-1,Pd.M))
    def modpk(a,k,shift=0):
        # value of p^shift * a mod p^k (assumes integral)
        v=a.v+shift
        if a.u==0 or v>=k: return 0
        assert v>=0, ('nonintegral',v)
        return (a.u*Pd.p**v)%(Pd.p**k)
def setp(p,K=12): Pd.p=p;Pd.K=K;Pd.M=p**K
