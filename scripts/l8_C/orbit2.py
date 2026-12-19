import sys; sys.path.insert(0,'.')
from orbit import *
def prodw(ws):
    """product of FCMZV words via stuffle -> dict"""
    cur={():1}
    for w in ws:
        new=defaultdict(int)
        for a,c in cur.items():
            for b,cc in stuffle(a,w).items(): new[b]+=c*cc
        cur=new
    return dict(cur)
def landen_rels(pm):
    zp,inv,om=pts(pm)
    ip=1 if pm==1 else -1
    # L1 at orbit points as Gaussian multiple of q
    L1={'i':(Fraction(-1,2),Fraction(ip,2)),'-i':(Fraction(-1,2),Fraction(-ip,2))}
    L1['1-i']=L1['i']; L1['1+i']=L1['-i']; L1['(1+i)/2']=(Fraction(1,2),0); L1['(1-i)/2']=(Fraction(1,2),0)
    q3=prodw([((1,2),)]*3); q3={k:Fraction(-1,8)*v for k,v in q3.items()}   # q^3 = -(zeta(1;-1))^3/8
    R=[]
    def gmulf(a,b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
    for x in zp:
        xp=zp[x]; one_minus_xp=(1-xp[0],-xp[1]); x2p=gmulf(xp,xp)
        c3=gmulf(gmulf(L1[x],L1[x]),L1[x])   # L1^3 = c3 q^3 ; Q^3 = -L1^3
        y=om[x]; w=om[inv[x]]  # 1-1/x = om[inv[x]]
        r=defaultdict(int)
        # (1/6)Q^3 + x^p L3(x) + (1-x^p) L3(1-x) + x^{2p}(1-x^p) L3(1-1/x) + (2/3) x^p (1-x^p) L3(-1) = 0
        cq=gq(*c3)*gq(Fraction(-1,6))%P
        for k,v in q3.items(): r[k]=(r[k]+cq*gq(v))%P
        for k,v in sym('L3',x).items(): r[k]=(r[k]+gq(*xp)*v)%P
        for k,v in sym('L3',y).items(): r[k]=(r[k]+gq(*one_minus_xp)*v)%P
        for k,v in sym('L3',w).items(): r[k]=(r[k]+gq(*gmulf(x2p,one_minus_xp))*v)%P
        r[((3,2),)]=(r[((3,2),)]+gq(*gmulf(xp,one_minus_xp))*gq(Fraction(2,3)))%P
        R.append({k:v for k,v in r.items() if v})
    return R
if __name__=='__main__':
    # numeric check of Landen at one prime first
    for pm in (1,3):
        S,allidx,spaces=build_all(pm, extra_rels=landen_rels(pm))
        print('pclass',pm,'symbols',len(allidx),'free',len(allidx)-len(S.rows))
        t=target({k:allidx[k] for k in allidx if not (isinstance(k,tuple) and isinstance(k[0],str))})
        print(' (C) in span:', not S.reduce(t))
