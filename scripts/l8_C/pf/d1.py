import sys; sys.path.insert(0,'.')
from psym import *
q_=atomE(('q',))
def RHS_D1():
    T=[(2,0,'1/(1-x)'),(-sp.Rational(1,2),0,'1/(1-x**2)'),(-sp.Rational(1,4),0,'-4*x/(1-x)**2'),(-sp.Rational(1,2),0,'-x'),(2,0,'2*x/(x-1)'),
       (sp.Rational(3,2),0,'x'),(-1,0,'1+x'),(sp.Rational(1,2),0,'x**2/(x**2-1)'),(-1,0,'x/(1+x)'),(-2,0,'x/(x-1)'),
       (2,1,'1/(1-x)'),(-sp.Rational(1,2),1,'1/(1-x**2)'),(-2,1,'2/(1-x)'),(sp.Rational(1,4),1,'-4*x/(1-x)**2'),(sp.Rational(1,2),1,'x**2/(x**2-1)'),(-1,1,'x/(1+x)'),(-2,1,'x/(x-1)')]
    r=E()
    for c,j,f in T: r.add(Lf(3,sp.sympify(f)).mulc(sp.sympify(c)*X**j))
    for c,f in [(2,'1/(1-x)'),(-2,'x'),(-2,'x/(x-1)')]: r.add(q_.mul(Lf(2,sp.sympify(f))).mulc(c))
    for c,f in [(1,'1/(1-x)'),(-1,'x/(x-1)')]: r.add(Lf(1,1+x).mul(Lf(2,sp.sympify(f))).mulc(c))
    return r.simp()
def DZ_D1():
    r=E()
    r.add(Lf(2,1-x)); r.add(Lf(2,(1-x)/2).mulc(-2)); r.add(Lf(2,sp.Rational(1,2)).mulc(2)); r.add(q_.mul(Lf(1,x)).mulc(-2))
    return r.simp()
if __name__=='__main__':
    R=RHS_D1()
    DF=DZ_D1().add(D(R),-1).simp()
    print('DF monomials',len(DF.d))
    P=split(DF)
    for b,e in P.items():
        print('basis',b,'terms',len(e.d))
        for k,v in e.d.items(): print('    ',v,[ (a[0],a[1],str(ARG[a[2]])) if a[0]=='L' else a for a in k])
    import pickle; pickle.dump((P,{k:str(v) for k,v in ARG.items()}),open('d1_split.pkl','wb'))
