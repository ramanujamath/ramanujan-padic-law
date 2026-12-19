import sys; sys.path.insert(0,'.'); sys.path.insert(0,'..')
from psym import *
from boundary import *
import pickle
from fractions import Fraction as Fr
sx=sp.Symbol('x')
def load_rel(i=138,fname='../kernel_full_4.pkl'):
    A,K=pickle.load(open(fname,'rb'))
    rel=K[i]; r=E()
    for key,c in rel.items():
        if key[0]=='const':
            j=key[1]; cb,cq=c
            r.add(atomE(('B',)).mulc(sp.Rational(cb.numerator,cb.denominator)*X**j))
            r.add(E.of({(('q',),('q',),('q',)):sp.Rational(cq.numerator,cq.denominator)*X**j}))
            continue
        j,k=key; cc=sp.Rational(c.numerator,c.denominator)*X**j
        if k[0]=='L3': r.add(Lf(3,sp.sympify(str(k[1]))).mulc(cc))
        elif k[0]=='L1L2':
            g=k[1]; f=sp.sympify(str(k[2]))
            l1=atomE(('q',)) if g=='q' else Lf(1,x if g=='x' else 1+x)
            r.add(l1.mul(Lf(2,f)).mulc(cc))
        elif k[0]=='L1^3':
            t=ONE
            for g in k[1]: t=t.mul(atomE(('q',)) if g=='q' else Lf(1,x if g=='x' else 1+x))
            r.add(t.mulc(cc))
    return r.simp()
if __name__=='__main__':
    from pnum import numeval
    F=load_rel(int(sys.argv[1]) if len(sys.argv)>1 else 138)
    print('terms',len(F.d),'numeric F',numeval(F,43))
    DF=D(F); print('numeric DF',numeval(DF,43))
    S=split(DF)
    for b,G in S.items():
        DG=split(D(G))
        print('node',b,len(G.d),'numeric',numeval(G,43),'DG pieces',{bb:len(e.d) for bb,e in DG.items()})
        report(str(b),G)
    report('top',F)
