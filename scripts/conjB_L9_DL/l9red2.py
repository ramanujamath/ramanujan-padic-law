import sympy as sp, pickle
from l9red import *
condA,condB,Pb=pickle.load(open('l9red.pkl','rb'))
w1=sp.Symbol('w1'); h=sp.Symbol('h'); al=sp.symbols('al0:4')
s1=sp.solve(sp.Eq(2*A0*Qs-2*A1+2*A2-2*B0-3*Qs**2,P*w1),B0)[0]
c1=sp.solve(sp.Eq(A0*Qs**2-A11+2*A12-A22+A3-A4/3-2*B1+2*B2-C0,-R(16,27)*B+2*Qs**3),A11)[0]
c2=sp.solve(sp.Eq(A1*Qs-A11/2+A22/2+A3/2+A4/6-B2+C0-w1/2,-R(11,27)*B+Qs**3),w1)[0]
c3=sp.solve(sp.Eq(A2*Qs-A12+A22+A4/3-B2,-3*B),A12)[0]
def S(e):
    e=tr(sp.expand(e.subs(B0,s1)))
    e=tr(sp.expand(e.subs(w1,c2)))
    e=tr(sp.expand(e.subs(A11,c1)))
    e=tr(sp.expand(e.subs(A12,c3)))
    return tr(sp.expand(e.subs(kap,-R(26,81)*B)))
cA=[S(x) for x in condA]
hs=sp.solve(cA[0],h); print('h',hs)
print('condA',[sp.simplify(tr(sp.expand(x.subs(h,hs[0])))) for x in cA])
cB=[S(x) for x in condB]; sol={}
for k,u in zip(range(4),(al[3],al[2],al[1],al[0])):
    sol[u]=sp.expand(sp.solve(cB[k].subs(sol),u)[0])
print('condB',[sp.simplify(tr(sp.expand(x.subs(sol)))) for x in cB])
print('alpha sizes', [tr(sol[al[i]],2)==0 for i in range(3)], tr(sol[al[3]],3)==0)
print('P3',sp.factor(S(Pb[3])))
for i in range(4): print(al[i], sp.factor(tr(sol[al[i]],3)))
