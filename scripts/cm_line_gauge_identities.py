"""Exact checks of the pull-back identities used in Theorem thm:FrobC: a(x(w)) Q^3 = P (Q - w Q')^2, x o iota = x, Q o iota = Q/(c w^2).
Usage: python3 scripts/cm_line_gauge_identities.py"""
import sympy as sp
w=sp.symbols('w')
pairs={'6A':((7,2,-8),(1-w)**2,1,1-34*w+w**2,1),'(10,3,9)':((10,3,9),(1+w)**2,1,1-34*w+w**2,1),
 '(17,6,72)':((17,6,72),1-34*w+w**2,-1,1-34*w+w**2,1),'L5':((11,3,-1),1-22*w+125*w**2,-1,1-22*w+125*w**2,125),
 'L8':((12,4,32),(1+4*w)**2,1,1-24*w+16*w**2,16),'L9':((9,3,27),1-18*w-27*w**2,-1,1-18*w-27*w**2,-27)}
for k,((a,b,c),Q,s,P,cg) in pairs.items():
    x=s*w/Q; ax=1-4*a*x+16*c*x**2
    lhs=sp.factor(sp.together(ax*Q**3)); rhs=sp.factor(P*(Q-w*sp.diff(Q,w))**2)
    iw=1/(cg*w)
    print(k, sp.simplify(lhs-rhs)==0, sp.simplify(x.subs(w,iw)-x)==0, sp.simplify(Q.subs(w,iw)-Q/(cg*w**2))==0, sp.factor(Q-w*sp.diff(Q,w)))
