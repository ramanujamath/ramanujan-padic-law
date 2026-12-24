"""min ord_F Q on the dual lattice Lambda^# (dual for tr B): the section of Char(Lambda) is invariant under n^-(beta)
whenever beta Q(Lambda^#) is in d^{-1}, i.e. ord_F beta >= -delta - min ord_F Q(Lambda^#)."""
import numpy as np, sys, itertools
from fractions import Fraction as Fr
import ser
def minord(M1,M2,d,e=4):
    G=np.array([[Fr(x) for x in r] for r in M1],dtype=object)   # tr B Gram (q1 = v^T M1 v/2 -> B_Q = M1)
    Gi=np.array(__import__('sympy').Matrix(G.tolist()).inv().tolist(),dtype=object)
    M1a=np.array([[Fr(x) for x in r] for r in M1],dtype=object); M2a=np.array([[Fr(x) for x in r] for r in M2],dtype=object)
    best=10**9
    for c in itertools.product(range(2**e),repeat=4):
        if all(x%2==0 for x in c): continue   # primitive in Lambda^# (basis Gi columns)
        v=Gi.dot(np.array(c,dtype=object))
        q1=v.dot(M1a).dot(v)/2; q2=v.dot(M2a).dot(v)/2
        lam0=q1/2; lam1=q2/(2*d)
        o=ser.v2(lam0*lam0-d*lam1*lam1)
        best=min(best,o)
    return best
for z in sys.argv[1:]:
    D=ser.data(z); A,B=ser.neighbour(D)
    print(z,'delta',D['delta'],'min ordF Q(L^#) =',minord(D['M1'],D['M2'],D['d']),' min ordF Q(O_E^#) =',minord(A,B,D['d']),flush=True)
def basisbound(M1,M2,d):
    """rigorous lower bound: Q(sum c_i e_i) = sum c_i^2 Q(e_i) + sum_{i<j} c_i c_j B(e_i,e_j) with c_i in Z_2, e_i a Z_2-basis of
    Lambda^#, so ord_F Q >= min ord_F of the Q(e_i), B(e_i,e_j)."""
    import sympy
    G=[[Fr(x) for x in r] for r in M1]; Gi=sympy.Matrix(G).inv()
    M1a=sympy.Matrix(M1); M2a=sympy.Matrix(M2)
    e=[Gi[:,i] for i in range(4)]
    def lam(v,w):
        q1=(v.T*M1a*w)[0]/2; q2=(v.T*M2a*w)[0]/2; l0=Fr(str(q1/2)); l1=Fr(str(q2/(2*d))); return ser.v2(l0*l0-d*l1*l1)
    vals=[lam(e[i],e[i]) for i in range(4)]+[ser.v2(Fr(4))+lam(e[i],e[j])-ser.v2(Fr(1)) for i in range(4) for j in range(i+1,4)]
    # B(e_i,e_j) = 2 * (bilinear half) ; ord_F 2 = 2 ; lam(v,w) gives ord_F of the half-bilinear value
    return min(vals)
if __name__=='__main__':
    for z in sys.argv[1:]:
        D=ser.data(z); A,B=ser.neighbour(D)
        print(z,'rigorous lower bounds: L^#',basisbound(D['M1'],D['M2'],D['d']),' O_E^#',basisbound(A,B,D['d']),flush=True)
