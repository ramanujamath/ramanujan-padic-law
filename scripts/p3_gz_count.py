"""Round 4 of the conj:P3 thread: a direct check of Proposition prop:GZcount (sec/cycles.tex).
In B = (-3,-l), l = 2 mod 3, with the maximal order O_l = Z<1,(1+i)/2,(j+k)/2,(i+k)/3> (lem:Oell), enumerate
Gamma_l(x) = {gamma in O_l : gamma^2 = D p^2/4, Trd(i gamma) = x} by Fincke-Pohst on the trace-zero sublattice and
compare #Gamma_l(x)/3 * (a+1)/2 with the Gross-Zagier coefficient c_l(m(x)), m(x) = (3|D|p^2 - x^2)/4, a = ord_l m(x),
for every l >= 5 in S_{z,p} with l = 2 mod 3 and every x with l | m(x), p not dividing x.
Usage: python3 p3_gz_count.py z p      (z in {-1/12, 1/100}, the pair must be in data/anomalous/p3_kummer_support.json)
"""
import sys, os, json, itertools
from fractions import Fraction as F
from collections import Counter
from math import isqrt
import cypari2
from sympy import factorint
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import p3_gz_closed as G
def mul(x,y,l):
    a1,b1,c1,d1=x; a2,b2,c2,d2=y
    # i^2=-3, j^2=-l, k^2=-3l, ij=k, ji=-k, jk=-j*ji... compute via table
    # i*j=k, j*i=-k, i*k=i*ij=-3j, k*i=ij*i=-i*ji... = -i*(-k)?? use standard: for (a,b) algebra: ik = a j, ki = -a j, jk = -b i, kj = b i with i^2=a,j^2=b
    A,Bq=-3,-l
    a=a1*a2+A*b1*b2+Bq*c1*c2-A*Bq*d1*d2
    b=a1*b2+b1*a2-Bq*c1*d2+Bq*d1*c2
    c=a1*c2+c1*a2+A*b1*d2-A*d1*b2
    d=a1*d2+d1*a2+b1*c2-c1*b2
    return (a,b,c,d)
def nrd(x,l): a,b,c,d=x; return a*a+3*b*b+l*c*c+3*l*d*d
def trd(x): return 2*x[0]
def basis(l):
    # Pizer-type maximal order for l = 2 mod 3: Z<1,(1+i)/2,(j+k)/2,(i+k)/3>
    return [(F(1),F(0),F(0),F(0)),(F(1,2),F(1,2),F(0),F(0)),(F(0),F(0),F(1,2),F(1,2)),(F(0),F(1,3),F(0),F(1,3))]
def is_order(l):
    Bs=basis(l)
    import sympy
    M=sympy.Matrix([[x for x in b] for b in Bs])
    Mi=M.inv()
    for u in Bs:
        for v in Bs:
            w=mul(u,v,l); co=sympy.Matrix([list(w)])*Mi
            if any(sympy.Rational(c).q!=1 for c in co): return False
    disc=(M.det())**2  # covolume
    return True, M.det()

P=cypari2.Pari(); P.allocatemem(2*10**9)
def tz_lattice(l):
    # trace-zero sublattice of O, basis in (b,c,d) coords of b i + c j + d k
    B=basis(l)
    M=P.matrix(4,4,[str(x) for e in B for x in e])  # rows = basis vectors
    # integer combos n with sum n_r * a_r = 0 (a = first coord)
    a=[str(e[0]) for e in B]
    K=P(f'matkerint(Mat([{",".join(a)}]*12))')  # columns = combos
    vecs=P(f'{M}~*{K}')  # 4 x 3 : columns = trace-zero elements
    return vecs
def gram(vecs,l):
    # nrd quadratic form on columns: a^2+3b^2+l c^2+3l d^2
    Q=P(f'matdiagonal([1,3,{l},{3*l}])')
    return P(f'{vecs}~*{Q}*{vecs}')
def elements(l, N):
    """the i-coordinates b of all gamma in O_l with trace 0 and Nrd(gamma) = N (both signs), filtered inside PARI"""
    V=tz_lattice(l); G_=gram(V,l)
    den=P(f'denominator({G_})'); Gi=P(f'{G_}*{den}')
    bs=P(f'my(R=qfminim({Gi},{N}*{den},,2),W=R[3],out=List()); for(k=1,#W, my(v=W[,k]); if(qfeval({Gi},v)=={N}*{den}, my(b=({V}*v)[2]); listput(out,b); listput(out,-b))); Vec(out)')
    return [(F(0),F(str(b)),F(0),F(0)) for b in bs]

def check(z,p,ls):
    D=G.SER[z]['D']; d2=D*p*p; N=abs(d2)//4; bad=0; tot=0
    for l in ls:
        if l<5 or l%3!=2: continue
        els=elements(l,N); print("  l",l,len(els),flush=True)
        # optimal: gamma/p not in O  <=> not of the form p*delta ; check via nrd and divisibility: skip x divisible by p
        cnt=Counter()
        for e in els:
            x=-6*e[1]   # Trd(i*gamma)
            cnt[x]+=1
        for x in range(2,int((3*abs(d2))**0.5)+1,2):
            if (3*abs(d2)-x*x)%4: continue
            m=(3*abs(d2)-x*x)//4
            if m<=0 or m%l: continue
            if x%p==0: continue
            c=G.c_l(m,l,d2)
            a=factorint(m)[l]
            # GZ: number of orbits with Trd = x should be rho(m/l^a)=c/((a+1)/2)-ish; compare cnt[x]/3 with c / ((a+1)//2 if a odd else ...)
            orbits=F(cnt[x],3)
            tot+=1
            ok = (orbits*((a+1)//2) == c) if a%2==1 else (c==0)
            if not ok: bad+=1; print('  DIFF',z,p,l,'x',x,'m',m,'a',a,'orbits',orbits,'c_l',c,'cnt(-x)',cnt[-x])
    print(z,p,'checked',tot,'bad',bad)
if __name__ == '__main__':
  z,p=sys.argv[1],int(sys.argv[2])
  sup=json.load(open(os.path.join(HERE,'..','data','anomalous','p3_kummer_support.json')))['pairs']
  ls=[q for d in sup if d['z']==z and d['p']==p for q in d['den_Phi_primes']]
  check(z,p,ls)
