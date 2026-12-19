import sys; sys.path.insert(0,'.')
import pickle
from fractions import Fraction as Fr
def g(c):
    a,b=c
    if b==0: return str(a)
    if a==0: return f"({b})i"
    return f"({a}{'+' if b>0 else '-'}{abs(b)}i)"
def key(k):
    if isinstance(k,tuple) and k and isinstance(k[0],str):
        if k[0]=='Zn': return f"zeta(2,1;{g(k[1])},{g(k[2])})"
        if k[0]=='L3n': return f"L3({g(k[1])})"
        return str(k)
    return "zeta("+",".join(str(s) for s,e in k)+";"+",".join(['1','i','-1','-i'][e] for s,e in k)+")"
A,out,cst=pickle.load(open('formula_min_Zxm1.pkl','rb'))
_,K=pickle.load(open('kernel_reg_4.pkl','rb'))
L=[]
L.append("L8 K_p, congruence (C): finite depth reduction and exact certificate (rem:p3L8 (13)).")
L.append("Notation: L_s(f)=sum_{k<p} f^k/k^s, q=q_p(2), B=B_{p-3}, X=x^p, zeta(2,1;a,b)=sum_{0<j<k<p} a^k b^j/(k^2 j).")
L.append("")
L.append("(D1)  zeta(2,1;x,-1) == sum of the following terms (coefficient, X-power, function):")
for (j,k),v in out.items(): L.append(f"   {v}  X^{j}  {k}")
L.append(f"   constants: {cst}  (B,q^3 coefficients per X-power)")
L.append("")
L.append("(D2)  0 == sum of the following terms (relation 50 of scripts/l8_C/ker_reg.py, NM=4; arguments regular at x=0,1):")
for k,v in sorted(K[50].items(),key=str): L.append(f"   {v}  {k}")
L.append("   ('const',j):(a,b) means X^j (a B + b q^3); (j,('L1L2',g,f)) means X^j L_1(g) L_2(f), g=q meaning q itself.")
L.append("")
for pm in (1,3):
    rels,tag,lam=pickle.load(open(f'cert_C3_{pm}.pkl','rb'))
    L.append(f"Certificate, p == {pm} mod 4: (C)-target = sum lambda_k * relation_k, {len(lam)} relations, exact over Q(i):")
    for k in sorted(lam):
        L.append(f" [{tag[k]}] lambda = {g(lam[k])}")
        L.append("     "+" + ".join(f"{g(c)}*{key(kk)}" for kk,c in rels[k].items()))
    L.append("")
open('l8_C_depth_reduction.txt','w').write("\n".join(L)+"\n")
print(len(L))
