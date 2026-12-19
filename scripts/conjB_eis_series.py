"""Series data (family, D, (z, A, B, c of obs:eisc)) and L(3-p,chi_D) mod p for the Conjecture B Eisenstein scripts."""
import sympy
from fractions import Fraction as Fr
def Lval(D,p):
    N=abs(D); k=p-2
    Bk=sum(sympy.kronecker_symbol(D,x)*sympy.bernoulli(k,sympy.Rational(x,N)) for x in range(1,N+1))*sympy.Integer(N)**(k-1)
    Lv=-Bk/k; return int(Lv.p*pow(int(Lv.q),-1,p))%p
cfg={'L8':((12,4,32),-4,[('1/64',1,6,-6),('1/1600',61,462,-46),('-1/128',7,30,14),('-1/768',11,70,Fr(34,3)),('-1/156800',2081,24882,66)]),
     '1039':((10,3,9),-3,[('1/100',3,16,-9),('1/324',13,80,-21),('-1/108',13,56,24),('-1/12',3,8,6),('1/54',1,5,Fr(-33,8)),('-1/2700',253,1976,114)])}
