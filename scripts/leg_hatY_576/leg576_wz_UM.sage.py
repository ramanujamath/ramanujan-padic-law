# WZ pair behind U_M = sum_{j<M} T(M,j) = e_M * sum_{k<M} tau_k  (Leg32 at 1/576).
# F(M,j) = T(M,j)/e_M = 2M C(2M,M) 4^{-M} C(2M-1,j) C(2j,j) (-1/2)^j,  G = -j^2/((2M-j)(2M+1-j)) F.
# Requires SageMath + ore_algebra (see g0_certify.sage.py for the Sage 10.10 patch).
import os, sys
sys.path.insert(0, os.environ.get('ORE_ALGEBRA_SRC', os.environ.get('CS_WORKDIR', '.') + '/.cache/ore_algebra/src'))
from sage.all import *
from ore_algebra import OreAlgebra
def Fv(M, j):
    if j < 0 or j > 2*M-1: return QQ(0)
    return 2*M*binomial(2*M, M)/QQ(4)**M*binomial(2*M-1, j)*binomial(2*j, j)*(QQ(-1)/2)**j
R = PolynomialRing(ZZ, 'M,j'); M, j = R.gens(); K = R.fraction_field()
rj = K(2*M-1-j)/K(j+1)*K(2*(2*j+1))/K(j+1)*(QQ(-1)/2)
rM = K(M+1)/K(M)*K((2*M+1)*(2*M+2))/K((M+1)**2)/4*K((2*M+1)*(2*M))/K((2*M+1-j)*(2*M-j))
A = OreAlgebra(R, 'SM', 'Sj'); SM, Sj = A.gens()
T, C = A.ideal([rj.denominator()*Sj-rj.numerator(), rM.denominator()*SM-rM.numerator()]).ct(Sj-1)
print('telescoper:', T, ' certificate:', C)
Gv = lambda m, t: -QQ(t*t)/((2*m-t)*(2*m+1-t))*Fv(m, t)
print('WZ relation on a grid:', all(Fv(m+1, t)-Fv(m, t) == Gv(m, t+1)-Gv(m, t) for m in range(1, 25) for t in range(0, 2*m-1)))
tau = lambda k: (3*k+1)*binomial(2*k, k)**3/QQ(-8)**k
print('boundary F(M+1,M)-M/(M+1)F(M,M)=tau_M, M<=40:', all(Fv(m+1, m)-QQ(m)/(m+1)*Fv(m, m) == tau(m) for m in range(1, 41)))
print('U_M = e_M Z_{M-1}, M<=30:', all(sum(Fv(m, t) for t in range(m)) == sum(tau(k) for k in range(m)) for m in range(1, 31)))
