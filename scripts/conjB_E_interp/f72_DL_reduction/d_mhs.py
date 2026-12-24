"""Round 18 for (17,6,72) (E): the sum W of thm:dfromM as alternating multiple harmonic sums H(s;p-1) (Tauraso notation), checked against the direct sum."""
# Express W = sum_{j<n} t[-g^2/2 - 5 g t - 7 t^2 - (3/2) e], t=1/(2j+1), as alternating MHS H(s;p-1), then evaluate with Tauraso's values.
from fractions import Fraction as Fr
from collections import defaultdict
import sys
sys.path.insert(0,'/home/claude/ramanujan-padic-law/scripts/conjB_E_interp')
from f72_DL_fast import primes,bmod
def sgn(a): return 1 if a>0 else -1
def oplus(a,b): return sgn(a)*sgn(b)*(abs(a)+abs(b))
def stuffle(x,y):
    if not x: return {y:1}
    if not y: return {x:1}
    out=defaultdict(int)
    for t,c in stuffle(x[:-1],y).items(): out[t+(x[-1],)]+=c
    for t,c in stuffle(x,y[:-1]).items(): out[t+(y[-1],)]+=c
    for t,c in stuffle(x[:-1],y[:-1]).items(): out[t+(oplus(x[-1],y[-1]),)]+=c
    return dict(out)
def mulpoly(P,Q):
    out=defaultdict(Fr)
    for a,ca in P.items():
        for b,cb in Q.items():
            for t,c in stuffle(a,b).items(): out[t]+=ca*cb*c
    return dict(out)
g={(1,):Fr(-1),(-1,):Fr(-2)}
e={(2,):Fr(-1),(-2,):Fr(-4)}
one={():Fr(1)}
# terms: (inner poly in H(.;k-1), power s of 1/k, coefficient)
terms=[(mulpoly(g,g),1,Fr(-1,2)),(g,2,Fr(-5)),(one,3,Fr(-7)),(e,1,Fr(-3,2))]
W=defaultdict(Fr)
for P,s,c in terms:
    for t,ct in P.items():
        # sum_k (1-(-1)^k)/2 * H(t;k-1)/k^s = (H(t,s) - H(t,-s))/2
        W[t+(s,)]+=c*ct/2; W[t+(-s,)]-=c*ct/2
W={k:v for k,v in W.items() if v}
print('W =',' + '.join(f'({v})H{k}' for k,v in sorted(W.items())))
# numeric check against direct W, and evaluate each MHS numerically
def H(s,p):
    I=lambda z: pow(z%p,-1,p)
    # dynamic programming over nested sums
    d=len(s); S=[0]*(d+1); S[0]=1
    for k in range(1,p):
        for i in range(d,0,-1):
            a=s[i-1]; S[i]=(S[i]+S[i-1]*(1 if a>0 or k%2==0 else -1)*I(pow(k,abs(a),p)))%p
    return S[d]
for p in primes(11,120):
    I=lambda z: pow(z%p,-1,p); n=(p-1)//2
    Hh=[0]*p;H2=[0]*p
    for k in range(1,p): Hh[k]=(Hh[k-1]+I(k))%p; H2[k]=(H2[k-1]+I(k*k))%p
    Wd=0
    for j in range(n):
        t=I(2*j+1); gg=(Hh[2*j]-2*Hh[j])%p; ee=(3*H2[2*j]-2*H2[j])%p
        Wd=(Wd+t*(-gg*gg*I(2)-5*gg*t-7*t*t-3*I(2)*ee))%p
    Wm=sum(v.numerator*I(v.denominator)*H(k,p) for k,v in W.items())%p
    q2=(pow(2,p-1,p*p)-1)//p%p; B=bmod(p)%p
    target=(-37*I(6)*q2**3+89*I(48)*B)%p
    print(p,Wd==Wm, Wd==target)
