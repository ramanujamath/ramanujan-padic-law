"""Round 25 (2026-12-19): strategies tried for the Leg32/Leg54 good-side evaluation (prop:legtransport), all negative.
  --frob  : Theta_p is not a small rational combination of the Frobenius-log weighted Ramanujan sums
            T1 = sum a_k d/dv log g_k(v), T2 = sum a_k (d^2 g_k(v)/dv^2)/g_k (v=0, g_k(v) the Gamma-quotient deformation)
            and q_l * sum g_k w0^k, q_l * sum k g_k w0^k (l = 2,3,5,7; twisted by chi_1, chi_-3, chi_-4)  [LLL, ~140 primes]
  --harm  : nor of sum a_k W(k), W in {H_k, H_2k, H_k^(2), H_2k^(2), H_k^2, H_k H_2k, H_2k^2} (with and without alpha+beta k)
  --tau   : the partial sums tau_j = sum_{k<=j} a_k (mod p) are not hypergeometric in j (ratio P/Q of degree <= 8)
  --clos  : over Q, Y(w(t)) (Leg32, 64w = 4t(1-t)) is not sum R_i(t) {K^2, K thK, (thK)^2, 1} x {1, log(1-2t), log(1-t)},
            R_i polynomial of degree <= 3 over (1-2t)^e, e <= 3 (K = 2F1(1/2,1/2;1;t)); and the 2nd-order
            K of the Hadamard factorization is not R_i(u) x {F, thF, 1} x {1, L, L^2} with L = log(1-16u)
  --apery : at y = 1/4, -1/8, 1/64 the sequence sum_k C(N,k)^2C(N+k,k) y^k d_{N,k} (d the Apery zeta(2) inner sums)
            has no Apery-type companion e_N a_N(y) with e_N = sum_{m<=N} (+-1)^m y^{-m}/m^2 or (+-1)^m/m^2
Usage: python3 scripts/leg_goodside_strategies.py --frob 54 | --harm 53 | --tau | --clos | --apery
(needs sympy, python-flint)"""

# ---------------- shared utilities ----------------
from fractions import Fraction as Fr
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sympy import primerange, jacobi_symbol
def md(x,p):
    x=Fr(x); return x.numerator*pow(x.denominator,-1,p)%p
SER={53:('L32',Fr(-1,192),1,4),54:('L32',Fr(1,576),1,8),55:('L32',Fr(-1,4032),1,8),
 56:('L54',Fr(-1,108),1,3),57:('L54',Fr(1,300),1,32),58:('L54',Fr(-1,1350),13,81),59:('L54',Fr(1,1836),11,96),
 60:('L54',Fr(-1,3267),2,15),61:('L54',Fr(1,8748),17,160),62:('L54',Fr(1,110700),527,6144),63:('L54',Fr(1,326700),1427,18144),64:('L54',Fr(1,27000108),87659,1500000)}
FAM={'L54':(54,21,729,108),'L32':(32,12,256,64)}
def ratg(fam,k):  # g_k/g_{k-1}
    return Fr(6*(2*k-1)*(3*k-1)*(3*k-2),k**3) if fam=='L54' else Fr(8*(2*k-1)**3,k**3)
def data(i):
    fam,z,A,B=SER[i]; a,b,c,lam=FAM[fam]
    w0=-z/(1-lam*z); al=A-Fr(lam,2)*B*w0; be=B*(1-lam*w0)
    return fam,z,A,B,a,b,c,lam,w0,al,be
def Ymodp(fam,lam,p):
    """Y_k mod p for k<=n, via recurrence k^3 Y_k = rat*Y_{k-1}*k^3 + f_k (exact mod p, p-integral)"""
    n=(p-1)//2; Y=[0]*(n+1); f=[0]*(n+1); C=1
    for j in range(1,n+1):
        f[j]=(-pow(lam,j-1,p)*C)%p; C=C*md(Fr(2*j+1,2*j),p)%p
    for k in range(1,n+1):
        r=ratg(fam,k)  # numerator may contain p
        num=r.numerator; den=r.denominator  # r = num/den, den = k^3 (reduced)
        # k^3 Y_k = (k^3 r) Y_{k-1} + f_k
        kr=md(r*k**3,p)
        Y[k]=(kr*Y[k-1]+f[k])*pow(k**3,-1,p)%p
    return Y
def theta(i,p):
    fam,z,A,B,a,b,c,lam,w0,al,be=data(i)
    n=(p-1)//2; Y=Ymodp(fam,lam,p); W=md(w0,p)
    return sum(md(al+be*k,p)*Y[k]*pow(W,k,p) for k in range(n+1))%p
def eps(i,p):
    fam,z,A,B,a,b,c,lam,w0,al,be=data(i)
    u0,u1=1,b
    for n in range(2,p):
        u0,u1=u1,((a*n*n-a*n+b)*u1-c*(n-1)**2*u0)*pow(n*n,-1,p)%p
    return u1%p
def Xp(i):
    import os
    out={}
    for l in open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'data','anomalous',f'{i:02d}.txt')):
        pp,ch,S,L=l.split()
        if ch=='ERR': continue
        pp,ch,S=int(pp),int(ch),int(S)
        fam,z,A,B=SER[i]
        e=(S-A*ch*pp)%pp**3
        if e%(pp*pp)==0: out[pp]=(ch,(e//pp**2)%pp)
    return out
def q(a,p): return ((pow(a,p-1,p*p)-1)//p)%p

SRC_HARMFIT = "# Is Theta_p == fixed rational combination of harmonic-weighted good-side sums (mod p)?\nimport sys, math\n\nfrom sympy.ntheory.modular import crt\nimport flint\ndef Hs(m,r,p,cache={}):\n    key=(m,r,p)\n    if key in cache: return cache[key]\n    v=sum(pow(i,-r,p) for i in range(1,m+1))%p; cache[key]=v; return v\ndef feats(i,p):\n    fam,z,A,B,a,b,c,lam,w0,al,be=data(i)\n    n=(p-1)//2; W=md(w0,p); g=1; out={}\n    # good-side terms mod p (k<=n), g_k mod p\n    terms=[]; gk=1\n    for k in range(n+1):\n        if k>0:\n            r=ratg(fam,k); gk=gk*md(r*k**3,p)*pow(k**3,-1,p)%p\n        terms.append(gk*pow(W,k,p)%p)\n    A_=md(al,p); B_=md(be,p)\n    ak=[(A_+B_*k)*terms[k]%p for k in range(n+1)]\n    H1=[0]*(p);H2=[0]*(p)\n    for m in range(1,p):\n        H1[m]=(H1[m-1]+pow(m,-1,p))%p; H2[m]=(H2[m-1]+pow(m*m,-1,p))%p\n    W_={'Hk':lambda k:H1[k],'H2k':lambda k:H1[2*k],'Hk2':lambda k:H2[k],'H2k2':lambda k:H2[2*k],'HkHk':lambda k:H1[k]**2,\n        'HkH2k':lambda k:H1[k]*H1[2*k],'H2kH2k':lambda k:H1[2*k]**2}\n    if fam=='L54':\n        W_.update({'H3k':lambda k:H1[3*k] if 3*k<p else None})\n    for nm,fn in W_.items():\n        s=0;bad=False\n        for k in range(n+1):\n            v=fn(k)\n            if v is None: bad=True;break\n            s+=ak[k]*v\n        if not bad: out['a.'+nm]=s%p\n        # also with plain g_k w0^k (no alpha+beta k) and k*\n        if not bad:\n            out['t.'+nm]=sum(terms[k]*fn(k) for k in range(n+1))%p\n    out['t']=sum(terms)%p\n    return out\ndef run(i,P):\n    rows=[];F=[]\n    for p in P:\n        fam,z,A,B,a,b,c,lam,w0,al,be=data(i)\n        if any(x%p==0 for x in (z.numerator,z.denominator,(1-lam*z).numerator,(1-lam*z).denominator,al.numerator,al.denominator)): continue\n        f=feats(i,p)\n        if 'a.H3k' not in f and FAM and data(i)[0]=='L54': pass\n        rows.append((p,theta(i,p))); F.append(f)\n    names=sorted(set.intersection(*[set(f) for f in F]))\n    return rows,F,names\ndef lll(rows,F,names,K=None):\n    ps=[p for p,_ in rows]; M=math.prod(ps); K=K or M\n    cols=[int(crt(ps,[F[j][nm]%p for j,p in enumerate(ps)])[0]) for nm in names]\n    Y=int(crt(ps,[r%p for p,r in rows])[0]); w=cols+[(-Y)%M]; n=len(w)\n    Bm=[[1 if a==b else 0 for b in range(n)]+[K*w[a]] for a in range(n)]; Bm.append([0]*n+[K*M])\n    L=flint.fmpz_mat(Bm).lll()\n    best=None\n    for r in range(L.nrows()):\n        row=[int(L[r,j]) for j in range(n+1)]\n        if row[-1]==0 and row[n-1]!=0:\n            h=max(abs(x) for x in row[:n])\n            if best is None or h<best[0]: best=(h,row[:n])\n    return best\nif __name__=='__main__':\n    i=int(sys.argv[1])\n    P=[p for p in primerange(29,700)]\n    rows,F,names=run(i,P)\n    print(names, len(rows))\n    print(lll(rows,F,names))\n"

SRC_FROBFIT = "# compare Theta with Frobenius-log weighted Ramanujan sums\nimport sys, math\n\n\nfrom sympy import kronecker_symbol as kr\ndef frob_feats(i,p):\n    fam,z,A,B,a,b,c,lam,w0,al,be=data(i)\n    n=(p-1)//2; W=md(w0,p); Al=md(al,p); Be=md(be,p)\n    # upper params\n    ups=[Fr(1,2),Fr(1,3),Fr(2,3)] if fam=='L54' else [Fr(1,2)]*3\n    # g_k(v)/g_k = prod_up prod_{i<k} (up+i+v)/(up+i) / prod (1+i+v)/(1+i) ; log-derivatives\n    gk=1; S1=0;S2=0; out={'T0':0,'T1':0,'T2':0,'H0':0,'H1':0}\n    d1=0; d2=0  # sum of 1/(x) and -1/x^2 accumulations\n    for k in range(n+1):\n        if k>0:\n            r=ratg(fam,k); gk=gk*md(r*k**3,p)*pow(k**3,-1,p)%p\n            for u in ups:\n                x=md(u+k-1,p)\n                if x==0: d1=None; break\n                d1=(d1+pow(x,-1,p))%p if d1 is not None else None; d2=(d2-pow(x,-2,p))%p\n            if d1 is None: break\n            x=k%p; d1=(d1-3*pow(x,-1,p))%p; d2=(d2+3*pow(x,-2,p))%p\n        t=gk*pow(W,k,p)%p; ak=(Al+Be*k)*t%p\n        out['T0']+=ak; out['T1']+=ak*d1; out['T2']+=ak*(d1*d1+d2); out['H0']+=t; out['H1']+=k*t\n    return {k:v%p for k,v in out.items()}, d1 is not None\nif __name__=='__main__':\n  i=int(sys.argv[1]); fam,z,A,B,a,b,c,lam,w0,al,be=data(i)\n  rows=[];F=[]\n  for p in primerange(41,900):\n      if any(x%p==0 for x in (z.numerator,z.denominator,(1-lam*z).numerator,(1-lam*z).denominator,al.numerator,al.denominator)): continue\n      f,okk=frob_feats(i,p)\n      if not okk: continue\n      th=theta(i,p); e=eps(i,p); leg=jacobi_symbol(md(1-lam*z,p),p)\n      s=leg*(1 if e==1 else -1)\n      feat={'T1':f['T1']*s,'T2':f['T2']*s}\n      for l in (2,3,5,7):\n          for D in (1,-3,-4):\n              feat[f'q{l}H0x{D}']=q(l,p)*f['H0']*s*kr(D,p)%p\n              feat[f'q{l}H1x{D}']=q(l,p)*f['H1']*s*kr(D,p)%p\n      rows.append((p,th*s%p)); F.append(feat)\n  names=sorted(F[0]); print(len(rows),names)\n  print(lll(rows,F,names))\n"

SRC_TAUHYP = "# Is the partial sum tau_j = sum_{k<=j} a_k (mod p) hypergeometric in j (ratio = P(j)/Q(j), deg<=d)?\n\ndef nullity(rows,p):\n    A=[r[:] for r in rows]; m=len(A[0]); r=0\n    for c in range(m):\n        pr=next((i for i in range(r,len(A)) if A[i][c]%p),None)\n        if pr is None: continue\n        A[r],A[pr]=A[pr],A[r]; inv=pow(A[r][c],-1,p); A[r]=[x*inv%p for x in A[r]]\n        for i in range(len(A)):\n            if i!=r and A[i][c]: f=A[i][c]; A[i]=[(x-f*y)%p for x,y in zip(A[i],A[r])]\n        r+=1\n    return m-r\nfor i in (53,54,61):\n    fam,z,A,B,a,b,c,lam,w0,al,be=data(i)\n    for p in (101,103):\n        n=(p-1)//2; W=md(w0,p); gk=1; tau=[]; s=0\n        for k in range(n+1):\n            if k: r_=ratg(fam,k); gk=gk*md(r_*k**3,p)*pow(k**3,-1,p)%p\n            s=(s+md(al+be*k,p)*gk*pow(W,k,p))%p; tau.append(s)\n        # restrict to j<=N where nonzero structure\n        N=p//3 if fam=='L54' else n\n        for d in (4,6,8):\n            rows=[[tau[j]*pow(j,e,p)%p for e in range(d+1)]+[(-tau[j-1]*pow(j,e,p))%p for e in range(d+1)] for j in range(1,N+1)]\n            print(i,p,'deg',d,'nullity',nullity(rows,p),'eqs',len(rows),'unk',2*d+2)\n"

SRC_YFORM = "# Leg32: Y(w), w=t(1-t)/16, as combination of R_i(t)*{K^2,K thK, (thK)^2}*{1,log(1-2t),log(1-t)} + R(t)*{1,logs}\nimport sympy as sp, sys\nfrom fractions import Fraction as Fr\nN=50\n# Y_k\ng=[Fr(1)]\nfor k in range(1,N): g.append(g[-1]*Fr(8*(2*k-1)**3,k**3))\nY=[Fr(0)];C=Fr(0)\nfor k in range(1,N):\n    C+= -Fr(16)**k/(32*k*k*Fr(sp.binomial(2*k,k))**2); Y.append(g[k]*C)\ndef mul(a,b): return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(N)]\ndef comp(ser, inner):  # ser(w) with w=inner(t) power series in t, inner[0]=0\n    out=[Fr(0)]*N; pw=[Fr(1)]+[Fr(0)]*(N-1)\n    for k in range(N):\n        if k>0: pw=mul(pw,inner)\n        if all(x==0 for x in pw): break\n        out=[o+ser[k]*x for o,x in zip(out,pw)]\n    return out\nwt=[Fr(0),Fr(1,16),Fr(-1,16)]+[Fr(0)]*(N-3)\nYt=comp(Y,wt)\nKc=[Fr(sp.binomial(2*k,k))**2/Fr(16)**k for k in range(N)]\nthK=[k*Kc[k] for k in range(N)]\nL1=[Fr(0)]+[-Fr(2)**k/k for k in range(1,N)]  # log(1-2t)\nL2=[Fr(0)]+[-Fr(1,k) for k in range(1,N)]     # log(1-t)\none=[Fr(1)]+[Fr(0)]*(N-1)\nprods={'KK':mul(Kc,Kc),'KdK':mul(Kc,thK),'dKdK':mul(thK,thK),'1':one}\nlogs={'':one,'L12t':L1,'L1t':L2}\nd=int(sys.argv[1]); e=int(sys.argv[2])\nq=[Fr(1),Fr(-2)]+[Fr(0)]*(N-2)\nlhs=Yt\nfor _ in range(e): lhs=mul(lhs,q)\ncols=[];names=[]\nfor pn,pv in prods.items():\n    for ln,lv in logs.items():\n        b=mul(pv,lv)\n        for j in range(d+1):\n            cols.append([Fr(0)]*j+b[:N-j]); names.append(f'{pn}{ln}*t^{j}')\nM=sp.Matrix([[cols[c][k] for c in range(len(cols))] for k in range(N)]); rhs=sp.Matrix(lhs)\nprint(len(names),'unknowns')\ntry:\n    sol,params=M.gauss_jordan_solve(rhs)\n    print('SOLUTION',{names[i]:sol[i] for i in range(len(names)) if sol[i]!=0},params)\nexcept ValueError: print('no solution',d,e)\n"

SRC_KFORM = "# Look for K = sum_i R_i(u) * basis_i(u), basis in {F, thF, 1, F*Lg, thF*Lg, Lg, Lg^2 F,...}, Lg=log(1-ru), R_i = poly/(1-ru)^e\nimport sympy as sp\nfrom fractions import Fraction as Fr\nimport sys\nfam=sys.argv[1] if len(sys.argv)>1 else 'L32'\nr=16 if fam=='L32' else 27\ndef hr(k): return Fr(r)*Fr((2*k-1)**2,4*k*k) if fam=='L32' else Fr(r)*Fr((3*k-1)*(3*k-2),9*k*k)\nN=60\nh=[Fr(1)]\nfor k in range(1,N): h.append(h[-1]*hr(k))\nK=[Fr(0)]; s=Fr(0)\nfor k in range(1,N):\n    s+=Fr(r)**k/(k*k*h[k]); K.append(h[k]*s)\nF=h[:]; thF=[k*h[k] for k in range(N)]\nLg=[Fr(0)]+[-Fr(r)**k/k for k in range(1,N)]\ndef mul(a,b): return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(N)]\none=[Fr(1)]+[Fr(0)]*(N-1)\nbases={'F':F,'thF':thF,'1':one,'FL':mul(F,Lg),'thFL':mul(thF,Lg),'L':Lg,'LL':mul(Lg,Lg),'FLL':mul(F,mul(Lg,Lg))}\nd=int(sys.argv[2]) if len(sys.argv)>2 else 3; e=int(sys.argv[3]) if len(sys.argv)>3 else 2\n# K*(1-ru)^e = sum_i P_i(u) b_i\ninv=[Fr(1)]+[Fr(0)]*(N-1)\nq=[Fr(1),Fr(-r)]+[Fr(0)]*(N-2)\nKe=K\nfor _ in range(e): Ke=mul(Ke,q)\ncols=[];names=[]\nfor nm,b in bases.items():\n    for j in range(d+1):\n        col=[Fr(0)]*j+b[:N-j]; cols.append(col); names.append(f'{nm}*u^{j}')\nM=sp.Matrix([[cols[c][k] for c in range(len(cols))] for k in range(N)])\nrhs=sp.Matrix([Ke[k] for k in range(N)])\ntry:\n    sol,params=M.gauss_jordan_solve(rhs)\n    print('SOLUTION', {names[i]:sol[i] for i in range(len(names)) if sol[i]!=0}, params)\nexcept ValueError as ex:\n    print('no solution', d,e)\n"

SRC_RECTEST = "# does a_N(y)=sum_k C(N,k)^2 C(N+k,k) y^k satisfy order-2 recurrence in N (poly coeffs deg<=3 in N) for fixed y? and is b~ annihilated too?\nimport sympy as sp\nfrom fractions import Fraction as Fr\nfrom math import comb\ndef a(N,y): return sum(comb(N,k)**2*comb(N+k,k)*y**k for k in range(N+1))\ndef bt(N,y):\n    s=Fr(0); tot=Fr(0)\n    for k in range(N+1):\n        if k>0: s+=Fr((-1)**(k-1),k*k*comb(N,k)*comb(N+k,k))\n        tot+=comb(N,k)**2*comb(N+k,k)*Fr(y)**k*s\n    return tot\nfor y in (Fr(1),Fr(1,4),Fr(-1,8)):\n  for order in (2,3):\n    deg=3\n    unk=sp.symbols('c0:%d'%((order+1)*(deg+1)))\n    eqs=[]\n    for N in range(order,order+(order+1)*(deg+1)+6):\n        e=0\n        for i in range(order+1):\n            poly=sum(unk[i*(deg+1)+d]*N**d for d in range(deg+1))\n            e+=poly*sp.Rational(a(N-i,y))\n        eqs.append(e)\n    sol=sp.solve(eqs,unk,dict=True)\n    nontriv=[s for s in sol if any(v!=0 for v in s.values())] if sol else []\n    # check if solution space nontrivial: use matrix rank\n    M=sp.Matrix([[sp.diff(e,u) for u in unk] for e in eqs])\n    ns=M.nullspace()\n    print('y',y,'order',order,'nullity',len(ns))\n    if ns:\n        v=ns[0]\n        # test on b~\n        ok=True\n        for N in range(order,order+8):\n            e=sum(sum(v[i*(deg+1)+d]*N**d for d in range(deg+1))*sp.Rational(bt(N-i,y)) for i in range(order+1))\n            if e!=0: ok=False\n        print('   annihilates b~ (no constant)?',ok)\n        break\nprint('---- companion test')\nfor y in (Fr(1,4),Fr(-1,8),Fr(1,64)):\n    order=3;deg=3\n    unk=sp.symbols('c0:%d'%((order+1)*(deg+1)))\n    eqs=[sum(sum(unk[i*(deg+1)+d]*N**d for d in range(deg+1))*sp.Rational(a(N-i,y)) for i in range(order+1)) for N in range(order,order+(order+1)*(deg+1)+6)]\n    M=sp.Matrix([[sp.diff(e,u) for u in unk] for e in eqs]); v=M.nullspace()[0]\n    P=lambda i,N: sum(v[i*(deg+1)+d]*N**d for d in range(deg+1))\n    c=sp.symbols('c')\n    for sgn in (0,1):\n      for hname,hf in (('alt2',lambda m:Fr((-1)**(m-1),m*m)),('inv2',lambda m:Fr(1,m*m)),('y2',lambda m: Fr(1,m*m)*y**(-m)),('ym2',lambda m: Fr((-1)**(m-1),m*m)*y**(-m))):\n        def e(N): return sum(hf(m) for m in range(1,N+1))\n        rows=[]\n        for N in range(order,order+8):\n            val=sum(P(i,N)*(sp.Rational(bt(N-i,y))*(-1)**((N-i)*sgn) + c*sp.Rational(e(N-i)*a(N-i,y))) for i in range(order+1))\n            rows.append(sp.expand(val))\n        s=sp.solve(rows[:1],c); s=list(s) if not isinstance(s,dict) else [s[c]]\n        if s and all(sp.simplify(r.subs(c,s[0]))==0 for r in rows): print('y',y,'sign',sgn,hname,'c=',s[0])\n    print('y',y,'done')\n"

def _run(src, argv):
    import sys as _s
    _s.argv = ['x'] + argv
    g = dict(globals()); g['__name__'] = '__main__'
    exec(src, g)
if __name__ == '__main__':
    import sys as _s
    a = _s.argv[1:]
    if not a: print(__doc__); _s.exit()
    if a[0] == '--harm': _run(SRC_HARMFIT, a[1:])
    elif a[0] == '--frob':
        g = dict(globals()); exec(SRC_HARMFIT.split("if __name__=='__main__':")[0], g); globals().update(g)
        _run(SRC_FROBFIT, a[1:])
    elif a[0] == '--tau': _run(SRC_TAUHYP, [])
    elif a[0] == '--clos':
        for d in (1, 2, 3):
            for e in (0, 1, 2, 3): _run(SRC_YFORM, [str(d), str(e)])
        for d in (2, 4):
            for e in (0, 1, 2): _run(SRC_KFORM, ['L32', str(d), str(e)])
    elif a[0] == '--apery': _run(SRC_RECTEST, [])
