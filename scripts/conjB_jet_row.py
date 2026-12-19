"""obs:jetrow / cor:Efinite (2026-12-19): the first row of the Frobenius matrix of the Eisenstein extension in the jet basis of theta o L_3,
(Phi_0j - a m_j(x^p) p^3 xi_0, j=0,1,2;  a(x^p) p^3 xi_0), is congruent mod p^4 (last entry: xi_0 mod p) to polynomials of degree < 2p.
Usage: python3 conjB_jet_row.py a b c z A B D p1 p2 ..."""
import sys; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import conjB_anomaly_split as S, cm_line_cfamily as C
from fractions import Fraction as Fr
# monkeypatch run to also return Phi and xi0
src=open(S.__file__).read()
a,b,c=map(int,sys.argv[1:4]); z=Fr(sys.argv[4]); A,B,D=map(int,sys.argv[5:8])
for p in map(int,sys.argv[8:]):
    ns={'__file__':S.__file__}
    code=src.replace("    return dict(Eser=E,","    G['Phi']=Phi; G['xi0']=xi0\n    return dict(Eser=E,")
    code=code.replace("def run(a,b,c,z,A,B,p,D=None,quiet=False):","G={}\ndef run(a,b,c,z,A,B,p,D=None,quiet=False):")
    code=code.split("if __name__=='__main__':")[0]
    exec(compile(code,'x','exec'),ns)
    r=ns['run'](a,b,c,z,A,B,p,D); Phi=ns['G']['Phi']; xi0=ns['G']['xi0']; M=r['M']; mod=p**4
    am=[[0,2*b,-12*c],[0,2*(a+2*b),-44*c],[0,6*a,-48*c]]   # a*m0, a*m1, a*m2 as polys in x
    rp=ns['H'].r_coeffs(a,b,c,p,3,scale=p)
    ax=[1,-4*a,16*c]
    E3=[0]*M
    for n in range(M):
        for d,cf in enumerate(ax):
            if n>=d*p: E3[n]=(E3[n]+cf*xi0[n-d*p])%p
    nz=[n for n in range(M) if E3[n]]
    print(p,'a(x^p) xi0 mod p support',min(nz),max(nz))
    for j in range(3):
        E=[C.md(Phi[0][j][n],mod) for n in range(M)]
        for n in range(M):
            for d,cf in enumerate(am[j]):
                if cf and n>=d*p: E[n]=(E[n]-cf*p**3*xi0[n-d*p])%mod
        nz=[n for n in range(M) if E[n]]
        print(p,'j',j,'support of Phi0j - a m_j(x^p) p^3 xi0 mod p^4:',min(nz) if nz else None,max(nz) if nz else None,'M',M,flush=True)
