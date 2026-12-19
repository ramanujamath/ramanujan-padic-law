"""The Atkin-Lehner twist drops out of the twisted average (lem:alcancel), z = 1/900, 1/10404.
For the four Heegner points tau_Q of disc D on X_0(6): chi_Delta(Q) G^eps(tau_Q,u_+) is constant, and
sum_Q chi_Delta(Q) G^eps(tau_Q,u_+) = 4 sum_Q chi_Delta(Q) G_2^{(6)}(tau_Q,u_+), with G_2^{(6)} the plain level-6 Green function
(lattice sums of g3_green_lattice.py, accuracy about 1e-5).
Result (2026-12-19): 1/900: chi G^eps = 0.16496 at all four points, ratio 3.99986; 1/10404: 0.12605, ratio 3.99958."""
import numpy as np, math, runpy, sys
import os
HERE = os.path.dirname(os.path.abspath(__file__))
G = runpy.run_path(os.path.join(HERE, "g3_green_lattice.py"), run_name="lib")
green, wmat = G['green'], G['wmat']
def Gx(t1,t2,N=6):
    v=[green(t1,t2,N,C) for C in (200,400,800)]; return v[-1]+(v[-1]-v[-2])/3
up=(3+1j*math.sqrt(3))/12
signs={2:-1,3:1,6:-1}
def Geps(t):
    tot=Gx(t,up)
    for Q,e in signs.items():
        A,B,C,D=wmat(6,Q); tot+=e*Gx(t,(A*up+B)/(C*up+D))
    return tot
cases={'1/900':(-8,[(6,0,7,-1),(42,0,1,1),(102,-96,23,-1),(138,-96,17,1)]),
       '1/10404':(-24,[(6,0,13,-1),(78,0,1,1),(174,-168,41,-1),(246,-168,29,1)])}
for z,(Dl,forms) in cases.items():
    ge=[];g6=[]
    for a,b,c,ch in forms:
        D=b*b-4*a*c; t=(-b+1j*math.sqrt(-D))/(2*a)
        ge.append(ch*Geps(t)); g6.append(ch*Gx(t,up))
    print(z,'chi*G^eps per point:',np.round(ge,6),' sum chi*G6 =',round(sum(g6),6),' sum chi*G^eps / sum chi*G6 =',round(sum(ge)/sum(g6),6))
