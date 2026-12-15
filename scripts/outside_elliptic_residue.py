"""Laurent coefficient of g at the elliptic poles of the Franel^4 and Cooper 7 models.

Prints (2 pi i)^2 * lim (tau-tau_u)^2 g(tau) times r_u = lim s/x at tau_u = (-7+i)/10 (Franel^4, X_0(10), e=2)
and tau_u = (-9+i sqrt3)/14 (Cooper 7, X_0(7), e=3). Expected 2 m^2 with m the order of the pole of x in tau:
m = 4 (double pole in t, t - t_u ~ (tau-tau_u)^2) and m = 3 (simple pole in v, v - v_u ~ (tau-tau_u)^3).
Output: 32 and 18.
"""
import sys; sys.path.insert(0,'scripts')
import mpmath as mp
import outside_g1z_elliptic as M
mp.mp.dps=60
def xs(fam,t):
    f=M.FAM[fam]
    if fam=='franel4': return t*(1-3*t-4*t**2)/(1+4*t**2)**2, (1+2*t-4*t**2)*(1-8*t-4*t**2)/(1+4*t**2)**2
    return t/(1+13*t+49*t**2), (1-49*t**2)/(1+13*t+49*t**2)
for fam,tu in [('franel4',0.5j),('cooper7',complex(mp.polyroots([49,13,1])[0]))]:
    tau = mp.mpc(-0.7,0.1) if fam=="franel4" else mp.mpc(-9,mp.sqrt(3))/14
    if False:
        tau=M.solve_tau(fam, tu+1e-12)
    print(fam,'tau_u',mp.nstr(tau,20), 't', mp.nstr(M.tdata(fam,tau)[0],15))
    # g * (tau-tau_u)^2 limit, and r
    for eps in [mp.mpf("1e-4"),mp.mpf("1e-6"),mp.mpf("1e-8")]:
        tt=tau+eps*mp.mpc(0.3,0.7)
        t,th,thh=M.tdata(fam,tt)
        h=mp.mpf('1e-20')
        x0,s0=xs(fam,t)
        # theta x = dx/dt * theta t
        dt=mp.mpf("1e-40")
        x1,_=xs(fam,t+dt); dxdt=(x1-x0)/dt
        thx=dxdt*th
        g=2*thx**2/(x0*s0)
        a2=g*(tt-tau)**2*(2j*mp.pi)**2
        r=s0/x0
        print('  eps',eps,' (2 pi i)^2 g (tau-tau_u)^2 =',mp.nstr(a2,12),'  r=',mp.nstr(r,12), ' a2*r =', mp.nstr(a2*r,12))
