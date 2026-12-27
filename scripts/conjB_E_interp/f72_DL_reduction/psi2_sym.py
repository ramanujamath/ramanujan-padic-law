"""Round 35 for (17,6,72) (E): the two identities behind thm:Elawall, symbolically.
Signed g_k=(-1)^k f_k, s_k=(-1)^(k-1) sigma_k, Casoratian C_j=g_{j-1}s_j-g_j s_{j-1}=(-8)^(j-1)/j^2.
 (a) with A'_j=(7/18) j^2(4g_{j-1}-g_j), S'_j=(7/18) j^2(4s_{j-1}-s_j) (the eps-parts of the A and S laws up to a constant),
     g_{j-1}(S'_j-S'_{j-1}) - s_{j-1}(A'_j-A'_{j-1}) = -(7/12) j^2 C_j;
 (b) unsigned laws y_{jp-1} == 8^{j(p-1)}(y_{j-1}(1+j^3eps/3)+(7/48)j^3 eps y_j), y_{jp} == y_j(1-j^3eps/3)+(7/6)j^3 eps y_{j-1}
     (y=f, p^2 sigma): by Cramer, y_{(t+1)p-1} = rho(t) y_{tp} + Z(t) y_{tp-1} with
     rho(t) == 8^{(t+1)(p-1)}(1+c(t)eps), c(t)=((t+1)^3+t^3)/3+(7/48)(t+1)(7t^2+7t+2), Z(t) == 8^{p-1}(7/6)t^2 eps (mod eps^2);
     and the laws respect the Casoratian to first order in eps."""
import sympy as sp
j, t, e = sp.symbols('j t eps')
g0, g1, s0, s1 = sp.symbols('g0 g1 s0 s1')  # g_{j-1}, g_j, s_{j-1}, s_j (signed)
# signed recurrence: j^2 y_j = -(7j^2-7j+2) y_{j-1} + 8(j-1)^2 y_{j-2}  =>  y_{j-2}
ym2 = lambda y1, y0: (j**2 * y1 + (7 * j**2 - 7 * j + 2) * y0) / (8 * (j - 1)**2)
gm, sm = ym2(g1, g0), ym2(s1, s0)
C = g0 * s1 - g1 * s0
F = lambda k, a, b: sp.Rational(7, 18) * k**2 * (4 * a - b)
lhs = g0 * (F(j, s0, s1) - F(j - 1, sm, s0)) - s0 * (F(j, g0, g1) - F(j - 1, gm, g0))
print('(a):', sp.simplify(lhs + sp.Rational(7, 12) * j**2 * C) == 0)
# (b) unsigned, normalized: factor 8^{t(p-1)} etc. kept as symbols
f0, f1, f2, u0, u1, u2 = sp.symbols('f0 f1 f2 u0 u1 u2')  # f_{t-1}, f_t, f_{t+1}; sigma likewise
P = 7 * (t + 1) * t + 2
f2v = (P * f1 + 8 * t**2 * f0) / (t + 1)**2; u2v = (P * u1 + 8 * t**2 * u0) / (t + 1)**2
a = sp.Rational(7, 48)
lawm1 = lambda k, ykm1, yk: ykm1 * (1 + k**3 * e / 3) + a * k**3 * e * yk      # times 8^{k(p-1)}
law0 = lambda k, yk, ykm1: yk * (1 - k**3 * e / 3) + sp.Rational(7, 6) * k**3 * e * ykm1
X, Y = sp.symbols('X Y')  # X = 8^{t(p-1)}, Y = 8^{p-1}
M = sp.Matrix([[law0(t, f1, f0), X * lawm1(t, f0, f1)], [law0(t, u1, u0), X * lawm1(t, u0, u1)]])
rhs = sp.Matrix([X * Y * lawm1(t + 1, f1, f2v), X * Y * lawm1(t + 1, u1, u2v)])
sol = M.LUsolve(rhs)
rho = sp.series(sp.simplify(sol[0]), e, 0, 2).removeO()
Zt = sp.series(sp.simplify(sol[1]), e, 0, 2).removeO()
c = ((t + 1)**3 + t**3) / 3 + a * (t + 1) * (7 * t**2 + 7 * t + 2)
print('(b) rho:', sp.simplify(rho - X * Y * (1 + c * e)) == 0, ' Z:', sp.simplify(Zt - Y * sp.Rational(7, 6) * t**2 * e) == 0)
cas = sp.expand(law0(t, f1, f0) * lawm1(t, u0, u1) - law0(t, u1, u0) * lawm1(t, f0, f1))
print('    Casoratian to first order:', sp.simplify(cas.coeff(e, 1)) == 0)
