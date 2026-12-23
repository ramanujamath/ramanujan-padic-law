"""Exact Gamma_0(4)-equivalences used in the reduction of G^eps(tau_{-1/32},u_-) (brute search, exact integer arithmetic).
A CM point is encoded by its primitive positive form [A,B,C] (root (-B+sqrt(D))/(2A) in H);
gamma = [[a,b],[c,d]] sends the root of Q to the root of Q o gamma^{-1}."""
from fractions import Fraction as Fr
from math import gcd
def act(g, Q):
    a, b, c, d = g; A, B, C = Q
    # Q o g^{-1}, g^{-1} = [[d,-b],[-c,a]]: Q(d x - b y, -c x + a y)
    a2, b2, c2, d2 = d, -b, -c, a
    A2 = A*a2*a2 + B*a2*c2 + C*c2*c2
    B2 = 2*A*a2*b2 + B*(a2*d2 + b2*c2) + 2*C*c2*d2
    C2 = A*b2*b2 + B*b2*d2 + C*d2*d2
    return (A2, B2, C2)
def search(Q1, Q2, N=4, R=40):
    for c in range(-R, R+1):
        if c % N: continue
        for d in range(-R, R+1):
            if gcd(c, d) != 1: continue
            # a d - b c = 1
            for a in range(-R, R+1):
                if c == 0:
                    if a*d != 1: continue
                    for b in range(-R, R+1):
                        if act((a, b, c, d), Q1) == Q2: return (a, b, c, d)
                    continue
                if (a*d - 1) % c: continue
                b = (a*d - 1)//c
                if act((a, b, c, d), Q1) == Q2: return (a, b, c, d)
    return None
out = []
# W_4 X = (W_4(tau3/2), W_4((taue+1)/2)) = (-1/(2 tau3), -1/(2 taue + 2)) with tau3 = sqrt(-6)/2, taue = sqrt(-2)/2
# -1/(2 tau3) = sqrt(-6)/6 (form [6,0,1]); sigma P1 first coordinate W_2 tau3 = -1/(2 tau3): identical.
# -1/(2 taue+2) = -1/3 + sqrt(-2)/6 : form [6,4,1];  taue/(2 taue+1) = 1/3 + sqrt(-2)/6 : form [6,-4,1]
g = search((6, 4, 1), (6, -4, 1))
out.append('gamma in Gamma_0(4) with gamma(-1/(2 taue+2)) = taue/(2 taue+1): %s' % (g,))
print('\n'.join(out))
