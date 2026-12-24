"""Shared functions for elawj.py and elawj_sym.py (round 31)."""
import os, sys
from fractions import Fraction as Fr
from math import comb
def H(n, s=1): return sum(Fr(1, i**s) for i in range(1, n + 1))
fseq = lambda k: sum(comb(k, j)**3 for j in range(k + 1))
def small(J):
    g = [Fr(1), Fr(-2)]; s = [Fr(0), Fr(1)]
    for k in range(2, J + 1):
        g.append((-(7 * k * k - 7 * k + 2) * g[k - 1] + 8 * (k - 1)**2 * g[k - 2]) / k**2)
        s.append((-(7 * k * k - 7 * k + 2) * s[k - 1] + 8 * (k - 1)**2 * s[k - 2]) / k**2)
    A = [Fr(0)]; S = [Fr(0)]
    for i in range(1, J + 1):
        A.append(A[-1] + g[i - 1] / i); S.append(S[-1] + s[i - 1] / i)
    E = [8 * (s[k] * A[k] - g[k] * S[k]) for k in range(J + 1)]
    sig = [(1 if (k - 1) % 2 == 0 else -1) * s[k] for k in range(J + 1)]          # unsigned sigma
    return g, s, A, S, E, sig
def sigcoef(j, sig):
    t = 4 * j**3 * sig[j - 1]
    for l in range(j + 1):
        b = H(l, 2) + H(j - l, 2) + 3 * (H(l) - H(j - l))**2
        t += comb(j, l)**3 * (Fr(2 * j, 3) - j * l * (j - l) * b - 2 * j * (2 * l - j) * (H(l) - H(j - l)))
    return t / 8
def dvals(J, g):
    e = []; d = [Fr(0)]
    for j in range(1, J + 1):
        c = [Fr(1)]
        for i in range(1, j): c.append(c[-1] * (1 - Fr(j * j, i * i)))
        R = sum(c[i]**2 * (Fr(7, 3) * j * j - Fr(7, 6) * (2 * i + 1)) for i in range(j)) + Fr(7, 6) * j * j * sum(c[i] * g[i] for i in range(j))
        e.append((R - sum(c[i] * e[i] for i in range(j - 1))) / c[j - 1]); d.append(sum(e))
    return d
