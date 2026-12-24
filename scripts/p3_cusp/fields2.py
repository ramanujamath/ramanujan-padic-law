"""The completions F_2 = Q_2(sqrt d_F) for the seven big-CM (10,3,9) series (sec/cycles.tex, rem:P3Clocal):
d is matched with the representative r in {-1, 2, -2, -5, 10, -10} (ramified classes) with d/r in Q_2^{x2}."""
def sqclass(x):
    v = 0
    while x % 2 == 0: x //= 2; v += 1
    return v % 2, x % 8
REPS = [-1, 2, -2, -5, 10, -10]
for z, d in [('-1/12', 3), ('1/100', 6), ('-1/108', 7), ('1/324', 10), ('-1/2700', 19), ('-1/24300', 31), ('1/39204', 34)]:
    print(z, d, [r for r in REPS if sqclass(d) == sqclass(r)][0])
