from tests2 import *
import random, sympy as sp, sys
def reps(e=3):
    r = [(1, 0, c, 1) for c in range(2**e)] + [(0, -1, 1, d) for d in range(0, 2**e, 2)]
    return [tuple(Fr(x) for x in k) for k in r]
R = reps()
pairs = [(k1, k2) for k1 in R for k2 in R]
def sample(rng, B_):
    while True:
        c = tuple(rng.choice([x for x in range(1, 2**B_) if v2i(x) < 2]) for _ in range(2))
        X0 = tuple(rng.randrange(8) for _ in range(4))
        if (X0[0]*X0[3]-X0[1]*X0[2] + c[0]*c[1]) % 8 == 0: return X0, c
if __name__ == '__main__':
    rng = random.Random(int(sys.argv[1]))
    B_ = int(sys.argv[2]); NT = int(sys.argv[3])
    cols = []
    for _ in range(NT):
        X0, c = sample(rng, B_)
        col = [Fsec_fast(X0, c, B_, k1, k2) for (k1, k2) in pairs]
        if any(col): cols.append(col)
    import flint, time
    t0=time.time()
    M = flint.fmpq_mat(len(pairs), len(cols), [cols[j][i] for i in range(len(pairs)) for j in range(len(cols))]) if False else None
    M = flint.fmpq_mat([[flint.fmpq(x.numerator, x.denominator) for x in col] for col in cols])
    print('B =', B_, 'nonzero test sections:', len(cols), 'of', NT, ' rank on the 144 coset pairs:', M.rank(), 'time', time.time()-t0)
