from weil2 import *
rng = random.Random(7)
for nm, A in (('A1', A1), ('A2', A2)):
    sg, g, W = fix_w(A)[0]
    R = Rep(A, W)
    bad = 0; tot = 0
    for _ in range(40):
        k, l = randk(rng), randk(rng)
        if not mateq(matmul(R.omega(k), R.omega(l)), R.omega(kmul(k, l))): bad += 1
        tot += 1
    # right K(8)-invariance of the evaluation-at-0 row: omega(k k') row 0 = omega(k) row 0 for k' = 1 mod 8
    bad2 = 0
    for _ in range(20):
        k = randk(rng)
        while True:
            kp = randk(rng)
            if all(mod2e(x - y, 3) == 0 for x, y in zip(kp, (1, 0, 0, 1))): break
            kp = (1+8*Fr(rng.randrange(8)), 8*Fr(rng.randrange(8)), 8*Fr(rng.randrange(8)), None)
            kp = (kp[0], kp[1], kp[2], (1+kp[1]*kp[2])/kp[0]); break
        if not all(R.omega(k)[0][y] == R.omega(kmul(k, kp))[0][y] for y in range(A.size)): bad2 += 1
    print(nm, 'homomorphism failures', bad, 'of', tot, '; K(8) right-invariance failures of row 0:', bad2)
