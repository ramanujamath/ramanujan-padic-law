"""Hou-Mu seed (7) (arXiv:2604.22377, eq. (2.12)) and its 5-fold tying.

seed7(k,a,b,c,d,e,f) as in the paper.  Checks:
 (1) bilateral sum over k is invariant under a->a+1, f->f+1 (seed property);
 (2) the seed is symmetric in a,...,e;
 (3) the tied seed T(k,A,f) = seed7(k,(A+j)/5 (j=0..4), f) has
     sum_k T(k,A+1,f) = sum_k T(k,A,f).
"""
import mpmath as mp
mp.mp.dps = 30
G, RG = mp.gamma, mp.rgamma

def seed7(k, a, b, c, d, e, f):
    S = a + b + c + d + e
    num = [a+k, b+k, c+k, d+k, e+k, 3*f-S+1+k,
           S-a-2*f, S-b-2*f, S-c-2*f, S-d-2*f, S-e-2*f]
    den = [f-a+1+k, f-b+1+k, f-c+1+k, f-d+1+k, f-e+1+k, S-2*f+k,
           a+b-f, a+c-f, a+d-f, a+e-f, b+c-f, b+d-f, b+e-f, c+d-f, c+e-f, d+e-f]
    v = mp.cos(mp.pi*f) * (f + 2*k)      # (-1)^f taken as cos(pi f) for real f
    for x in num: v *= G(x)
    for x in den: v *= RG(x)
    return v

def bisum(fun, K=4000):
    return mp.nsum(lambda k: fun(k), [-mp.inf, mp.inf])

if __name__ == '__main__':
    a,b,c,d,e,f = [mp.mpf(x) for x in ('0.131','0.272','0.413','0.337','0.1915','0.71')]
    f = mp.mpf(3)  # integer f so that (-1)^f is a sign; test shifts in a only
    base = bisum(lambda k: seed7(k,a,b,c,d,e,f))
    print('S          ', base)
    print('S(a+1)     ', bisum(lambda k: seed7(k,a+1,b,c,d,e,f)))
    print('S(b+1)     ', bisum(lambda k: seed7(k,a,b+1,c,d,e,f)))
    print('S(f+1)     ', bisum(lambda k: seed7(k,a,b,c,d,e,f+1)))
    print('sym (a<->e)', bisum(lambda k: seed7(k,e,b,c,d,a,f)))
    A = mp.mpf('0.37')
    T = lambda k, A, f: seed7(k, *[(A+j)/5 for j in range(5)], f)
    print('tied S(A)  ', bisum(lambda k: T(k,A,f)))
    print('tied S(A+1)', bisum(lambda k: T(k,A+1,f)))
