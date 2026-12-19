import sympy as sp, itertools
x=sp.symbols('x')
def sunit_args(gens, rng=range(-2,3), consts=(1,-1)):
    out=set()
    for e in itertools.product(rng,repeat=len(gens)):
        f0=sp.Integer(1)
        for g,k in zip(gens,e): f0*=g**k
        for c in consts:
            f=sp.together(c*f0)
            if f in (0,1) or f.is_number and False: pass
            g=sp.factor(1-f)
            if g==0: continue
            # check 1-f is monomial in gens times constant
            num,den=sp.fraction(sp.factor(g))
            ok=True
            for part in (num,den):
                for fac,mult in sp.factor_list(part)[1]:
                    if not any(sp.simplify(fac/gg).is_number for gg in gens if not gg.is_number):
                        ok=False
            if ok: out.add(sp.simplify(f))
    return out
if __name__=='__main__':
    gens=[x,1-x,1+x,sp.Integer(2)]
    A=sunit_args(gens)
    A=[a for a in A if not a.is_number]
    print(len(A)); print(sorted(A,key=str))
