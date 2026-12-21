"""Round 6 of the conj:P3 thread: proof of the identity (*_2) Phi_2(D p^2) = 2(a_p(f) - eps_p p) (sec/cycles.tex,
prop:P3two), f = 6.4.a.a, through two weight-5/2 theta products and the Shimura correspondence.

  G (D = -4)  = (sum_{y odd} chi_{-3}(y) y q^{y^2}) * theta_A(q^2),     G' (D = -8) = (sum_w chi_{-3}(w) w q^{2w^2}) * theta_A(q),
  theta_A = sum_n r_A(n) q^n,  A = x^2 + xy + y^2  (r_A(n) = 6 sum_{d|n} chi_{-3}(d) for n >= 1),
so that Phi_2(D p^2) = b(3p^2)/3, b the coefficients of G resp. G'.  This script checks, with PARI/GP's mf package:
 (1) G is in S_{5/2}(Gamma_0(144)) and G' in S_{5/2}(Gamma_0(144), chi_8) (coefficients far beyond the Sturm bound of
     Gamma_0(576), a level on which both products are modular);
 (2) T(p^2) G = a_p(f) G and T(p^2) G' = a_p(f) G' for p = 5, 7, 11, 13, 17 (exact linear algebra in the space);
 (3) among the weight-4 newforms of level dividing 72 (the Shimura-Niwa target), only f has (a_5, a_7, a_11, a_13) =
     (6, -16, 12, 38).
Then Shimura's formula b(n p^2) = a_p b(n) - chi(p)(n/p) p b(n) - p^3 b(n/p^2) at n = 3, b(3) = 6, gives (*_2) for every
p >= 5 split in Q(sqrt D).  Output: data/anomalous/p3_gz_shimura.json.
"""
import json, os, cypari2
HERE = os.path.dirname(os.path.abspath(__file__))
P = cypari2.Pari(); P.allocatemem(6 * 10**9)
L = 1500
P(f'L={L}; chi3(n)=kronecker(-3,n);')
P('thA=Vec(1+6*sum(n=1,L,sumdiv(n,d,chi3(d))*q^n)+O(q^(L+1)))')
P('G1=sum(y=1,sqrtint(L),if(y%2,chi3(y)*y*q^(y^2),0))*subst(Ser(thA,q),q,q^2)+O(q^(L+1))')
P('G2=sum(w=1,sqrtint(L\\2),chi3(w)*w*q^(2*w^2))*Ser(thA,q)+O(q^(L+1))')
P('fv=Vec((eta(q+O(q^200))*eta(q^2+O(q^200))*eta(q^3+O(q^200))*eta(q^6+O(q^200)))^2)')
out = {'membership': {}, 'hecke': {}, 'newforms_level_dividing_72': []}
for nm, chi in [('G1', '1'), ('G2', '8')]:
    P(f'mf=mfinit([144,5/2,{chi}],1)')
    P(f'big=mfinit([576,5/2,{chi}],1)')
    nb = int(P('mfsturm(big)')) + 50
    in144 = len(P(f'mftobasis(mf, concat(0,vector({nb},n,polcoef({nm},n))),1)')) > 0
    out['membership'][nm] = {'space': f'S_5/2(Gamma_0(144), {chi})', 'dim': int(P('mfdim(mf)')),
                             'coefficients_compared': nb, 'sturm_576': int(P('mfsturm(big)')), 'in_space': in144}
    P(f'co=mftobasis(mf, concat(0,vector({nb},n,polcoef({nm},n))))')
    out['hecke'][nm] = {}
    for p in [5, 7, 11, 13, 17]:
        P(f'H=mfheckemat(mf,{p*p})')
        out['hecke'][nm][p] = {'a_p(f)': int(P(f'fv[{p}]')), 'eigen': bool(int(P(f'H*co==fv[{p}]*co')))}
for d in [1, 2, 3, 4, 6, 8, 9, 12, 18, 24, 36, 72]:
    P(f'mfn=mfinit([{d},4],0); E=mfeigenbasis(mfn)')
    for i in range(int(P('#E'))):
        cf = P(f'mfcoefs(E[{i+1}],13)')
        out['newforms_level_dividing_72'].append({'level': d, 'a_5,7,11,13': [str(cf[p]) for p in (5, 7, 11, 13)]})
match = [r for r in out['newforms_level_dividing_72'] if r['a_5,7,11,13'] == ['6', '-16', '12', '38']]
out['unique_match'] = match
print(json.dumps(out['membership'])); print(json.dumps(out['hecke'])); print('matches:', match)
json.dump(out, open(os.path.join(HERE, '..', 'data', 'anomalous', 'p3_gz_shimura.json'), 'w'), indent=1)
