#!/usr/bin/env python3
"""L8 at 1/800 (lem:L8m800CL): the weight-one newform g of S_1^new(192, chi_-24) is Hecke's theta series f_phi of an odd
ray class character phi of F = Q(sqrt6) of conductor p2^3 * infinity_1 (p2 the prime above 2), checked against the
q-expansion of g up to n = 97 (Sturm bound for M_1(Gamma_0(192)) is 32). Then the explicit part of the Charollois-Li
coefficients c_phi(n) = sum_{(lambda), N = n} (1/2)(phibar(lambda) - phibar(lambda')) log|lambda/lambda'| (mod Z[i] log eps),
for n <= 100; the split primes that contribute are those with phi(p) != phi(p'), i.e. a_p(g) = 0 for split p.
Usage: python3 cl_phi_800.py -> data/anomalous/families/motz/l8_800_cl_phi.txt"""
import cypari2, os
pari = cypari2.Pari(); pari.allocatemem(2 * 10 ** 9); pari.set_real_precision(40)
pari('bnf=bnfinit(x^2-6,1); P2=idealprimedec(bnf,2)[1]; NMAX=100; IL=ideallist(bnf,NMAX);')
# q-expansion of g (data/anomalous/families/motz/l8_800_weight_one.txt), y = i
pari('gl=vector(NMAX); gl[1]=1;gl[3]=I;gl[9]=-1;gl[19]=-2*I;gl[25]=-1;gl[27]=-I;gl[43]=2*I;gl[49]=-1;gl[57]=2;gl[67]=2*I;gl[73]=2;gl[75]=-I;gl[81]=1;gl[97]=-2;')
pari('bnr=bnrinit(bnf,[idealpow(bnf,P2,3),[1,0]],1);')
out = [f'ray class group mod p2^3*inf_1: cyc = {pari("bnr.cyc")}']
# find the character giving g
pari('''phiv(ch,id)=if(idealval(bnf,id,P2)>0,0,chareval(bnr,ch,id,[I,4]))''')
pari('''thetaco(ch)=vector(NMAX,n,my(L=IL[n]);sum(j=1,#L,phiv(ch,L[j])))''')
for c in range(4):
    ok = pari(f'thetaco([{c}])==gl')
    okb = pari(f'thetaco([{c}])==conj(gl)')
    out.append(f'character [{c}]: f_phi = g up to n=100: {ok}; = gbar: {okb}; conductor {pari(f"bnrconductor(bnr,[{c}])")}')
    if ok == 1: CH = c
pari(f'ch=[{CH}];')
out.append(f'g = f_phi with phi = character [{CH}] (order {pari("charorder(bnr.cyc,ch)")})')
pari('eps=bnf.fu[1]; sg=select(s->s!=x,nfgaloisconj(bnf))[1]; le=log(abs(nfeltembed(bnf,eps)[1]));')
pari('''clterms(n)=my(L=IL[n],res=List());for(j=1,#L,my(id=L[j],g=bnfisprincipal(bnf,id,1)[2],lc=nfgaloisapply(bnf,sg,g),idc=idealhnf(bnf,lc),a=conj(phiv(ch,id)),b=conj(phiv(ch,idc)),co=(a-b)/2,lv=abs(nfeltembed(bnf,g)[1]/nfeltembed(bnf,lc)[1]),r=log(lv)/le);if(abs(co)>1e-20&&abs(r-round(r))>1e-20,listput(res,[lift(nfbasistoalg(bnf,g)),co,lv])));res''')
out.append(f'fundamental unit: {pari("lift(eps)")}')
out.append('explicit part of c_phi(n), n <= 100, as sum over ideals (lambda) of norm n (generator lambda shown) of (1/2)(phibar(l)-phibar(lc))*log|l/lc|:')
for n in range(1, 101):
    terms = pari(f'clterms({n})')
    if len(terms) > 0:
        out.append(f'  n={n}: ' + '; '.join(f'lambda={t[0]}, coeff={t[1]}, |lambda/lambda\'|={str(t[2])[:22]}' for t in terms))
out.append('(n with no line: the explicit part is a multiple of log eps, absorbed in the Z[i] log eps ambiguity)')
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../data/anomalous/families/motz/l8_800_cl_phi.txt'), 'w').write('\n'.join(out) + '\n')
print('\n'.join(out))
