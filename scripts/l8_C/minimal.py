import sys; sys.path.insert(0,'.')
import core, orbit
from t14 import *
import fcmzv
orig_ls=core.lin_shuffle_rels
def run(no_ls=False,no_fermat=False,no_hr=False,no_landen=False,no_orbit_a=False):
    core.lin_shuffle_rels=(lambda w: []) if no_ls else orig_ls
    res=[]
    for pm in (1,3):
        core.std_extra(pm,r2=False,d1w3=False)
        if no_fermat: EXTRA.pop((1,pm),None)
        if not no_hr: EXTRA.setdefault((3,pm),[]).extend(frac_rel_to_P(r) for r in halfrange_rels())
        import io,contextlib
        f=io.StringIO()
        with contextlib.redirect_stdout(f): spaces,idxs=build(pm)
        words,idx=idxs[3]
        outside=[(k,z) for k in ('P','T12','L3') for z in ('1-i','1+i','(1+i)/2','(1-i)/2')]
        allidx=dict(idx)
        for o in outside: allidx[o]=len(allidx)
        S=Space(len(allidx))
        for piv,row in spaces[3].rows.items(): S.add(row)
        orels=orbit_rels(pm)
        if no_orbit_a: orels=[r for k,r in enumerate(orels) if k%4!=0]
        for r in orels+([] if no_landen else landen_rels(pm)): S.add({allidx[k]:v for k,v in r.items()})
        d=defaultdict(Fraction)
        for e in (1,3): d[((2,e),(1,0))]+=2; d[((3,e),)]+=2
        d[((2,0),(1,0))]-=Fraction(29,24)
        for e in (1,3):
            for k,c in prodw([((2,e),),((1,2),)]).items(): d[k]+=Fraction(-1,2)*c
        for k,c in prodw([((1,2),)]*3).items(): d[k]-=Fraction(1,6)*Fraction(-1,8)*c
        d[('L3','(1+i)/2')]+=4; d[('L3','(1-i)/2')]+=4
        res.append(not S.reduce(toP(d,allidx)))
    return res
for opts in [{},{'no_ls':True},{'no_fermat':True},{'no_hr':True},{'no_landen':True},{'no_orbit_a':True}]:
    print(opts, run(**opts), flush=True)
