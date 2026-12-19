import sys; sys.path.insert(0,'.')
from d2 import *
from pnum import numeval
def run(i,fname='../kernel_reg_4.pkl'):
    F=load_rel(i,fname)
    print('== relation',i,'terms',len(F.d),'numeric',numeval(F,43))
    S=split(D(F))
    print(' node bases',list(S.keys()))
    for b,G in S.items():
        dg=split(D(G))
        print(' node',b,'terms',len(G.d),'DG formal zero',not dg,'numeric',numeval(G,43))
        P=check_poles(G); print('   poles al-mu',P)
        r0=value_at(G,0); print('   r0',dict(r0.d))
        for k,c,dX,a,nl in deg_inf(G):
            if dX>=1 and a>0 or dX==0 and a>=2: print('   inf-issue dX',dX,'a',a,'nl',nl,c,[(at[0],at[1],str(ARG[at[2]])) if at[0]=='L' else at for at in k])
    print(' top poles',check_poles(F))
    return F,S
if __name__=='__main__':
    for i in map(int,sys.argv[1:]): run(i)
