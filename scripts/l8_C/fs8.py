import sys; sys.path.insert(0,'.')
from fs7 import *
A4=[x,1-x,1/x,1/(1-x),x/(x-1),(x-1)/x]
for nm in (3,4):
    try:
        out,cst=derive(A4,(x,1),nmon=nm)
        for k,v in out.items(): print(v,k)
        print('const',cst,'nterms',len(out)); pickle.dump((A4,out,cst),open('formula_min_Zx1.pkl','wb')); break
    except TypeError: print('nmon',nm,'no')
