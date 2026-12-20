import subprocess
def lll_rows(rows):
    mat='['+';'.join(','.join(str(x) for x in r) for r in rows)+']'
    script=f"M={mat}~; L=(M*qflll(M))~; for(i=1,#L[,1], print(Vec(L[i,])))\n"
    out=subprocess.run(['gp','-q','-s','2000000000'],input=script,capture_output=True,text=True,timeout=600).stdout
    res=[]
    for line in out.strip().splitlines():
        line=line.strip()
        if line.startswith('['): res.append([int(x) for x in line[1:-1].split(',')])
    return res
