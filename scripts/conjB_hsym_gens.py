import sys, json
sys.argv=[sys.argv[0]]+sys.argv[1:]
exec(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'conjB_hsym.py')).read().split("for k,v in found.items()")[0])
out=[]
for (wn,sg),lst in found.items():
    if wn.startswith('W1^'): continue
    for u,v,G in lst: out.append((G,sg,wn))
json.dump(out,open('gens_%s.json'%sys.argv[1].replace(',','_'),'w'))
print(len(out))
