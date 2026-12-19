import sys; sys.path.insert(0,'.')
import pickle
A,K=pickle.load(open('kernel_full_4.pkl','rb'))
s1=set(pickle.load(open('ker_sols_1.pkl','rb'))); s3=set(pickle.load(open('ker_sols_3.pkl','rb')))
both=sorted(s1&s3,key=lambda t:sum(len(K[i]) for i in t))
print(len(both))
for t in both[:3]:
    print('pair',t,[len(K[i]) for i in t])
for i in both[0]:
    print('--- relation',i)
    for k,v in sorted(K[i].items(),key=str): print('  ',v,k)
