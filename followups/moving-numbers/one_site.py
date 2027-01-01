"""Independent velocity check. Read the same particle at the same tick."""
from itertools import product
from fractions import Fraction as Q

def force(d):
    y=Q(min(480,abs(d)),24)
    return (-1 if d<0 else 1)*int(4*y+y**3+Q(1,2))


def experiment(h,t,a,b,mode):
    # Both input packets are unit bumps. Product uses a different launch pair.
    ra,lb=(-t,t) if mode=="+" else (-t+1,t-3)
    w=t+4
    x=[h*i for i in range(-w,w+1)]
    v=[0]*len(x)
    for amp,pos,dr in ((a,ra,1),(b,lb,-1)):
        x[w+pos]+=amp
        v[w+pos]+=amp
        v[w+pos-dr]-=amp
    for _ in range(t):
        for i in range(2*w):
            f=impulse[x[i+1]-x[i]] if abs(x[i+1]-x[i])<=480 else force(x[i+1]-x[i])
            v[i]+=f
            v[i+1]-=f
        assert sum(v)==0
        x=[i+j for i,j in zip(x,v)]
    return x[w]


impulse={i:force(i) for i in range(-480,481)}
cases=0
for h in (45,48):
    for t in (5,6,7,8,9,12,19,37):
        plus=[];times=[]
        for a,b in product((0,1),repeat=2):
            plus.append(experiment(h,t,a,b,"+"))
            times.append(experiment(h,t,a,b,"*"))
            assert plus[-1]==a+b and times[-1]==a*b
            cases+=2
        if t==12:print("h",h,"read center at",t,"plus",plus,"times",times)
print("identical reader trials",cases)
