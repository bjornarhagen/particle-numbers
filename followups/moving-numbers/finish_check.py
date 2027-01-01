"""An ordered-event calculation checks the processing horizon and reference."""
from itertools import product

for d in range(4):
    j=2*d+1
    dist=2*j+4
    words=list(product(range(3),repeat=d+1))
    for a,b in product(words,repeat=2):
        p=[j]+[k for k in range(d,-1,-1) for _ in range(a[k])]+[-j-1]
        q=[k for k in range(d+1) for _ in range(b[k])]+[j]
        events=sorted((dist+i+l+y-x,x+y) for i,x in enumerate(p) for l,y in enumerate(q))
        t=events[-1][0]
        assert events[-1]==(dist+len(p)+len(q)+2*j-1,-1)
        assert max(u+1 for u,k in events if k>=0)<t
        assert not any(k==-1 for u,k in events[:-1])
        finish=t+2*j+3
        sentinel=-dist-len(p)+1-2*j-2
        assert sentinel+finish-len(q)==2*j+1
    print(d,len(words)**2,"ordered-event checks")
