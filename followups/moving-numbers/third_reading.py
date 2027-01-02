"""Integer early-time signatures, including packets without the balanced pair."""
from coarse_reader import coarse, choose


def signature(x):
    i,a,b,c=x
    h=b+c
    d,r,g=coarse(*x)
    q=g*r
    twice_t=2*q*g+(g-2)*(2*r+(9*h-14)*b*c)+4*r*r
    assert twice_t%2==0
    return -d,d*d-q,twice_t//2-d**3+3*d*q


def scan(limit):
    count=ties=0
    first=None
    for w in range(4,limit+1):
        known={}
        for h in range(2,w//2+1):
            for c in range(h//2+1):
                for i in range(w-2*h+1):
                    x=(i,w-2*h-i,h-c,c)
                    u,v,t=signature(x)
                    key=(u,v)
                    if key in known:
                        assert t<known[key]
                        first=first or w
                        ties+=1
                    known[key]=t
                    count+=1
    return count,ties,first


if __name__=="__main__":
    print("packets, repeated first two derivatives, first failing weight",scan(100))
    for x in ((29,7,6,1),(38,0,3,3)):
        print(x,signature(x))
