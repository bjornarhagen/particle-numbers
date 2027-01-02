"""Four prepared locations, a blank source and a spatial collector with only BB and II."""
from itertools import product
from blind_comparison import A, C, mul, plus
from one_view import weight
from signal_cost import binary_set


def setup(x):
    def double(y):
        return plus(y,y)
    return x,double(mul(x,A)),double(x),double(mul(x,C))


def final_weights(x):
    i,a,b,c=x
    w=weight(x)
    return w-i,2*w-2*a,2*w-2*i-b,4*w-a-2*b-3*c


def inverse(values):
    p,q2,r,s=values
    assert q2%2==0
    q=q2//2
    b=2*p-r
    c=(4*q+3*p-8*b-s)//9
    x=(q-2*(b+c),p-2*(b+c),b,c)
    assert min(x)>=0 and final_weights(x)==tuple(values)
    return x


def initial(x,M):
    assert sum(x)<=M and M>=1
    samples=setup(x)
    assert all(t[2]%2==0 for t in samples[2:])
    pairs=tuple(t[2]//2 for t in samples[2:])
    counts=(sum(t[0] for t in samples)+3*(M-sum(x)),)+(0,)*(len(binary_set(3*M))-1)
    return pairs,counts


def events(state,places):
    pairs,counts=state
    for j,v in enumerate(pairs):
        if v:
            nxt=list(pairs)
            nxt[j]-=1
            yield tuple(nxt),(counts[0]+1,)+counts[1:]
    for i,a in enumerate(places):
        if counts[i]:
            for j in range(i,len(places)):
                v=a+places[j]
                if counts[j]>(i==j) and v in places:
                    c=list(counts)
                    c[i]-=1
                    c[j]-=1
                    c[places.index(v)]+=1
                    yield pairs,tuple(c)


def check(x,M):
    places=binary_set(3*M)
    todo=[initial(x,M)]
    seen=set()
    while todo:
        state=todo.pop()
        if state in seen:
            continue
        seen.add(state)
        pairs,c=state
        assert sum(pairs)+sum(i*j for i,j in zip(c,places))==3*M
        nxt=list(events(state,places))
        assert bool(c[-1])==(not nxt)
        if c[-1]:
            assert sum(pairs)==0 and sum(c)==1
        todo.extend(nxt)
    return len(seen)


if __name__=="__main__":
    starts=states=0
    for M in range(1,9):
        for x in product(range(M+1),repeat=4):
            if sum(x)<=M:
                assert inverse(final_weights(x))==x
                states+=check(x,M)
                starts+=1
    print("initial packets, aggregate state visits",starts,states)
    for x in ((0,0,0,0),(0,0,1,0),(0,0,0,1),(1,2,3,4)):
        print("X, weight, four final weights",x,weight(x),final_weights(x))
