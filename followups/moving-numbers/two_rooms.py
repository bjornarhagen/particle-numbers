"""Use actual species, locations and output table. Randomize all enabled meetings."""
from random import Random
from blind_comparison import I, A, BINARY, mul
from one_view import weight
from two_copies import pad, recover


def run(x,m,rng):
    sources=[list(x),list(mul(x,A))]
    levels=list(pad(m))
    levels[0]+=m-sum(x)
    sinks=[[0]*4,[0]*4]
    count=0
    while True:
        # Unit addresses 1,2 are in the two samples.
        units=[levels[0],sources[0][0],sources[1][0]]
        options=[(j,j) for j in (2,3) if sources[0][j] and sources[1][j]]
        options+=[(0,(i,j)) for i in range(3) for j in range(i,3) if units[i] and units[j]>(i==j)]
        options+=[(1,k) for k,n in enumerate(levels[1:-1],1) if n>=2]
        if not options:
            break
        assert not levels[-1]
        branch,t=rng.choice(options)
        if branch>=2:
            for s in sources:
                s[t]-=1
            for j,n in enumerate(BINARY[t][t]):
                if j:
                    sinks[t-2][j]+=n
                else:
                    levels[0]+=n
        elif branch:
            levels[t]-=2
            levels[t+1]+=BINARY[0][0][0]
        else:
            for j in t:
                if j:
                    sources[j-1][0]-=1
                else:
                    levels[0]-=1
            levels[1]+=BINARY[0][0][0]
        count+=1
    assert levels[-1]==1 and not sum(levels[:-1])
    assert count==sum(x[2:])+m+sum(pad(m))-1
    w=tuple(map(weight,sources+sinks))
    assert recover(w)==x
    return w,count


if __name__=="__main__":
    rng=Random(368)
    events=0
    for m in range(1,65):
        for _ in range(16):
            x=[0]*4
            for i in range(rng.randrange(m+1)):
                x[rng.randrange(4)]+=1
            events+=run(tuple(x),m,rng)[1]
    print("literal schedules, collisions",64*16,events)
    for x in (I,A,(0,0,1,0),(0,0,0,1),(1,2,3,4)):
        print(x,run(x,sum(x),rng))
