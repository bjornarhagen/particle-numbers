"""Literal random executions including selector, blanks, both sources and carry timing."""
from random import Random
from common_reference import pairs
from blind_comparison import BINARY
from two_copies import pad


def run(xs,m,rng):
    pool=[list(r) for x in xs for r in pairs(x)]
    bins=[[0,0] for x in xs]
    z=list(pad(m))
    z[0]+=m-sum(map(sum,xs))
    p=None
    side=0
    count=0
    while True:
        events=[]
        if p is None:
            events.extend((1,j,k) for j,row in enumerate(pool) for k in (2,3) if j%2 and row[k])
        else:
            events.extend((2,j,p) for j,row in enumerate(pool) if row[p])
        events.extend((3,j,0) for j,row in enumerate(pool) if row[0])
        events.extend((4,j,0) for j,n in enumerate(z[:-1]) if n>=2)
        if not events:
            break
        assert not z[-1]
        e,j,k=rng.choice(events)
        if e<=3:
            pool[j][k]-=1
        if e==1:
            p=BINARY[1][k].index(1)
        if e==2:
            out=BINARY[p][k]
            if side==0:
                z[0]+=out[0]
            if not j%2:
                bins[j//2][side]+=out[1]
            side=1-side
            p=out.index(1,2)
        if e==3:
            z[0]+=1
        if e==4:
            z[j]-=2
            z[j+1]+=1
        count+=1
    assert z[-1]==1
    assert all(row[0]==row[2]==row[3]==0 for row in pool)
    answers=[(pool[2*j+1][1],pool[2*j][1],*bins[j]) for j in range(len(xs))]
    assert answers==xs or answers==[(i,a,c,b) for i,a,b,c in xs]
    return count


if __name__=="__main__":
    rng=Random(374)
    total=0
    for k in range(1,9):
        for _ in range(100):
            xs=[tuple(rng.randrange(4) for _ in range(4)) for j in range(k)]
            total+=run(xs,12*k,rng)
        run([(1,0,0,0)]*k,k,rng)
        run([(0,0,0,0)]*k,k,rng)
    print("random schedules, events, additional edge cases",800,total,16)
