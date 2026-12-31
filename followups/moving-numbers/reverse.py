"""Reverse integer interactions with only the final two position slices."""
from bounded import mixed, integrate, edge_kick as impulse
from itertools import product
if not __debug__:
    raise RuntimeError('Run with assertions enabled')

def last_two(g):
    x=[0]*len(g.launch)
    for y,_ in integrate(g.launch,g.edges,24,20):
        old,x=x,y
    return old,x

def previous(x,y,edges):
    z=[2*a-b for a,b in zip(x,y)]
    for i,j in edges:
        q=impulse(x[j]-x[i],24,20)
        z[i]+=q
        z[j]-=q
    return z

def rewind(x,y,edges):
    for _ in range(6):
        x,y=previous(x,y,edges),x
    return x,y

def copy_out(x,sites,register):
    return tuple(a+x[i] for i,a in zip(sites,register))

def trial(a,d):
    g,stages=mixed(a,(2,1),(1,1),d)
    x,y=last_two(g)
    output=[i for p in stages[-1] for i in p]
    sites=[p[0] for p in stages[-1]]
    recorded=copy_out(y,sites,(0,0))
    assert all(q%24==0 for q in recorded)
    assert copy_out([-z for z in y],sites,recorded)==(0,0)
    start,zero=rewind(x,y,g.edges)
    assert not any(zero) and start==[-24*a for a in g.launch]
    blank=[0]*len(y)
    for i in output:
        blank[i]=y[i]
    assert rewind([0]*len(y),blank,g.edges)!=(start,zero)
    broken=y[:]
    broken[0]+=1
    assert rewind(x,broken,g.edges)!=(start,zero)
    return tuple((x[i],y[i]) for i in output),tuple(q//24 for q in recorded),x,y

if __name__=="__main__":
    for d in [(1,1),(0,0)]:
        arows=[trial(a,d) for a in [(1,0),(0,1),(2,-1)]]
        assert len({r[0] for r in arows})==1
        m,n=arows[:2]
        print("D",d,"cells",m[1],"differing positions at ticks 5 and 6",
              *[sum(i!=j for i,j in zip(m[k],n[k])) for k in [2,3]])
    for d in [(1,1),(0,0),(2,0)]:
        distinct=set()
        for a in product(range(-2,3),repeat=2):
            z,p,x,y=trial(a,d)
            distinct.add(z)
        print("25 recovered, final port classes",d,len(distinct))
        assert len(distinct)=={(1,1):9,(0,0):1,(2,0):25}[d]

    # Exploratory fixed-tick sensor search, followed by frozen-site controls.
    g,_=mixed((0,0),(2,1),(1,1),(0,0))
    samples=[last_two(mixed(a,(2,1),(1,1),(0,0))[0])[1]
             for a in product(range(-2,3),repeat=2)]
    assert max(len(set(col)) for col in zip(*samples))==23
    sites=(392,460)
    for b,expected in [((2,1),25),((1,2),25),((1,1),13),((0,0),1),((2,-1),25)]:
        records=set()
        for a in product(range(-2,3),repeat=2):
            graph,_=mixed(a,b,(1,1),(0,0))
            _,y=last_two(graph)
            records.add(tuple(y[i] for i in sites))
        print("sensor pair",sites,"B",b,"classes",len(records))
        assert len(records)==expected
