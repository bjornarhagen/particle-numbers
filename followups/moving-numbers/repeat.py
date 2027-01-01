"""A second launch on the moving network without a reset. Print exact comparisons."""
from collections import Counter
import numpy as np

from observers import cases, group_graph
from bounded import mixed, edge_kick, integrate
from verify import SLOTS
from arrival import PICK
from twins import I


if not __debug__:
    raise RuntimeError("Enable assertions")

WIDTH, CAP, LIMIT = 24, 20, 480
GAPS = range(1, 13)
HORIZON = 12
GRAPH, ADJ, COLOR, SITES, ROWS = group_graph()
EDGES = [(i, j, c, ROWS[j][i]) for i, row in enumerate(ROWS)
         for j, c in row.items() if i < j]
TABLE = np.array([edge_kick(d, WIDTH, CAP)
                  for d in range(-LIMIT, LIMIT+1)], dtype=np.int32)
PULSES = [(k, s//36, WIDTH*SLOTS[s%36]) for k, s in enumerate(SITES)
          if GRAPH.level[s] == 1]
KICK = [(k, a) for k, channel, a in PULSES if channel >= 8]
FIRST = [COLOR[s] for s in PICK]
BANK = [COLOR[s] for s in I]
REST = [k for k, s in enumerate(SITES) if GRAPH.level[s] > 1]
assert set(FIRST) <= set(BANK) <= set(REST)
# A pairwise difference of positions must also fit.
t = max(GAPS)+HORIZON
assert 2*(t*(96+48) + (t*(t-1)//2)*max(map(len, ADJ))*8080) + LIMIT < 2**31


def step(x, v):
    for i, j, c, d in EDGES:
        w = TABLE[np.clip(x[j]-x[i], -LIMIT, LIMIT)+LIMIT]
        v[i] += c*w
        v[j] -= d*w
    x += v


def compare(rows, counts, records):
    """Unperturbed history plus a fork after each candidate gap."""
    x = np.zeros((len(SITES), len(rows)), dtype=np.int32)
    v = np.zeros_like(x)
    for k, i, a in PULSES:
        v[k] = a*rows[:, i]
    base = [x.copy()]
    for _ in range(max(GAPS)+HORIZON):
        step(x, v)
        base.append(x.copy())
    for gap in GAPS:
        x = base[gap].copy()
        v = x-base[gap-1]
        for k, a in KICK:
            v[k] += a
        first = np.zeros((3,len(rows)), dtype=np.int8)
        for lag in range(1, HORIZON+1):
            step(x, v)
            ref = base[gap+lag]
            assert np.all(x[COLOR[296]] - ref[COLOR[296]] == lag*24)
            for i, obs in enumerate((FIRST,BANK,REST)):
                if lag > 1 and np.all(first[i]):
                    continue
                changed = np.any(x[obs] != ref[obs], axis=0)
                first[i,changed & (first[i]==0)] = lag
            if np.all(first):
                break
        missing = np.where(first==0, HORIZON+1, first)
        assert np.all(missing[2]<=missing[1]) and np.all(missing[1]<=missing[0])
        for i in range(3):
            counts[gap,i].update(map(int, first[i]))
        for k in np.flatnonzero(np.all(rows[:,:6]==0,axis=1)):
            records[gap,"zero"] = tuple(int(a) for a in first[:,k])
        for j, key in enumerate(("four","bank","rest")):
            k = int(np.argmax(missing[j]))
            item = (int(missing[j,k]), tuple(map(int,rows[k,:6])), tuple(map(int,first[:,k])))
            if (gap,key) not in records or item[0] > records[gap,key][0]:
                records[gap,key] = item


def survey():
    data = cases()
    assert len(data)==15625
    print("first change after second kick, 0 means no difference by delay",HORIZON)
    counts = {(g,i):Counter() for g in GAPS for i in range(3)}
    records = {}
    for rows in np.array_split(data,5):
        compare(rows, counts, records)
    for g in GAPS:
        print("gap",g, "initial zero first differences", records[g,"zero"])
        for j,key in enumerate(("four","bank","rest")):
            hist = dict(sorted(counts[g,j].items()))
            assert sum(hist.values())==len(data)
            print(key,hist,"slow example",*records[g,key][1:])
    print("first changes pooled")
    for i in range(3):
        pooled = sum((counts[g,i] for g in GAPS),Counter())
        assert pooled[0] == (119895,92915,59682)[i]
        assert pooled[2] == (18298,22289,43218)[i]
        print(i, dict(sorted(pooled.items())))
    return records


def direct(first, gap, steps=HORIZON):
    """Original graph and baseline integrator, plus one explicit velocity kick."""
    a,b,c=first[:2],first[2:4],first[4:]
    graph,_ = mixed(a,b,c,(0,0))
    message,_ = mixed(*[(0,0)]*4)
    assert graph.edges == message.edges
    x = [0]*len(graph.launch)
    v = [WIDTH*k for k in graph.launch]
    extra = [WIDTH*k for k in message.launch]
    rest = [i for i,k in enumerate(graph.level) if k>1]
    result = [0,0,0]
    changed_at = 0
    min_margin = None
    affected = [(i,j) for i,j in graph.edges if extra[i]]
    baseline = integrate(graph.launch,graph.edges,WIDTH,CAP,gap+steps)
    for tick,(ref,_) in enumerate(baseline,1):
        if tick==gap+1:
            v=[u+d for u,d in zip(v,extra)]
        for i,j in graph.edges:
            k=edge_kick(x[j]-x[i], WIDTH,CAP)
            v[i]+=k
            v[j]-=k
        x=[a+b for a,b in zip(x,v)]
        if tick<=gap:
            assert x==ref
            continue
        lag=tick-gap
        assert x[296]-ref[296]==24*lag
        for i,obs in enumerate((PICK,I,rest)):
            if not result[i] and any(x[k]!=ref[k] for k in obs):
                result[i]=lag
        if not changed_at and lag<steps:
            assert all(y-z==lag*d for y,z,d in zip(x,ref,extra))
            if any(edge_kick(x[j]-x[i], WIDTH,CAP)!=
                   edge_kick(ref[j]-ref[i], WIDTH,CAP) for i,j in affected):
                changed_at=lag+1
            else:
                margin=min(abs(ref[j]-ref[i])-lag*abs(extra[i])-LIMIT for i,j in affected)
                min_margin=margin if min_margin is None else min(min_margin,margin)
        if all(result):
            break
    return tuple(result),changed_at,min_margin


def min_channels(x):
    """Exclude up to five nonlaunch coordinates for the second factors."""
    from itertools import combinations
    # Keep one copy of each partition, ignoring positions constant across inputs.
    a,b = np.triu_indices(625,1)
    partitions = {}
    variable = []
    for k in REST:
        if not np.ptp(x[k,1:]):
            continue
        variable.append(k)
        masks = np.packbits(x[k,a+1] == x[k,b+1])
        partitions.setdefault(int.from_bytes(masks.tobytes(),"big"),k)
    masks = list(partitions)
    print("variable rows, partitions",len(variable),len(masks))
    # Every one of these channels also confuses a second zero with silence.
    assert all(x[k,0]==x[k,313] for k in variable)
    for n in (5,6):
        wins=0
        for choice in combinations(masks,n):
            common=choice[0]
            for other in choice[1:]:
                common &= other
            wins+=int(common==0)
        print("injective",n,"partition subsets",wins)
        assert wins==(0 if n==5 else 368)


def dictionary():
    """One inverse shared by all gaps. The formula comes from a signed tap."""
    inverse={}
    for g in range(3,21):
        drift=WIDTH*(52-g)
        for value in range(-2,3):
            def kick(sign):
                return (8*edge_kick(sign*1986+value*drift, WIDTH, CAP)+
                        edge_kick(sign*1986-2*value*drift, WIDTH, CAP))
            z=kick(1)+kick(-1)
            assert inverse.setdefault(z,value)==value
    print("signed sum keys",len(inverse))
    return inverse


def delayed():
    """Fresh comparison on one particular priming state."""
    inverse=dictionary()
    data=cases()[::25].copy()
    data[:,4:6]=0
    assert len(np.unique(data[:,:4],axis=0))==625
    rows=np.vstack((np.zeros((1,10),dtype=np.int64),data))
    assert np.all(rows[313,:8]==0) and np.all(rows[1:,8:]==1)
    z=[COLOR[k] for k in (364,365,366,372,373,374,961)]
    incident=[(i,j,WIDTH*2*abs(SLOTS[SITES[i]%36])) for i,j,_,_ in EDGES
              if SITES[i]<144]
    guard=10**9
    flags=set()
    earlier={0}
    for gap in range(3,22):
        v=np.zeros((len(SITES),len(rows)),dtype=np.int64)
        x=np.zeros_like(v)
        for k,a in KICK:
            v[k]=a
        for tick in range(1,54):
            if tick==gap+1:
                for k,i,a in PULSES:
                    v[k]+=a*rows[:,i]
            step(x,v)
            if gap<=20 and tick<53:
                earlier.update(map(int,x[z[-1]]))
            if tick<38:
                assert np.all(x[REST]==x[REST,0,None])
            if tick==38:
                assert np.all(x[z[-1],1:]!=x[z[-1],0])
            if tick<53:
                assert np.all(x[REST,1:]==x[REST,313,None])
            if gap<tick<52:
                margin=min(abs(int(x[j,313]-x[i,313]))-LIMIT-(tick-gap)*a
                           for i,j,a in incident)
                guard=min(guard,margin)
                assert margin>=0
            if tick==52:
                assert all(x[i,313]==0 for i,_,_ in incident)
                assert list(x[z[:6],313])==[-1986,1986,1986]*2
        if gap==3:
            min_channels(x)
        if gap==21:
            print("gap 21 distinct second-factor records",np.unique(x[REST,1:],axis=1).shape[1])
            assert np.unique(x[REST,1:],axis=1).shape[1]==81
            continue
        a,b,c,d,e,f,marker=x[z]
        # Detect delivery with one exact comparison against the quiet trace.
        flags.update(map(int,marker))
        assert marker[0]==-17196 and np.all(marker[1:]!=marker[0])
        assert np.all(x[FIRST]==x[FIRST,0,None])
        for column,sums in enumerate(zip(a+b,d+e,-a-c,-d-f)):
            decoded=tuple(inverse[k] for k in sums) if marker[column]!=-17196 else None
            if column:
                assert decoded==tuple(rows[column,:4])
            else:
                assert decoded is None
    # An armed receiver can use exact membership in the known flag set.
    assert len(flags)==13 and flags.isdisjoint(earlier)
    assert min(abs(a-b) for a in flags for b in earlier)==338
    assert flags=={-368156,-362092,-358668,-357100,-356620,-356460,-294236,
                   -280636,-240028,-215804,-178796,-17196,197924}
    print("absolute tick 53, gaps 3..20: 11250 payloads, silence, early checks passed")
    print("least payload isolation margin through force evaluation at tick 51",guard)


def direct_delayed():
    """All individual edges, no site grouping. Cross-check the final receiver."""
    inverse=dictionary()
    graph,_=mixed(*[(0,0)]*4)
    for gap,values in ((3,(-2,1,1,-1)),(10,(2,1,2,-2)),(20,(0,-1,-2,2))):
        launch,_=mixed(values[:2],values[2:],(0,0),(0,0))
        x=[0]*len(graph.launch)
        v=[24*k for k in graph.launch]
        for tick in range(1,54):
            if tick==gap+1:
                v=[a+24*b for a,b in zip(v,launch.launch)]
            for i,j in graph.edges:
                w=edge_kick(x[j]-x[i],24,20)
                v[i]+=w
                v[j]-=w
            x=[a+b for a,b in zip(x,v)]
        a,b,c,d,e,f,m=[x[i] for i in (364,365,366,372,373,374,961)]
        assert m!=-17196
        assert tuple(inverse[z] for z in (a+b,d+e,-a-c,-d-f))==values
        print("direct gap",gap,values,"positions",a,b,c,d,e,f,m)


def checks(records):
    for g in (1,2,3,6,12):
        _,first,expected=records[g,"four"]
        result,_,_=direct(first,g)
        assert result==expected
    for first,g,steps in [((0,)*6,3,192),((-2,)*6,12,128),((-2,)*5+(-1,),3,48)]:
        answers,changed,margin=direct(first,g,steps)
        if first == (-2,)*6:
            assert answers == (123,123,123)
        if first == (0,)*6:
            assert answers == (0,0,35)
        print("longer direct run",first,g,steps,answers,"first changed edge update",changed,
              "absolute margin before edge change",margin)
    print("direct checks on grouped examples passed")


if __name__=="__main__":
    delayed()
    direct_delayed()
    checks(survey())
