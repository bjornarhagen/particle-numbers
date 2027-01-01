"""Read saturated twins without calibration. See TWINS.md for domains."""
from itertools import product
from math import gcd
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions are required")
from observers import cases, group_graph, simulate
from bounded import mixed, integrate

# The order is A0 B0, A1 B1, A0 B1, A1 B0. First negative bank only.
I = [base+j for base in (360,368,428,436) for j in range(4)]
J = [i+4 for i in I]
SIGNS = list(product((-1,1),repeat=2))
TERMS = [(a,b+2,-u,v,u*v) for a,b in ((0,0),(1,1),(0,1),(1,0))
         for u,v in SIGNS]
SINGLE = [0,1,2,3,4,5,6,7,8,9]
TWO = [0,1,2,3,4,5,6,7,8,12]
LIMITS = range(17,33)


def f(q):
    return q*(q*q+4)


def cubic(raw, h, factor=1):
    """Solve raw = -16*factor*f(q) mod f(h) with a signed cubic root."""
    m = f(h)
    g = gcd(16*factor,m)
    w = m//g
    target = (raw//g * pow(-16*factor//g,-1,w) + w//2)%w - w//2
    # Monotone integer bisection. The pulse bound is 2+2+1=5.
    low = np.zeros_like(raw)
    high = low + 6
    for _ in range(3):
        mid = (low+high)//2
        small = f(mid) <= abs(target)
        low,high = np.where(small,mid,low), np.where(small,high,mid)
    q = np.sign(target)*low
    return q, ((raw%g == 0) & (f(q)==target))


def solve(q,ok):
    """Solve signed two-variable equations over the integer box, by components.

    Batch equal availability patterns for speed. No lookup depends on labels.
    Each variable in a component equals sign*t+offset for a common root t.
    A second path may fix t. Intersect with the box and require uniqueness.
    """
    n = q.shape[1]
    values = np.zeros((4,n),dtype=np.int64)
    accepted = np.zeros(n,dtype=bool)
    masks = np.sum(ok*(1<<np.arange(16))[:,None],axis=0)
    for mask in np.unique(masks):
        adj = [[] for _ in range(4)]
        for k,(a,b,s,t,r) in enumerate(TERMS):
            if int(mask) & (1<<k):
                # s*x_a + t*x_b = q_k - r
                adj[a].append((b,-s*t,t,k,r))
                adj[b].append((a,-t*s,s,k,r))
        if not all(adj):
            continue  # at least one free variable
        js = np.flatnonzero(masks==mask)
        good = np.ones(len(js),dtype=bool)
        seen = {}
        for root in range(4):
            if root in seen:
                continue
            queue = [root]
            lo,hi = -2,2
            seen[root] = (1,0)
            for a in queue:
                p,bias = seen[a]
                lo = np.maximum(lo,-2-p*bias)
                hi = np.minimum(hi, 2-p*bias)
                for b,sign,gain,k,r in adj[a]:
                    s = sign*p
                    c = sign*bias + gain*(q[k,js]-r)
                    if b not in seen:
                        seen[b] = (s,c)
                        queue.append(b)
                        continue
                    t,d = seen[b]
                    if s == t:
                        good &= c==d
                    else:
                        good &= (d-c)%2==0
                        fixed = (d-c)//(s-t)
                        lo = np.maximum(lo,fixed)
                        hi = np.minimum(hi,fixed)
            good &= lo==hi
            for a in queue:
                p,bias = seen[a]
                values[a,js] = p*lo+bias
        accepted[js] = good
    return values,accepted


def observed(graph,data,h):
    # This is the forward experiment. Only d5, d6 go to the late reader.
    _,_,col,_,_ = graph
    L = [col[i] for i in I]
    R = [col[j] for j in J]
    pulse = np.array([s*data[:,a]+t*data[:,b]+r for a,b,s,t,r in TERMS])
    d = {}
    saturated = {}
    for n,x in enumerate(simulate(graph,data,h,(2,3,4,5,6)),2):
        if n == 2:
            assert np.array_equal(x[L],24*pulse)
            assert np.array_equal(x[R],24*pulse)
        d[n] = x[L]-x[R]
        if h==20 and n in (3,4,5):
            sat = np.ones_like(pulse,dtype=bool)
            for k,(i,j) in enumerate(zip(I,J)):
                for center in (i,j):
                    for u in set(col[s] for s in graph[1][center]):
                        sat[k] &= abs(x[u]-x[col[center]])>=24*h
            saturated[n] = sat
    if h==20:
        for first in (3,4):
            full = saturated[first] & saturated[4] & saturated[5]
            raw = d[6] if first==3 else 3*d[5]-2*d[6]
            factor = 4 if first==3 else 1
            good = (raw-factor*d[3]) % f(h) == 0
            assert np.all(good[full])
            print("H20 first tick of saturation test",first,
                  "all edges saturated, identity holds, total",
                  int(full.sum()),int(good.sum()),full.size)
        row = np.flatnonzero(np.all(data[:,:6]==(2,-1,2,1,1,1),axis=1)).item()
        indices = [0,1,12]
        print("H20 example differences at ticks 3,5,6 for twin heads 360 361 436")
        for k in indices:
            print(I[k],*(int(d[n][k,row]) for n in (3,5,6)))
        assert d[6][indices,row].tolist()==[-16480,-18656,17184]
        late = 3*d[4]-2*d[5]
        q,ok = cubic(late,h)
        print("H20 one tick early, accepted AB and wrong",*evaluate(q,ok,data[:,:4].T))
    if h==21:
        position = np.flatnonzero(np.all(data[:,:6]==(-2,-2,0,0,0,0),axis=1)).item()
        assert not np.any(cubic(d[6][:,position],h,4)[1])
        print("H21 (-2,-2), other cells zero, no valid six-only twin")
    assert np.array_equal(d[3],-16*f(pulse))
    # Independent direct cross-checks including a challenging corner.
    if h in (17,20,23,25,29,32):
        a = (-2,2)
        b = (2,2)
        c = (1,-1)
        row = np.flatnonzero(np.all(data[:,:6] == a+b+c,axis=1)).item()
        direct,_ = mixed(a,b,c,(0,0))
        for n,(x,_) in enumerate(integrate(direct.launch,direct.edges,24,h),1):
            if n >= 2:
                assert [x[i]-x[j] for i,j in zip(I,J)] == d[n][:,row].tolist()
    return pulse,d


def subset(ok,indices):
    v = np.zeros_like(ok)
    v[indices] = ok[indices]
    return v


def evaluate(q,ok,target):
    result,accept = solve(q,ok)
    wrong = accept & np.any(result!=target,axis=0)
    return int(accept.sum()),int(wrong.sum())


def unknown(raw,h):
    # No h is supplied to the decoder. The harness uses it only for scoring.
    # Reuse identical columns for efficiency without looking at true labels.
    distinct,count = np.unique(raw,axis=1,return_counts=True)
    scores = []
    consistent = []
    for candidate in LIMITS:
        q,ok = cubic(distinct,candidate)
        scores.append(ok.sum(axis=0))
        _,accepted = solve(q,ok)
        consistent.append(accepted)
    scores = np.array(scores)
    consistent = np.array(consistent)
    best = scores.max(axis=0)
    winner = (scores==best).sum(axis=0)==1
    picked = np.argmax(scores,axis=0)+LIMITS.start
    assert np.all(winner) and np.all(picked==h)
    assert np.all(consistent[h-LIMITS.start])
    gap = np.sort(scores,axis=0)
    return int(np.min(gap[-1]-gap[-2])), int(count[consistent.sum(axis=0)>1].sum())


def main():
    graph = group_graph()
    g,adj,colors,sites,rows = graph
    for i,j in zip(I,J):
        assert g.level[i]==g.level[j]==2 and g.launch[i]==g.launch[j]==0
        assert len(adj[i])==45 and len(adj[j])==29
        assert len(set(adj[i])&set(adj[j]))==29
        assert all(g.level[k]==3 for k in set(adj[i])-set(adj[j]))
    data = cases()
    target = data[:,:4].T
    assert len(data)==15625
    print("first twins",*I)
    print("partner offset +4, 27 common parents, 18 and 2 children")
    print("tick-six-only subset",*[I[k] for k in SINGLE])
    print("two-tick subset",*[I[k] for k in TWO])
    print("limits 17..32, known or inferred, 15625 launches per limit")
    print("H | minimum surviving twins, wrong valid pulses | recovered AB, wrong",
          "| tick-six-only recovered AB, wrong | score gap, other consistent caps (rows)")
    for h in range(16,41):
        pulse,d = observed(graph,data,h)
        # Verify both the exact-tick and late formulas on every launch.
        early = -d[3]//16
        assert np.array_equal(early,f(pulse))
        raw = 3*d[5]-2*d[6]
        q,ok = cubic(raw,h)
        false = int((ok & (q!=pulse)).sum())
        both = evaluate(q,ok,target)
        if h>=17:
            assert f(h)//gcd(64,f(h))>2*f(5)
            assert false==0 and both==(len(data),0)
        q6,g6 = cubic(d[6],h,4)
        six = evaluate(q6,g6,target)
        if 17<=h<=25:
            assert evaluate(q,subset(ok,TWO),target)==(len(data),0)
        if h==20:
            assert evaluate(q6,subset(g6,SINGLE),target)==(len(data),0)
            assert not np.any(g6 & (q6!=pulse))
        if h in (21,25):
            assert np.any(g6.sum(axis=0)==0)
        extra = unknown(raw,h) if h in LIMITS else ("-","-")
        print(h,"|",ok.sum(axis=0).min(),false,"|",*both,
              "|",*six,"|",*extra)
    print("tick 3 exact difference identity, H=16..40 passed")
    print("two-tick 10-pair subset H=17..25 passed")
    print("tick-six-only 10-pair subset H=20 passed")
    print("six direct ungrouped cross-checks at ticks 2 through 6 passed")


if __name__=="__main__":
    main()
