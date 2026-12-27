"""Check cyclic geometry, local slip transfers and blinded forecasts on saved records."""
from collections import Counter, defaultdict
import csv
from functools import lru_cache
from itertools import combinations, product
from math import isclose, pi, sqrt
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
CASES = list(product((16,8),("even","septic"),((.06,1.),(.06,1.6),(.06,2.2),(.16,1.6))))
MESHES = {"base":(.125,.1),"fine":(.0625,.05),"finer":(.03125,.025),
          "time":(.0625,.025),"mirror":(.0625,.05),"negative":(.0625,.05)}


def read(name):
    with (HERE/(name+".csv")).open() as f:
        yield from csv.DictReader(f)


def ints(s):
    return tuple(map(int,s.split()))


def array(s,k):
    return np.fromstring(s,sep=" ",dtype=np.int64).reshape(-1,k) if s else np.empty((0,k),int)


def near(x,y):
    assert isclose(float(x),y,abs_tol=2e-10,rel_tol=2e-11),(x,y)


def boundary_test():
    """Exercise the driver's mapping from raw left vertices to boundary entries."""
    sys.path.extend(str(HERE.parent/name) for name in ("72-slips","89-homometry","95-chords"))
    import neighborhoods
    class Writer:
        def __init__(self):
            self.rows = []
        def writerow(self,row):
            self.rows.append(row)
    marks = neighborhoods.reference()
    n = 2048
    for case in (neighborhoods.settings()[0],neighborhoods.settings()[8]):
        B = case.width*16
        log = Writer()
        patches = []
        for j in range(n):
            # Inject a signed patch whenever occupancy changes, including at the seam.
            sign = int(j in marks)-int((j-1)%n in marks)
            if sign:
                patches.append((1,(B*j-1)%(n*B),sign,0,sign,0))
        table = neighborhoods.measure(case,marks,patches,log)
        assert len(log.rows)==n and patches[0][1]==n*B-1
        for i,(setting,slot,word,packed) in enumerate(log.rows):
            assert (setting,slot)==(case.setting,i)
            sign = int(word[5])-int(word[4])
            assert ints(packed)==((1,0,sign,0,sign,0) if sign else ())
            # Half of each boundary goes to the cell on each side.
            v = table[int(word,2)]
            assert v[0]==0 and np.all(v[1:]==int(word[6])-int(word[4]))


def shifts(n,bits):
    return [((bits>>j)|(bits<<(n-j)))&((1<<n)-1) for j in range(n)]


def code(n,points):
    return sum(1<<(n-1-x) for x in points)


def counts(n,points):
    bits = code(n,points)
    return tuple((bits&q).bit_count() for q in shifts(n,bits))


@lru_cache(None)
def blocks(n,points,k):
    return tuple(i>>(n-k) for i in shifts(n,code(n,points)))


def difference(n,a,b,k):
    d = Counter(blocks(n,a,k))
    d.subtract(blocks(n,b,k))
    return {format(z,f"0{k}b"):v for z,v in d.items() if v}


def candidates():
    groups = defaultdict(list)
    for subset in combinations(range(1,27),5):
        points = (0,)+subset
        x = code(27,points)
        rev = sum(1<<i for i in points)
        if max(shifts(27,x)+shifts(27,rev))==x:
            groups[counts(27,points)].append(points)
    sparse = ((0,1,6,10,12,19),(0,1,6,10,19,21))
    by = defaultdict(list)
    for group in groups.values():
        for a,b in combinations(group,2):
            m = next(k for k in range(1,28) if difference(27,a,b,k))
            by[m].append((a,b))
    sizes = {k:len(v) for k,v in by.items()}
    assert sizes=={3:20,4:41,5:43,6:32,7:18,8:13,9:9,11:7,12:4,13:2}
    expect = []
    for k in sorted(by):
        pairs = sorted(by[k])
        if k==7:
            pairs.remove(sparse)
            other = (0,6,7,12,16,25)
            assert max(shifts(27,code(27,other)))==code(27,sparse[1])
            expect.append((27,sparse[0],other))
        r = min(len(pairs),3 if k==7 else 4)
        for j in range(r):
            expect.append((27,*pairs[int(len(pairs)*(j+.5)/r)]))
    expect.append((36,(0,2,4,6,9,20,22,33),(0,2,4,7,13,16,18,20)))
    data = []
    for i,(row,(n,a,b)) in enumerate(zip(read("pairs"),expect,strict=True)):
        assert int(row["pair"])==i and int(row["n"])==n
        assert (ints(row["X"]),ints(row["Y"]))==(a,b)
        assert counts(n,a)==counts(n,b)==ints(row["counts"])
        assert len(a)==len(b)==2*n//9 and a!=b
        first = folded = oriented = 0
        for k in range(1,n+1):
            d = difference(n,a,b,k)
            if d and not first:
                first = k
                expected = {s:int(v) for s,v in (t.split(":") for t in row["delta"].split())}
                assert expected==d
            if not folded and any(v+d.get(s[::-1],0) for s,v in d.items()):
                folded = k
            if not oriented and any(v-d.get(s[::-1],0) for s,v in d.items()):
                oriented = k
            if first and folded and oriented:
                break
        assert (first,folded,oriented)==tuple(int(row[q]) for q in ("m","folded","oriented"))
        if i in (16,38):
            # The only varying positions are switches at 0, the middle set and 6.
            interior = (4,) if i==16 else (2,4)
            eight = {}
            for u,v,w in product((0,1),repeat=3):
                bits = sum(1<<(6-j) for j in interior)
                eight[format(64*u+bits*v+w,"07b")] = (-1)**(3-u-v-w)
            assert difference(n,a,b,7)==eight
        if n==36:
            assert not oriented
            for x,axis in ((a,6),(b,20)):
                assert set(x)=={(axis-y)%36 for y in x}
        data.append((n,a,b,first,oriented))
    return data


def event_history(log,limit):
    values = array(log,5)
    assert np.all(np.diff(values[:,0])>0)
    assert np.all((values[:,0]>0)&(values[:,0]<=limit)) and np.all(values[:,1:]>=0)
    assert np.array_equal(values[:,1]-values[:,2],values[:,3]-values[:,4])
    y = np.zeros(limit+1,int)
    y[values[:,0]] = values[:,1]-values[:,2]
    return np.cumsum(y),values


@lru_cache(None)
def profile(width,pulse,h):
    cells = int(width/h)
    x = (np.arange(cells)+.5)/cells
    alpha = .5 if pulse=="even" else .25
    t = np.minimum(x/alpha,(1-x)/(1-alpha))
    coefficients = [0,0,0,10,-15,6] if pulse=="even" else [0,0,0,0,35,-84,70,-20]
    v = np.polynomial.polynomial.polyval(t,coefficients)
    mu = (2/9)*v.mean()
    sig = sqrt((2/9)*np.mean(v*v)-mu*mu)
    return v,mu,sig


@lru_cache(None)
def check_power(n,a,b,width,pulse,h):
    v,mu,sig = profile(width,pulse,h)
    def field(points):
        return (np.kron([int(i in points) for i in range(n)],v)-mu)/sig
    sx,sy = field(a),field(b)
    assert np.array_equal(np.sort(sx),np.sort(sy))
    power = abs(np.fft.fft(sx))**2
    return abs(abs(np.fft.fft(sy))**2-power).max()/power.max()


def accounting(r,n,case,mesh,history,events,ref=False):
    width,pulse,(gamma,A) = case
    h,d = MESHES[mesh]
    v,mu,sig = profile(width,pulse,h)
    gain = A/sig*(-1 if mesh=="negative" else 1)
    assert (int(r["n"]),int(r["width"]),r["pulse"],float(r["gamma"]),float(r["strength"]))==(
        n,width,pulse,gamma,A)
    assert r["mesh"]==mesh and (float(r["h"]),float(r["dt"]))==(h,d)
    near(r["mean"],mu)
    near(r["gain"],gain)
    if ref:
        energy = n*width*gain**2/4*(np.mean((v-mu)**2)+mu**2)
        charge = n*width*gain*(v.mean()/2-mu)*(1+d*gamma/2)
    else:
        energy = .5*n*width*A**2
        charge = 0
    near(r["energy0"],energy)
    near(r["half0"],energy*(1+.5*d*gamma)**2)
    assert abs(float(r["charge0"])-charge)<1e-7
    assert abs(float(r["half"])+float(r["work"])-float(r["defect"])-float(r["half0"]))<=float(r["error"])+1e-9
    assert float(r["work"])>=0 and float(r["late_edge"])>=0
    tol = 1e-4 if ref else 1e-6
    ok = (int(r["bad"])==0 and int(r["mismatch"])==0 and int(r["angle"])==history[-1]
          and float(r["error"])<tol and abs(float(r["max_charge"])-float(r["charge0"]))<tol)
    assert int(r["resolved"])==int(ok) and history[-1]==int(r["turns"])
    assert int(r["last_tick"])==(int(events[-1,0]) if len(events) else 0)
    assert int(r["count"])>=len(events)
    if int(r["bad"])==0:
        assert int(r["count"])<=events[:,1:].sum()
    return ok


def library(stage,rows,events):
    width,pulse,_ = CASES[stage]
    B = width*16
    # Store twice the net contribution. Word codes are left to right.
    tensor = np.zeros((2048,5*B+1),dtype=np.int32)
    words = []
    raw = np.zeros((5*B+1,4),int)
    by_slot = []
    for j in range(2048):
        r = next(rows)
        assert (int(r["setting"]),int(r["slot"]))==(stage,j)
        words.append(r["word"])
        patches = array(r["ticks"],6)
        assert np.all((patches[:,0]>0)&(patches[:,0]<=5*B))
        assert np.all((patches[:,1]>=0)&(patches[:,1]<B))
        assert np.all(abs(patches[:,2:])<=1) and np.all(np.diff(patches[:,0])>=0)
        assert np.array_equal(patches[:,2]+patches[:,3],patches[:,4]+patches[:,5])
        for i,(start,sign) in enumerate(((2,1),(2,-1),(4,1),(4,-1))):
            np.add.at(raw[:,i],patches[:,0],(patches[:,start:start+2]==sign).sum(axis=1))
        by_slot.append(patches)
    assert sorted(int(s,2) for s in words)==list(range(2048))
    assert all(s[1:]==words[(j+1)%2048][:-1] for j,s in enumerate(words))
    # Verify the first unused extension rule using the actual saved sequence.
    seq = "0"*10
    seen = set()
    for word in words:
        bit = word[5]
        if bit=="0":
            assert seq[-10:]+"1" in seen
        seq += bit
        assert seq[-11:] not in seen
        seen.add(seq[-11:])
    expected = np.zeros_like(raw)
    expected[events[:,0]] = events[:,1:]
    assert np.array_equal(raw,expected)
    # A bond with right vertex j at tick t reads samples j-t through j+t-1.
    # Every completion in the library must give the same signed response.
    copies = Counter()
    for j,patches in enumerate(by_slot):
        local = tensor[int(words[j],2)]
        right = by_slot[(j+1)%2048]
        for values,weight in ((patches,2-(patches[:,1]==0)),(right,right[:,1]==0)):
            np.add.at(local,values[:,0],weight*(values[:,2]+values[:,3]))
        for t,x,a,b,_,_ in patches.tolist():
            if a+b:
                first,last = (x-t)//B,(x+t-1)//B
                assert -5<=first<=last<=5
                sub = words[j][5+first:6+last]
                copies[t,x,sub,a+b] += 1
    for (t,x,sub,sign),count in copies.items():
        assert count==2**(11-len(sub)),(stage,t,x,sub,sign,count)
        if pulse=="even":
            assert copies[t,-x%B,sub[::-1],-sign]==count
    np.cumsum(tensor,axis=1,out=tensor)
    if pulse=="even":
        reverse = [int(format(i,"011b")[::-1],2) for i in range(2048)]
        assert np.array_equal(tensor,-tensor[reverse])
    return tensor


def lookup(g,a,b):
    # Direct marginalization by enumerating complete words. g uses half-slips.
    full = np.arange(2048)
    ones = np.array([i.bit_count() for i in range(2048)],dtype=np.int64)
    def marginal(k,skip_ends):
        total = np.zeros(1<<k,np.int64)
        for j in range(skip_ends,12-k-skip_ends):
            keys = (full>>j)&((1<<k)-1)
            outside = ones-ones[keys]
            weight = (a**outside)*((b-a)**(11-k-outside))
            np.add.at(total,keys,g*weight)
        return total
    for k in range(1,12):
        # Extend the subtraction at the left instead of the right.
        sub = np.tile(marginal(k-1,1),2)
        yield b*marginal(k,0)-sub,2*b**(12-k)


def rounded(x,y):
    q,r = divmod(abs(x),y)
    q += int(r>=y-r)
    return -q if x<0 else q


def product_audit(stage,pairs,tensor):
    """Retrospective explanation of the observed scores, outside the frozen test."""
    # Inclusion-exclusion in each coordinate gives coefficients of products
    # of occupied bits. On summing around a ring, shifted products coincide.
    g = tensor[:,-1].astype(np.int64)
    coeff = g.copy()
    index = np.arange(2048)
    for bit in range(11):
        high = index[index&(1<<bit)!=0]
        coeff[high] -= coeff[high-(1<<bit)]
    restored = coeff.copy()
    for bit in reversed(range(11)):
        high = index[index&(1<<bit)!=0]
        restored[high] += restored[high-(1<<bit)]
    assert np.array_equal(restored,g)
    twice = Counter()
    for i,x in enumerate(coeff):
        twice[format(i,"011b").strip("0")] += int(x)
    shapes = {s:v for s,v in twice.items() if v}
    span = max(map(len,shapes),default=0)
    assert span==(0,4,7,0,0,6,7,2,8,8,8,0,6,8,9,4)[stage]
    for n,a,b,*_ in pairs:
        for mask in (a,b):
            # A 0 in a product means unrestricted. The product sums to the
            # number of starts at which every requested position is occupied.
            totals = Counter(blocks(n,mask,11))
            cost = sum(v*sum(freq for word,freq in totals.items()
                             if word&int(s or "0",2)==int(s or "0",2))
                       for s,v in shapes.items())
            assert cost==sum(g[list(blocks(n,mask,11))])
    if stage==10:
        n,x,y,*_ = pairs[16]
        def count(s,marks):
            return sum(all((j+i)%n in marks for i,b in enumerate(s) if b=="1") for j in range(n))
        active = {s:(v,count(s,x),count(s,y)) for s,v in shapes.items()
                  if count(s,x) or count(s,y)}
        assert active=={"1100001":(2,1,1),"1000101":(-2,1,0),"10000011":(-2,0,1)}
        for j in range(5):
            for completion in range(16):
                w = format(completion,"04b")
                value = 0
                for a,b,c in product((0,1),repeat=3):
                    full = w[:j]+f"{a}000{b}0{c}"+w[j:]
                    value += (-1)**(3-a-b-c)*g[int(full,2)]
                # w[2] is the nearest omitted right bit at j=2, left at j=3.
                assert value==2*(0,0,-1+3*int(w[2]),-int(w[2]),0)[j]
    return span


def verify_forecasts(stage,pairs,tensor,rows):
    B = CASES[stage][0]*16
    hold = {}
    answer = {}
    for i,(n,x,y,*_) in enumerate(pairs):
        # Rotating the list of centers is harmless when we sum all starts.
        both = [tensor[list(blocks(n,pts,11))].sum(axis=0) for pts in (x,y)]
        assert all(np.all(totals%2==0) for totals in both)
        hold[i] = tuple(c//2 for c in both)
    tables = zip(lookup(tensor[:,-1],2,9),lookup(tensor[:,-1],1,2),strict=True)
    for k,(biased,flat) in enumerate(tables,1):
        for i,(n,x,y,m,oriented) in enumerate(pairs):
            row = next(rows)
            assert (int(row["setting"]),int(row["pair"]),int(row["k"]))==(stage,i,k)
            near(row["time"],(k-1)*B/40)
            t = (k-1)*B//2
            hx,hy = (int(c[t]) for c in hold[i])
            assert (hx,hy)==(int(row["holdX"]),int(row["holdY"]))
            predictions = [(hx,hy,hx-hy)]
            for (weights,den),tags in ((biased,("numX","numY","den","X","Y","gap")),
                                       (flat,("flatX","flatY","flatden","uniformX","uniformY","uniformgap"))):
                u,v = (int(weights[list(blocks(n,a,k))].sum()) for a in (x,y))
                prediction = (rounded(u,den),rounded(v,den),rounded(u-v,den))
                assert (u,v,den,*prediction)==tuple(int(row[key]) for key in tags)
                if k<m or CASES[stage][1]=="even" and (not oriented or k<oriented):
                    assert u==v
                if i in (16,38) and k==7:
                    switches = 4 if i==16 else 20
                    mixed = sum((-1)**(3-a-b-c)*int(weights[64*a+switches*b+c])
                                for a,b,c in product((0,1),repeat=3))
                    assert mixed==u-v
                predictions.append(prediction)
            if k==11:
                assert len(set(predictions))==1
            answer[i,k] = predictions
    return hold,answer


def compare(pair,case,streams,hold):
    n,a,b,m,oriented = pair
    width,pulse,_ = CASES[case]
    stable = True
    endings = []
    first = []
    last_events = 0.
    windows = {}
    missed_sparse = sparse_disagreements = 0
    for mesh,(h,dt) in MESHES.items():
        rows = []
        bound = int((m-2)*width/h/2)
        for which in "XY":
            trial,history,events,snapshot = next(streams)
            assert trial["mark"]==which and int(trial["setting"])==case
            assert check_power(n,a,b,width,pulse,h)<1e-11 and float(trial["power"])<1e-11
            ok = accounting(trial,n,CASES[case],mesh,history,events)
            ticks = int(trial["last_tick"])
            last_events = max(last_events,ticks*dt)
            stable &= ok and ticks*dt<=120 and float(trial["late_edge"])>=.7
            phases = np.array(ints(snapshot["phase"]))*1e-8
            assert len(phases)==8*n
            jumps = np.diff(np.r_[phases,phases[0]])
            turns = -int(np.rint(jumps/(2*pi)).sum())
            if float(trial["margin"])>1e-7:
                assert turns==int(trial["turns"])==int(trial["sparse"])
            else:
                missed_sparse += 1
                sparse_disagreements += int(turns!=int(trial["turns"]))
            rows.append(history)
        left,right = rows
        assert np.array_equal(left[:bound+1],right[:bound+1])
        if pulse=="even":
            extended = round((oriented-2)*width/h/2) if oriented else len(left)-1
            assert np.array_equal(left[:extended+1],right[:extended+1])
            if n==36:
                assert not left.any() and not right.any()
        if mesh in ("mirror","negative"):
            assert all(np.array_equal(v,-w) for v,w in zip(rows,windows["fine"]))
            continue
        if mesh=="fine":
            for x,y in zip(rows,hold):
                assert np.array_equal(x[:len(y)],y)
        windows[mesh] = rows
        endings.append((int(left[-1]),int(right[-1])))
        unequal = np.flatnonzero(left!=right)
        first.append(float(unequal[0]*dt) if unequal.size else None)
    stable &= len(set(endings))==1
    x,y = endings[1]
    return dict(stable=stable,truth=(x,y,x-y),first=first,last=last_events,
                sparse=missed_sparse,disagree=sparse_disagreements)


def tabulate(results,k,method):
    c = Counter()
    for r in results:
        c["total"] += 1
        if not r["stable"]:
            c["unstable"] += 1
            continue
        truth = r["truth"]
        early = r["forecast"][k][0]
        output = r["forecast"][k][method] if method>=0 else (0,0,0)
        c["both"] += output[:2]==truth[:2]
        c["diff"] += output[2]==truth[2]
        c["unequal"] += truth[2]!=0
        c["unequal_hit"] += truth[2]!=0 and output[2]==truth[2]
        c["right_sign"] += truth[2]!=0 and output[2]*truth[2]>0
        c["opposite"] += output[2]*truth[2]<0
        c["false_gap"] += truth[2]==0 and output[2]!=0
        c["late"] += early[2]!=truth[2]
        c["fixed"] += early[2]!=truth[2] and output[2]==truth[2]
        c["spoiled"] += early[2]==truth[2] and output[2]!=truth[2]
        c["m_gt_k"] += r["m"]>k and truth[2]!=0
        c["only_pair"] += early[:2]!=truth[:2] and early[2]==truth[2]
        for j in (0,1):
            c["single"] += output[j]==truth[j]
            c["single_late"] += early[j]!=truth[j]
            c["single_fixed"] += early[j]!=truth[j] and output[j]==truth[j]
            c["single_spoiled"] += early[j]==truth[j] and output[j]!=truth[j]
    return c


def summary(results):
    for d in (16,8):
        section = [r for r in results if r["width"]==d and r["pair"]<38]
        print("D",d,"all",len(section),"last event",max(r["last"] for r in section))
        for k in range(1,12):
            summary = [tabulate(section,k,j) for j in (-1,0,1,2)]
            print(k,"null hold projected flat",[(v["both"],v["diff"],v["unequal_hit"]) for v in summary])
        for k in (7,11):
            for j in ([0,1,2] if k==7 else [0]):
                print(k,j,dict(tabulate(section,k,j)))
            for key in ("pulse","gamma","strength","m"):
                for value in sorted(set(r[key] for r in section)):
                    group = [r for r in section if r[key]==value]
                    print(k,key,value,dict(tabulate(group,k,1)))
    for r in results:
        if r["pair"] in (16,38):
            print("Example",r["pair"],r["case"],r["stable"],"truth",r["truth"],"first",r["first"],
                  "last",r["last"],"7",r["forecast"][7],"11",r["forecast"][11][0])
    print("Uncertified sparse",sum(r["sparse"] for r in results),"differ",sum(r["disagree"] for r in results))


def verify(details=False):
    csv.field_size_limit(8000000)
    boundary_test()
    library_rows = read("library")
    estimates = read("forecasts")
    pairs = candidates()
    trials = read("trials")
    logs = read("changes")
    snapshots = read("snapshot")
    forecasts = []
    spans = []
    for i,case in enumerate(CASES):
        r,log = next(trials),next(logs)
        assert int(r["id"])==int(r["setting"])==int(log["id"])==i and int(r["pair"])==-1
        assert r["mark"]=="library"
        history,events = event_history(log["values"],80*case[0])
        assert accounting(r,2048,case,"fine",history,events,True)
        source = library(i,library_rows,events)
        assert np.array_equal(source.sum(axis=0),2*history)
        forecasts.append(verify_forecasts(i,pairs,source,estimates))
        spans.append(product_audit(i,pairs,source))
    assert next(library_rows,None) is None and next(estimates,None) is None
    def target_stream(pair):
        for _ in range(12):
            r,l,s = next(trials),next(logs),next(snapshots)
            assert int(r["id"])==int(l["id"])==int(s["id"])==next_id[0] and int(r["pair"])==pair
            next_id[0] += 1
            yield r,*event_history(l["values"],round(320/float(r["dt"]))),s
    next_id = [16]
    results = []
    for i,(width,pulse,(gamma,amp)) in enumerate(CASES):
        holds,preds = forecasts[i]
        for j,pair in enumerate(pairs):
            outcome = compare(pair,i,target_stream(j),holds[j])
            results.append(dict(case=i,width=width,pulse=pulse,gamma=gamma,strength=amp,pair=j,
                                m=pair[3],forecast={k:preds[j,k] for k in range(1,12)},**outcome))
    assert all(next(stream,None) is None for stream in (trials,logs,snapshots)) and next_id[0]==7504
    if details:
        print("Retrospective maximum nonzero span per setting",spans)
        summary(results)
    primary = [r for r in results if r["pair"]<38 and r["width"]==16]
    s7,s11 = (tabulate(primary,k,1) for k in (7,11))
    print("103  Verified 16 reference rings, 7,488 targets and all protected histories.",
          f"At width 16 both endpoints correct in {s7['both']}/304 with seven slots, {s11['both']}/304 with eleven.")
    return results


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    if "--boundary" in sys.argv:
        boundary_test()
        print("103  Verified both widths and all reference boundaries, including the wrap.")
    else:
        verify("--details" in sys.argv)
