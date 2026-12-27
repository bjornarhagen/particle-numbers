"""Independent checks on patch enclosures, displacement and tap predictions."""
from collections import Counter, defaultdict
import csv
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
S = 2**36
N = 27*128
SUB = 2**16
RINGS = dict(zip(("119A","119B","119C","119D","121A","121B","121C","121D"), (
    (0,1,6,10,12,19), (0,6,7,12,16,25), (0,2,5,12,20,23), (0,2,5,9,12,21),
    (0,1,3,9,12,22), (0,1,3,13,19,22), (0,2,4,9,12,18), (0,2,4,9,18,21))))
TAPS = ("017","026","028","037","038")


def rows(name, parent=None):
    file = HERE/(name+".csv")
    if parent:
        file = HERE.parent/parent/"patches.csv"
        if not file.is_file():
            file = HERE/("patches"+parent[:3]+".csv")
    with file.open() as f:
        yield from csv.DictReader(f)


def product(a,b):
    values = [u*v for u in a for v in b]
    return min(values), max(values)


def check_axis(segment, left, right):
    lo,hi = segment
    assert 0 <= lo < hi <= S
    if (lo,hi)==(0,S):
        return
    def test(s):
        # Interpolate component intervals after scaling by S.
        def axis(point):
            a,b = point
            return [(x*(S-s)+y*s-2*S,x*(S-s)+y*s+2*S) for x,y in zip(a,b)]
        x,y = axis(left)
        u,v = axis(right)
        plus,minus = product(x,v), product(y,u)
        return int(plus[0]>minus[1])-int(plus[1]<minus[0])
    assert test(0)==test(lo)!=0
    assert test(S)==test(hi)==-test(lo)


def read_events():
    saved = {}
    for row in rows("events"):
        tag = row["study"]+row["case"]
        key = tag,int(row["tick"]),int(row["site"])
        assert key not in saved
        saved[key] = tuple(int(row[k]) for k in
                           ("positive","negative","time_lo","time_hi","space_lo","space_hi"))
    seen = set()
    for source in ("119-launch","121-decks","124-triples"):
        for r in rows("",source):
            if source[:3]=="124" and r["case"] not in TAPS:
                continue
            assert int(r["unresolved"])==0
            key = source[:3]+r["case"],int(r["tick"]),int(r["site"])
            assert key[0] in RINGS or key[0][3:] in TAPS
            assert key not in seen and 1<=key[1]<=6000 and 0<=key[2]<N
            seen.add(key)
            signs = int(r["positive"]),int(r["negative"])
            if sum(signs)==0:
                assert key not in saved
                continue
            assert signs == saved[key][:2]
            if sum(signs)>1:
                assert saved[key][2:]==(0,S,0,S)
                continue
            a,b,c,d = [tuple(int(r[t+v]) for v in "xy") for t in "abcd"]
            check_axis(saved[key][2:4],(a,b),(d,c))
            check_axis(saved[key][4:6],(a,d),(b,c))
    assert not set(saved)-seen
    assert {tag for tag,_,_ in saved}==set(RINGS)|{"124"+k for k in TAPS}
    return saved


def placements():
    for name,m in RINGS.items():
        for i,j,k in permutations(m,3):
            for s in (-1,1):
                x,y = (s*(j-i))%27,(s*(k-i))%27
                if 1<=x<y<=8 and "0"+str(x)+str(y) in TAPS:
                    yield "0"+str(x)+str(y),name,i,s,tuple(sorted(set(m)-{i,j,k}))


@lru_cache(None)
def distances(rest):
    # Seed all perturbed sites, then sweep both ways on the cycle.
    out = [0 if j//128 in rest else N for j in range(N)]*2
    for j in range(1,2*N):
        out[j] = min(out[j],out[j-1]+1)
    for j in range(2*N-2,-1,-1):
        out[j] = min(out[j],out[j+1]+1)
    return tuple(min(x,y) for x,y in zip(out[:N],out[N:]))


def gap(a,b):
    ds = [abs(x-y) for x in a for y in b]
    intersect = max(a[0],b[0])<=min(a[1],b[1])
    return (0 if intersect else min(ds)), max(ds)


def transfers(data):
    saved = {}
    for r in rows("matches"):
        tag = r["triple"],r["ring"],int(r["q"]),int(r["orientation"]),int(r["tick"]),int(r["source"])
        assert tag not in saved
        saved[tag] = tuple(int(r[k]) if r[k] else None for k in
                           ("target","distance","predict_pos","predict_neg","actual_pos","actual_neg",
                            "shifted_pos","shifted_neg","time_min","time_max","space_min","space_max"))
    hits = {}
    for triple,ring,q,s,rest in placements():
        dist = distances(rest)
        for (label,t,j),values in data.items():
            if label != "124"+triple:
                continue
            key = triple,ring,q,s,t,j
            # Transform bond midpoint around the center of its source slot.
            p = (128*q+64+s*(j+1-64)-1)%N
            m = min(dist[p],dist[(p+1)%N])
            count = values[:2][::s]
            got = data.get((ring,t,p),(0,0))
            shift = data.get((ring,t,(p+128)%N),(0,0))
            bounds = (None,)*4
            if count==got[:2] and sum(count)==1:
                u = values[4:6] if s==1 else (S-values[5],S-values[4])
                bounds = (*gap(values[2:4],got[2:4]),*gap(u,got[4:6]))
            if m>=t:
                assert count==got[:2] and not bounds[0] and not bounds[2]
            record = p,m,*count,*got[:2],*shift[:2],*bounds
            assert saved.pop(key)==record
            hits[key] = record
    assert not saved
    return hits


def coefficients(pair):
    # Directly count all signed contributions fitting a nine-slot arc.
    out = Counter()
    for name,sign in ((pair[:4],1),(pair[:3]+pair[-1],-1)):
        for n in range(3,7):
            for group in combinations(RINGS[name],n):
                for start in group:
                    pos = tuple(sorted((u-start)%27 for u in group))
                    if pos[-1]>8:
                        continue
                    reflected = tuple(pos[-1]-j for j in reversed(pos))
                    if pos!=reflected:
                        k = "".join(map(str,min(pos,reflected)))
                        out[k] += sign if pos<reflected else -sign
    assert all(t in TAPS for t,v in out.items() if v)
    return {t:v for t,v in out.items() if v}


def check_profiles(data,detail):
    recorded = {}
    for row in rows("profiles"):
        key = row["pair"],int(row["tick"]),int(row["offset"])
        assert key not in recorded
        recorded[key] = int(row["actual"]),int(row["prediction"])
    for pair in ("119AB","119CD","121AB","121CD"):
        pred = {"124"+key:c for key,c in coefficients(pair).items()}
        real = {pair[:4]:1,pair[:3]+pair[-1]:-1}
        raw = Counter()
        estimated = Counter()
        for (name,t,j),v in data.items():
            offset = 64-abs((j+1)%128-64)
            raw[t,offset] += (v[0]-v[1])*real.get(name,0)
            estimated[t,offset] += (v[0]-v[1])*pred.get(name,0)
        err = Counter()
        differs = set()
        for t,offset in set(raw)|set(estimated):
            obs,guess = raw[t,offset],estimated[t,offset]
            if obs or guess:
                assert recorded.pop((pair,t,offset))==(obs,guess)
            if obs!=guess:
                differs.add(t)
                err[t] += obs-guess
        total = {k for k,v in err.items() if v}
        gap_now = count = 0
        for i in range(1,6001):
            gap_now += err[i]
            count += int(gap_now!=0)
        if detail:
            print(pair,"profiles",min(differs,default=None),len(differs),
                  "increments",min(total,default=None),len(total),
                  "hidden",sorted(differs-total),"unequal winding ticks",count,"final error",gap_now)
    assert not recorded


def summary(rows):
    c = Counter()
    for value in rows:
        c["n"] += 1
        c["control"] += int(value[2:4]==value[6:8])
        c["match"] += int(value[2:4]==value[4:6])
        if value[8] is not None:
            a,b,x,y = value[8:]
            c["fine"] += int(max(b,y)<SUB)
            c["different"] += int(max(a,x)>0)
            c["large"] += int(max(a,x)>=SUB)
    return dict(c)


def predictions(data,hits):
    inverse = [("026","119A",12,-1,967,496,1166,-1),
               ("026","119C",2,-1,967,496,3342,-1),
               ("017","119B",7,-1,1204,533,489,1),
               ("037","119C",20,1,1157,470,3030,-1),
               ("037","119D",2,1,1157,470,726,-1),
               ("037","119D",12,-1,1157,470,1192,-1)]
    for *prefix,j,s in inverse:
        tap,_,_,_,t,source = prefix
        zero = data.get(("124"+tap,t,source),(0,0))
        print("inverse",tap,t,j,zero[:2]==(int(s>0),int(s<0)),hits.get(tuple(prefix)))
    for triple,t,sign in (("028",1373,1),("038",1384,-1),("038",1390,1),
                          ("038",1454,-1),("038",1506,1),("038",1542,-1)):
        group = [v for (k,u,_),v in data.items() if k=="124"+triple and u==t]
        premise = len(group)==1 and group[0][:2]==(int(sign>0),int(sign<0))
        rows = [v for (tag,ring,_,_,i,_),v in hits.items()
                if tag==triple and ring[:3]=="121" and i==t]
        print("forward",triple,t,"premise",premise,summary(rows) if premise else "failed")
    by_speed = defaultdict(list)
    for (_,_,_,_,t,_),v in hits.items():
        m = v[1]
        label = "stencil" if m>=t else "above one" if 5*m>2*t else "at or below one"
        by_speed[label].append(v)
    for label,records in sorted(by_speed.items()):
        print(label,summary(records))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable checks.")
    detail = "--details" in sys.argv
    data = read_events()
    hits = transfers(data)
    check_profiles(data,detail)
    if detail:
        predictions(data,hits)
    print("127 verified",len(data),"event cells and",len(hits),"transfer opportunities")
