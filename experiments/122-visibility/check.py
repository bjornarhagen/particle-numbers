"""Audit all thresholds with exact substring counts and rational arithmetic."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import gcd, lcm
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
GRIDS = dict(base=(64,10), fine=(128,20), finer=(256,40), time=(128,40), extra=(512,80))
TICKS = dict(base=658, fine=1318, finer=2637, time=2639)
SPECIAL = {693:(7,13,-1), 695:(9,11,-1), 696:(17,21,1)}


def rows(name):
    file = HERE/(name+".csv")
    if not file.is_file() and name in ("masks","trials","changes"):
        file = HERE.parent/"111-subsets"/file.name
    with file.open() as stream:
        yield from csv.DictReader(stream)


def integers(s):
    return tuple(map(int,s.split()))


def coefficients(s,parse=int):
    result = {}
    for item in s.split():
        k,v = item.split(":")
        assert int(k) not in result and parse(v)
        result[int(k)] = parse(v)
    return result


def mask(positions):
    return sum(1<<i for i in positions)


def rotations(x,n=27):
    return [((x+(x<<n))>>j)%2**n for j in range(n)]


def reverse(x):
    return int(bin(x)[:1:-1],2)


def mirror(x):
    return min(rotations(reverse(x)))


def lags(x,n=27):
    return tuple((x&z).bit_count() for z in rotations(x,n))


def deck(x,k,n=27):
    return tuple(sorted(z%(1<<k) for z in rotations(x,n)))


def necklaces():
    # Use the gaps, in cyclic lexicographic order, as the generation criterion.
    result = set()
    for separators in combinations(range(1,27),5):
        pos = (0,)+separators+(27,)
        gaps = tuple(b-a for a,b in zip(pos,pos[1:]))
        if min(gaps[i:]+gaps[:i] for i in range(6))==gaps:
            x = min(rotations(mask(pos[:6])))
            assert x not in result
            result.add(x)
    assert sum(len(set(rotations(x))) for x in result)==296010
    return result


def tied(sizes):
    return sum(v*(v-1)//2 for v in sizes.values())


def universe(masks,detail):
    reflected = {x:mirror(x) for x in masks}
    lag = {x:lags(x) for x in masks}
    active = set(masks)
    for k,r in zip(range(24),rows("universe"),strict=True):
        words = {x:deck(x,k) for x in active}
        sizes = Counter(words.values())
        groups = Counter((w,lag[x]) for x,w in words.items())
        mirrors = sum(x<y and w==words.get(y)
                      for x,w in words.items() for y in [reflected[x]])
        values = (k,len(masks),len(masks)-len(active)+len(sizes),
                  tied(sizes),mirrors,tied(groups),tied(groups)-mirrors)
        assert tuple(int(r[key]) for key in "width masks rows ties mirrors paired other".split())==values
        for pre,num in zip(("","paired_","other_"),(values[3],values[5],values[6])):
            texts = [r[pre+tag] for tag in ("first","second")]
            if not num:
                assert texts==["",""]
                continue
            x,y = (min(rotations(mask(integers(s)))) for s in texts)
            assert x!=y and words[x]==words[y]
            assert not pre or lag[x]==lag[y]
            assert pre!="other_" or reflected[x]!=y
        if detail:
            print("H",*values)
        active = {x for x,w in words.items() if sizes[w]>1}
    assert not active


def exact(x,k,odd):
    # Count substrings with both ends occupied, keeping all internal zeros.
    counts = Counter()
    for u in rotations(x):
        if not u&1:
            continue
        for w in range(3,k+1):
            v = u%(1<<w)
            if v.bit_length()!=w or v.bit_count()<3:
                continue
            b = reverse(v)
            if b!=v or not odd:
                counts[min(b,v)] += -1 if odd and b<v else 1
    return {s:q for s,q in counts.items() if q}


def eliminate(basis,row):
    """Integer elimination. Keep one nonzero row per leading coordinate."""
    while row:
        j = min(row)
        if j not in basis:
            basis[j] = row
            return j
        old = basis[j]
        a,b = old[j],row[j]
        tmp = {i:a*v for i,v in row.items()}
        for i,v in old.items():
            tmp[i] = tmp.get(i,0)-b*v
        g = gcd(*tmp.values()) or 1
        row = {i:v//g for i,v in tmp.items() if v}


def reading(x,terms,odd,n=27):
    marks = rotations(x,n)
    def count(s):
        starts = x
        for j in range(1,s.bit_length()):
            if (s>>j)&1:
                starts &= marks[j]
        return starts.bit_count()
    total = 0
    for s,c in terms.items():
        back = reverse(s)
        value = count(s)
        if s!=back:
            value += (-1 if odd else 1)*count(back)
        total += c*value
    return total


def check_terms(terms,odd,k):
    assert all(0<s<2**k and s&1 and 3<=s.bit_count()<=6 and
               (s<reverse(s) or (not odd and s==reverse(s))) for s in terms)


def off_size(terms,odd,interior,gap):
    s = min(terms,key=lambda a:(-a.bit_length(),a.bit_count(),a))
    assert s==interior and gap==terms[s]!=0
    w = s.bit_length()-1
    fixed = {0,w,18+w,36+w,72,90}
    block = {j for j in range(1,w) if s&(1<<j)}
    block.update([j for j in range(19,26+w) if j!=18+w][:9-len(block)])
    x,y = (mask(i for i in range(108) if i in fixed or (i-z)%54 in block)
           for z in (0,18))
    assert x.bit_count()==y.bit_count()==24 and lags(x,108)==lags(y,108)
    assert deck(x,w,108)==deck(y,w,108) and deck(x,w+1,108)!=deck(y,w+1,108)
    assert reading(x,terms,odd,108)-reading(y,terms,odd,108)==gap


def ranks(masks,detail):
    lag = {x:lags(x) for x in masks}
    data = {(r["sector"],int(r["width"])):r for r in rows("rank")}
    assert len(data)==18
    for sector in ("odd","even"):
        odd = sector=="odd"
        # In both sectors use every orientation against one anchor per lag class.
        anchors = {}
        differences = []
        for x in sorted(masks):
            row = Counter(exact(x,11,odd))
            if lag[x] in anchors:
                row.subtract(anchors[lag[x]])
                differences.append({j:c for j,c in row.items() if c})
            else:
                anchors[lag[x]] = row
        basis = {}
        for row in sorted(differences,key=len):
            eliminate(basis,row)
        checked = set()
        for k in range(3,12):
            r = data[sector,k]
            offered = set()
            for width in range(3,k+1):
                for middle in range(1,1<<(width-2)):
                    s = (1<<(width-1))+2*middle+1
                    if s!=reverse(s) or not odd:
                        offered.add(min(s,reverse(s)))
            rank = sum(i<1<<k for i in basis)
            allowed = sum(i.bit_count()<=6 for i in offered)
            assert tuple(int(r[key]) for key in ("offered","allowed","rank","invisible"))==(
                len(offered),allowed,rank,allowed-rank)
            if detail:
                print(sector,k,len(offered),allowed,rank)
            if rank==allowed:
                assert r["terms"]==r["interior"]==r["gap"]==""
                continue
            terms = coefficients(r["terms"])
            check_terms(terms,odd,k)
            off_size(terms,odd,int(r["interior"]),int(r["gap"]))
            if r["terms"] in checked:
                continue
            checked.add(r["terms"])
            values = {}
            for x,sig in lag.items():
                y = reading(x,terms,odd)
                assert values.setdefault(sig,y)==y


def events(text):
    ns = integers(text)
    return {i:(p,n) for i,p,n in zip(ns[::3],ns[1::3],ns[2::3],strict=True)}


def wave_input():
    positions = {int(r["mask"]):integers(r["marks"]) for r in rows("masks")}
    ids = {min(rotations(mask(x))):i for i,x in positions.items()}
    full = {i:m for m,i in ids.items() if m.bit_count()==6}
    assert len(full)==59 and len(ids)==len(positions)==747
    split = {}
    for i in full:
        subsets = {}
        for bits in range(64):
            marks = mask(j for p,j in enumerate(positions[i]) if bits&(1<<p))
            subsets[marks] = ids[min(rotations(marks))]
        assert len(subsets)==64
        split[i] = subsets
    net = defaultdict(dict)
    stable = defaultdict(set)
    details = {}
    used = {j for i in SPECIAL for j in split[i].values()}
    for a,b in zip(rows("trials"),rows("changes"),strict=True):
        assert a["id"]==b["id"]
        setting,grid,i = int(a["setting"]),a["mesh"],int(a["mask"])
        assert 0<=setting<13 and i in positions and i not in net[setting,grid]
        cells,freq = GRIDS[grid]
        assert Fraction(a["h"])*cells==8 and Fraction(a["dt"])*freq==1
        log = events(b["ac"])
        changes = {j:p-n for j,(p,n) in log.items() if p!=n}
        assert sum(changes.values())==int(a["turns"])
        last = max(log,default=0)
        assert last==int(a["last_tick"])
        net[setting,grid][i] = changes
        if i in full and int(a["resolved"]) and last<=120*freq and Fraction(a["late_edge"])>=Fraction(7,10):
            stable[setting,i].add(grid)
        if setting==11 and grid!="extra" and i in used:
            assert Fraction(a["strength"])==Fraction(11,5) and Fraction(a["gamma"])==Fraction(27,500)
            details[grid,i] = log,log|events(b["bd_changes"])
    assert sum(map(len,net.values()))==40859
    return full,split,net,stable,details


def sixth(split,net,details,proofs):
    seen = set()
    for (setting,grid),group in net.items():
        if grid=="extra":
            continue
        for i,subsets in split.items():
            trace = Counter()
            for x,j in subsets.items():
                if x.bit_count()%2:
                    trace.subtract(group[j])
                else:
                    trace.update(group[j])
            terms = {t:c for t,c in trace.items() if c}
            if not terms:
                continue
            assert i in SPECIAL and setting==11
            seen.add((i,grid))
            u,v,sign = SPECIAL[i]
            tick = TICKS[grid]
            r = proofs.pop((setting,grid,"sixth",i))
            assert int(r["tick"])==tick and int(r["value"])==sum(terms.values())==sign
            assert coefficients(r["terms"])==terms and terms[tick]==sign and max(terms)==tick
            assert set(terms)-{tick}==({638,641} if i!=696 and grid=="base" else set())
            core = mask((0,3,15))
            assert max(details[grid,i][0])<tick
            for log in details[grid,subsets[core]]:
                assert max(t for t,pn in log.items() if sum(pn))==tick
            for x,j in subsets.items():
                a = int(x&core==core and not x&2)
                side = int(bool(x&mask((u,v))))
                for log in details[grid,j]:
                    pos,neg = log.get(tick,(0,0))
                    assert pos-neg==a*sign*side and pos+neg==a*(2-side)
    assert seen==set(product(SPECIAL,TICKS))


class Words:
    """Independent column space and all its linear constraints at each width."""
    def __init__(self,inputs):
        self.oriented = inputs|{-i:mirror(m) for i,m in inputs.items()}
        self.ids = set(inputs)
        unique = set(self.oriented.values())
        self.count = len(unique)
        self.d = sum(x<mirror(x) for x in unique)
        self.lag = {i:lags(m) for i,m in self.oriented.items()}
        self.decks = {}
        self.nulls = {}
        self.basis = {}
        self.width = {}
        self.cols = defaultdict(dict)
        for i,x in inputs.items():
            for s,c in exact(x,23,True).items():
                self.cols[s][i] = c
        for s in sorted(self.cols,key=lambda v:(v.bit_length(),-v)):
            j = eliminate(self.basis,self.cols[s])
            if j is not None:
                self.width[j] = s.bit_length()
        assert len(self.basis)==self.d

    def rank(self,k):
        return sum(w<=k for w in self.width.values())

    def deck(self,i,k):
        if k not in self.decks:
            self.decks[k] = {j:deck(m,k) for j,m in self.oriented.items()}
        return self.decks[k][i]

    def annihilates(self,terms,k):
        assert terms.keys()<=self.ids
        assert all(not dot(terms,col) for s,col in self.cols.items() if s<1<<k)

    def constraints(self,k):
        if k not in self.nulls:
            pivots = {i for i,w in self.width.items() if w<=k}
            checks = []
            for j in self.ids-pivots:
                v = {j:1}
                for p in sorted(pivots,reverse=True):
                    row = self.basis[p]
                    q = dot(row,v)
                    if q:
                        v[p] = -Fraction(q,row[p])
                scale = lcm(*(x.denominator for x in v.values()))
                vec = {i:int(a*scale) for i,a in v.items()}
                self.annihilates(vec,k)
                checks.append(vec)
            self.nulls[k] = checks
        return self.nulls[k]


def dot(v,w):
    return sum(c*w.get(i,0) for i,c in v.items())


def estimates(space,labels,hist,fit,witness):
    assert labels.keys()==space.ids
    assert tuple(int(fit[tag]) for tag in ("measured","oriented","freedom","arbitrary"))==(
        len(labels),space.count,space.d,max(space.width.values(),default=0))
    readings = labels|{-i:-v for i,v in labels.items()}
    for tag in ("lookup","powered"):
        k = int(fit[tag])
        assert 0<=k<=23
        def key(i,k):
            return space.deck(i,k),space.lag[i] if tag=="powered" else None
        bins = {}
        for i,v in readings.items():
            assert bins.setdefault(key(i,k),v)==v
        r = witness(tag)
        assert int(r["width"])==k-1
        if k:
            x,y = integers(r["terms"])
            assert key(x,k-1)==key(y,k-1)
            assert readings[x]-readings[y]==int(r["value"])!=0
        else:
            assert r["terms"]=="" and not int(r["value"])
    k = int(fit["linear"])
    assert 0<=k<=23 and space.rank(k)==int(fit["rank"])
    r = witness("fit")
    assert int(r["width"])==k
    terms = coefficients(r["terms"],Fraction)
    check_terms(terms,True,k)
    assert all(reading(space.oriented[i],terms,True)==v for i,v in readings.items())
    r = witness("lower")
    assert int(r["width"])==k-1
    if k:
        bad = coefficients(r["terms"])
        space.annihilates(bad,k-1)
        assert dot(bad,labels)==int(r["value"])!=0
    else:
        assert r["terms"]=="" and not int(r["value"])
    if hist is None:
        assert fit["history"]==fit["history_rank"]==""
        return
    h = int(fit["history"])
    assert k<=h<=23 and space.rank(h)==int(fit["history_rank"])
    changes = defaultdict(dict)
    for i in labels:
        for t,v in hist[i].items():
            changes[t][i] = v
    assert all(not dot(test,d) for test in space.constraints(h) for d in changes.values())
    if h:
        r = witness("history")
        assert int(r["width"])==h-1
        test = coefficients(r["terms"])
        space.annihilates(test,h-1)
        tick = int(r["tick"])
        lower = space.constraints(h-1)
        assert tick==min(t for t,d in changes.items() if any(dot(a,d) for a in lower))
        assert dot(test,changes[tick])==int(r["value"])!=0
        assert tick>(h-2)*GRIDS[fit["mesh"]][0]//2


def waves(detail):
    full,split,net,stable,details = wave_input()
    proofs = {}
    for r in rows("witnesses"):
        tag = r["kind"]
        key = int(r["setting"]),r["mesh"],tag,int(r["width"]) if tag=="sixth" else None
        assert key not in proofs
        proofs[key] = r
    sixth(split,net,details,proofs)
    main = Words(full)
    for (s,grid),r in zip(product(range(13),(*GRIDS,"stable")),rows("fits"),strict=True):
        assert int(r["setting"])==s and r["mesh"]==grid
        if grid=="stable":
            kept = {}
            for i in full:
                ends = {sum(net[s,g][i].values()) for g in GRIDS}
                if len(ends)==1 and stable[s,i]==set(GRIDS):
                    kept[i] = ends.pop()
            space = Words({i:full[i] for i in kept})
            estimates(space,kept,None,r,lambda tag:proofs.pop((s,grid,tag,None)))
        else:
            answers = {i:sum(net[s,grid][i].values()) for i in full}
            estimates(main,answers,net[s,grid],r,lambda tag:proofs.pop((s,grid,tag,None)))
        if detail:
            print("fit",*r.values())
    assert not proofs


def verify(details=False):
    masks = necklaces()
    universe(masks,details)
    ranks(masks,details)
    waves(details)
    print(f"122  Checked {len(masks):,} necklaces, 18 ranks, 78 endpoint fits, "
          "65 histories and 3,068 sixth-order traces.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation.")
    verify("--details" in sys.argv)
