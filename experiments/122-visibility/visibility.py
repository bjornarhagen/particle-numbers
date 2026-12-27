"""Exact limits of retrospective local fitting. Run python run.py 122."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from itertools import combinations
from math import gcd, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
GRIDS = {"base":64,"fine":128,"finer":256,"time":128,"extra":512}
SELECTED = {693:-1,695:-1,696:1}
UNIVERSE = ("width masks rows ties mirrors paired other "
            "first second paired_first paired_second other_first other_second")
RANK = "sector width offered allowed rank invisible terms interior gap"
FITS = ("setting mesh measured oriented freedom lookup powered linear rank "
        "history history_rank arbitrary")
WITNESS = "setting mesh kind width tick value terms"


def read(name):
    path = HERE/(name+".csv")
    if not path.exists():
        path = HERE.parent/"111-subsets"/path.name
    with path.open() as f:
        yield from csv.DictReader(f)


def ints(seq):
    return tuple(map(int,seq.split()))


def packed(values):
    return " ".join(map(str,values))


def weights(terms):
    return packed(f"{k}:{v}" for k,v in sorted(terms.items()) if v)


def canonical(points):
    return min((tuple(sorted((x-y)%27 for x in points)) for y in points),default=())


def reflect(points):
    return canonical(tuple(-x for x in points))


def reverse(s):
    return int(f"{s:b}"[::-1],2)


def profile(points):
    # Sort starts by their full directed words. Every shorter word is then a prefix.
    mask = sum(1<<(26-j) for j in points)
    doubled = (mask<<27)+mask
    return tuple(sorted((doubled>>i)%2**27 for i in range(27)))


def signature(points):
    return tuple(sorted((x-y)%27 for x in points for y in points))


def inventory():
    masks = []
    for marking in combinations(range(1,27),5):
        m = (0,)+marking
        if canonical(m)==m:
            masks.append(m)
    return masks


def collisions(masks):
    profiles = [profile(m) for m in masks]
    classes = [signature(m) for m in masks]
    mirrors = [reflect(m) for m in masks]
    bins = [list(range(len(masks)))]
    for k in range(24):
        if k:
            split = []
            for group in bins:
                if len(group)==1:
                    split.append(group)
                else:
                    parts = defaultdict(list)
                    for i in group:
                        parts[tuple(x>>(27-k) for x in profiles[i])].append(i)
                    split.extend(parts.values())
            bins = split
        ties = paired = mirror = 0
        example = [None]*3
        for ids in bins:
            if len(ids)<2:
                continue
            ties += len(ids)*(len(ids)-1)//2
            if example[0] is None:
                example[0] = ids[:2]
            groups = defaultdict(list)
            for i in ids:
                groups[classes[i]].append(i)
            for group in groups.values():
                for i,j in combinations(group,2):
                    paired += 1
                    if example[1] is None:
                        example[1] = i,j
                    if mirrors[i]==masks[j]:
                        mirror += 1
                    elif example[2] is None:
                        example[2] = i,j
        samples = [packed(masks[i]) if pair else "" for pair in example for i in (pair or (0,0))]
        yield k,len(masks),len(bins),ties,mirror,paired,paired-mirror,*samples


def products(points,n,limit):
    # The low bit denotes the first required position. Enumerate occupied subsets.
    out = Counter()
    for i in points:
        after = sum(1<<((j-i)%n) for j in points if 0<(j-i)%n<limit)
        t = after
        while t:
            if 2<=t.bit_count()<=5:
                out[1+t] += 1
            t = (t-1)&after
    return out


def split(counts,odd):
    result = Counter()
    for x,c in counts.items():
        r = reverse(x)
        if x!=r or not odd:
            result[min(x,r)] += -c if odd and x>r else c
    return {x:c for x,c in result.items() if c}


def add(v,w,factor):
    for i,a in w.items():
        value = v.get(i,0)+factor*a
        if value:
            v[i] = value
        else:
            v.pop(i,None)


def integral(v):
    """Make an integer row with no common factor."""
    scale = lcm(*(q.denominator for q in v.values()))
    r = {k:int(q*scale) for k,q in v.items() if q}
    den = gcd(*r.values())
    return {k:q//den for k,q in r.items()}


def echelon(rows):
    basis = {}
    for v in sorted(rows,key=lambda row:(max(row,default=0),len(row))):
        while v:
            p = min(v)
            if p not in basis:
                basis[p] = v
                break
            old = basis[p]
            common = gcd(old[p],v[p])
            f,g = old[p]//common,v[p]//common
            if f!=1:
                v = {k:t*f for k,t in v.items()}
            add(v,old,-g)
            if v and (abs(f)>1 or abs(g)>1):
                v = integral(v)
    return basis


def null(basis,free):
    ans = {free:1}
    for p in sorted(basis,reverse=True):
        if p<free:
            q = sum(v*ans.get(i,0) for i,v in basis[p].items())
            if q:
                ans[p] = -F(q,basis[p][p])
    return integral(ans)


def contrast(terms,odd):
    # Direct off-size check on the 118 pair, with the same weight for every start.
    s = min(terms,key=lambda x:(-x.bit_length(),x.bit_count(),x))
    w = s.bit_length()-1
    I = {j for j in range(1,w) if (s>>j)&1}
    fill = [d for d in range(1,8+w) if d!=w][:9-len(I)]
    A = {0,w,18+w,36+w,72,90}
    block = I|{18+k for k in fill}
    scores = []
    for shift in (0,18):
        m = A|{(i+u+shift)%108 for i in block for u in (0,54)}
        C = split(products(m,108,w+1),odd)
        scores.append(sum(a*C.get(x,0) for x,a in terms.items()))
    return s,scores[0]-scores[1]


def ranks(masks):
    originals = {}
    even,odd = [],[]
    for m in masks:
        if reflect(m)<m:
            continue
        counts = products(m,27,11)
        odd.append(split(counts,True))
        symmetric = split(counts,False)
        key = signature(m)
        if key in originals:
            add(symmetric,originals[key],-1)
            even.append(symmetric)
        else:
            originals[key] = symmetric
    for sector,rows in (("odd",odd),("even",even)):
        basis = echelon(rows)
        for k in range(3,12):
            offered = [i for i in range(7,1<<k,2) if i.bit_count()>=3 and
                       (i<reverse(i) or (sector=="even" and i==reverse(i)))]
            allowed = [i for i in offered if i.bit_count()<=6]
            missing = [i for i in allowed if i not in basis]
            example = ("","","")
            if missing:
                terms = null(basis,missing[0])
                s,value = contrast(terms,sector=="odd")
                example = weights(terms),s,value
            yield sector,k,len(offered),len(allowed),len(allowed)-len(missing),len(missing),*example


def dot(v,w):
    return sum(t*w.get(i,0) for i,t in v.items())


def ordered_basis(masks):
    """Greedy signed columns in order of width, and the rows reading their coefficients."""
    columns = defaultdict(dict)
    for i,m in masks.items():
        for s,v in split(products(m,27,23),True).items():
            columns[s][i] = v
    basis = []
    for s,v in sorted(columns.items()):
        expansion = {s:1}
        for p,u,terms,_ in basis:
            if p in v:
                q = -v[p]
                add(v,u,q)
                add(expansion,terms,q)
        if not v:
            continue
        p = min(v)
        factor = F(1,v[p])
        u = {i:q*factor for i,q in v.items()}
        terms = {i:q*factor for i,q in expansion.items()}
        row = {p:1}
        for _,old,_,reader in basis:
            if p in old:
                add(row,reader,-old[p])
        basis.append((p,u,terms,row))
        if len(basis)==len(masks):
            break
    assert len(basis)==len(masks)
    return [(max(terms).bit_length(),terms,reader,integral(reader))
            for p,u,terms,reader in basis]


def lookup(masks):
    oriented = dict(masks)
    for i,m in masks.items():
        oriented[-i] = reflect(m)
    words = {i:profile(m) for i,m in oriented.items()}
    lag = {i:signature(m) for i,m in oriented.items()}
    tests = []
    for i,j in combinations(oriented,2):
        first = 28-max(x^y for x,y in zip(words[i],words[j])).bit_length()
        tests.append((first,i,j,lag[i]==lag[j]))
    return sorted(tests,reverse=True)


def design(inputs):
    catalog = {m:i for i,m in inputs.items()}
    representatives,orient = {},{}
    for i,m in inputs.items():
        j = catalog.get(reflect(m))
        if j!=i and (j is None or j>i):
            representatives[i] = m
        orient[i] = (j if j is not None and j<i else i,
                     0 if j==i else -1 if j is not None and j<i else 1)
    basis = ordered_basis(representatives)
    # Include self-reflections as zero labels for the arbitrary lookup test.
    tested = {i:m for i,m in inputs.items() if orient[i][0]==i}
    return representatives,orient,basis,lookup(tested)


def obstruction(reader,labels):
    signals = Counter()
    for j,c in reader.items():
        for t,v in labels[j].items():
            signals[t] += c*v
    tick = min((t for t,v in signals.items() if v),default=None)
    if tick is not None:
        return tick,signals[tick]


def estimate(setting,mesh,catalog,labels,traces):
    reps,orient,basis,tests = catalog
    for j,(i,sign) in orient.items():
        assert labels[j]==sign*labels[i]
        if traces is not None:
            assert traces[j]=={t:sign*v for t,v in traces[i].items() if sign*v}
    record = []
    readings = labels | {-j:-v for j,v in labels.items()}
    for kind in ("lookup","powered"):
        for k,i,j,same in tests:
            if readings[i]!=readings[j] and (same or kind=="lookup"):
                record.append((kind,k-1,"",readings[i]-readings[j],packed((i,j))))
                break
        else:
            record.append((kind,-1,"",0,""))
    upper = {}
    linear = 0
    lower = (-1,"",0,"")
    history = rank_at_history = ""
    history_test = None
    for width,terms,reader,witness in basis:
        q = dot(reader,labels)
        if q:
            add(upper,terms,q)
            linear = width
            lower = (width-1,"",dot(witness,labels),weights(witness))
    if traces is not None:
        history = 0
        for width,terms,reader,witness in reversed(basis):
            if width<history:
                break
            gap = obstruction(witness,traces)
            if gap is not None and (not history or gap[0]<history_test[1]):
                history = width
                history_test = (width-1,*gap,weights(witness))
        rank_at_history = sum(t[0]<=history for t in basis)
    sizes = [row[1]+1 for row in record]
    record += [("lower",*lower),("fit",linear,"","",weights(upper))]
    if history_test:
        record.append(("history",*history_test))
    row = (setting,mesh,len(labels),len(reps)*2+sum(not s for j,s in orient.values()),
           len(reps),*sizes,linear,sum(t[0]<=linear for t in basis),history,
           rank_at_history,max((t[0] for t in basis),default=0))
    return row,[(setting,mesh,*r) for r in record]


def events(text):
    values = iter(ints(text))
    return {t:(p,n) for t,p,n in zip(values,values,values,strict=True)}


def sixth(index,full):
    subsets = {}
    for j,points in full.items():
        subsets[j] = {tuple(part):index[canonical(part)] for size in range(7)
                      for part in combinations(points,size)}
    return subsets


def exceptional(subsets,signals,details):
    for (setting,grid,mask),changes in sorted(signals.items()):
        terms = {i:q for i,q in changes.items() if q}
        if not terms:
            continue
        triple = subsets[mask].get((0,3,15))
        tick = max(details[grid,triple][0]) if triple is not None and setting==11 else ""
        yield setting,grid,"sixth",mask,tick,sum(terms.values()),weights(terms)


def evidence(full,subsets):
    rows = defaultdict(list)
    histories,answers = defaultdict(dict),defaultdict(dict)
    contributions = defaultdict(list)
    selected = set()
    for mask,sets in subsets.items():
        for points,j in sets.items():
            contributions[j].append((mask,(-1)**len(points)))
            if mask in SELECTED:
                selected.add(j)
    details,signals = {},defaultdict(Counter)
    for r,s in zip(read("trials"),read("changes"),strict=True):
        assert r["id"]==s["id"]
        setting,g,j = int(r["setting"]),r["mesh"],int(r["mask"])
        ac = events(s["ac"])
        net = {t:p-n for t,(p,n) in ac.items() if p!=n}
        if j in full:
            value = int(r["turns"])
            ok = (int(r["resolved"]) and int(r["last_tick"])*F(r["dt"])<=120 and
                  F(r["late_edge"])>=F(7,10))
            rows[setting,j].append((value,ok))
            histories[setting,g][j] = net
            answers[setting,g][j] = value
        if g!="extra":
            if setting==11 and j in selected:
                details[g,j] = ac,ac|events(s["bd_changes"])
            for mask,sign in contributions[j]:
                add(signals[setting,g,mask],net,sign)
    stable = {}
    for setting in range(13):
        stable[setting] = {j:x[0][0] for j in full if len(set(x:=rows[setting,j]))==1 and x[0][1]}
    return answers,histories,stable,list(exceptional(subsets,signals,details))


def write(name,header,rows):
    with (HERE/(name+".csv")).open("w",newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def run():
    masks = inventory()
    write("universe",UNIVERSE,collisions(masks))
    write("rank",RANK,ranks(masks))
    index = {ints(r["marks"]):int(r["mask"]) for r in read("masks")}
    full = {j:m for m,j in index.items() if len(m)==6}
    main = design(full)
    answers,histories,stable,witness = evidence(full,sixth(index,full))
    fits = []
    for s in range(13):
        for grid in (*GRIDS,"stable"):
            if grid=="stable":
                labels = stable[s]
                catalog = design({j:full[j] for j in labels})
                row,proof = estimate(s,grid,catalog,labels,None)
            else:
                row,proof = estimate(s,grid,main,answers[s,grid],histories[s,grid])
            fits.append(row)
            witness.extend(proof)
    write("fits",FITS,fits)
    write("witnesses",WITNESS,witness)
    print(f"122  Measured {len(masks):,} necklaces, {len(fits)} fits and {len(witness)} witnesses.")


if __name__=="__main__":
    run()
