"""Audit mixed groups and the ten-slot rule. Add --replay to check trajectories."""
from collections import Counter
import csv
import importlib.util
from itertools import product
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
source = HERE.parent/"146-rebound"/"check.py"
if not source.is_file():
    source = HERE/"check146.py"
spec = importlib.util.spec_from_file_location("check146",source)
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)
lib.HERE = lib.wave.HERE = HERE
table = lib.table


def ring(n,starts,forward):
    return n,tuple(k+j for k in starts for j in (0,2 if k in forward else 4,6))


def rings():
    r = {f"r{g}":ring(2*g,(0,g),{0}) for g in range(11,19)}
    starts = (0,13,27,41,55)
    r["A"] = ring(69,starts,{0,13,27})
    r["B"] = ring(69,starts,{27,41,55})
    return r


def geometry(layout):
    a,b = set(layout["A"][1]),set(layout["B"][1])
    def hist(m,k):
        return Counter(tuple((j+i)%69 in m for i in range(k)) for j in range(69))
    for width in range(1,11):
        assert (hist(a,width)==hist(b,width))==(width<10)
    def taps(s):
        return (0,3-s,6)
    for g,s,w in product(range(11,19),(-1,1),(-1,1)):
        x = taps(s)
        y = {*x,*(g+j for j in taps(w))}
        assert max(x)+9<2*g
        for j in range(6,10):
            total = sum(((i+2 in y)-(i+j-2 in y))*(i+j in y) for i in x)
            assert 2*total==(2*s if j==6 else -(s+w)*(g==j+4))
    for name,mask in (("A",a),("B",b)):
        def signed(k):
            return sum((((i+2)%69 in mask)-((i+k-2)%69 in mask))*((i+k)%69 in mask) for i in mask)
        assert [signed(k) for k in range(6,10)]==[1,0,0,-1 if name=="A" else 1]


def piece(cells,n,start,g):
    result = {}
    lo = 128*start+447
    hi = lo+128*g
    for (t,j),pair in cells.items():
        for k in (j,j+128*n):
            if lo<=k<=hi:
                result[t,k-lo] = pair
    return result


def opposite(cells,g):
    return {(t,128*g-j):(y,x) for (t,j),(x,y) in cells.items()}


def references(new,details):
    old = {}
    peaks = [int(row["peak_cap"]) for row in table("trials") if row["case"].startswith("r")]
    for g in range(11,16):
        if g==11:
            _,field,cap = lib.archived("139-contact",11,"g11")
        else:
            _,field,cap = lib.archived("136-approach",30,str(g))
        peaks.append(cap)
        old[g] = field
    assert len(peaks)==13
    lib.transfer_bound()
    assert 447-(-513)==128*11-448==960
    assert 4*1289**2100*2**112<711**2100*2**1920
    assert (4*2**56-1)**2>15*2**112
    proof = max(peaks)<15*65536
    if details:
        print("reference cap",max(peaks),"of",15*65536,"proof",proof)
    parts = {}
    for g in range(11,19):
        label = "g11" if g==11 else str(min(g,30-g))
        first = 0 if g<16 else 30-g
        chosen = old[min(g,30-g)]
        sample = piece(chosen,11 if g==11 else 30,first,g)
        parts[g,"++"] = label,sample
        parts[g,"--"] = label,opposite(sample,g)
        ref = f"r{g}"
        parts[g,"+-"] = ref,piece(new[ref],2*g,0,g)
        parts[g,"-+"] = ref,piece(new[ref],2*g,g,g)
    return parts,proof


def doubled(cells,g):
    net = Counter()
    for (t,j),(p,n) in cells.items():
        net[t] += (p-n)*(2-int(j in {0,128*g}))
    values = [0]
    for i in range(1,6001):
        values.append(values[-1]+net[i])
    return values


def sectors(parts,base,proof,details):
    remaining = {(g,s,t) for g,s in parts for t in (2100,6000)}
    excluded = 0
    H = {}
    for row in table("boundaries"):
        g,s,end = int(row["gap"]),row["directions"],int(row["through"])
        remaining.remove((g,s,end))
        label,cells = parts[g,s]
        assert label==row["reference"]
        use = {k:v for k,v in cells.items() if k[0]<=end}
        p = sum(u for u,v in use.values())
        n = sum(v for u,v in use.values())
        same = s[0]==s[1]
        lo,hi = {},{}
        for (i,j),pair in use.items():
            if j==0:
                lo[i] = pair
            if j==128*g:
                hi[i] = pair if same else pair[::-1]
        bad = sum(lo.get(t)!=hi.get(t) for t in set(lo)|set(hi))
        refl = opposite(use,g)
        fail = "" if same else str(sum(refl.get(k)!=v for k,v in use.items()))
        l,r = sum(map(sum,lo.values())),sum(map(sum,hi.values()))
        W = doubled(use,g)
        assert tuple(int(row[k]) for k in ("positives","negatives","left","right",
                                          "half_net2","boundary_misses"))==(p,n,l,r,W[-1],bad)
        assert fail==row["reflection_misses"]
        if not same:
            assert use==refl and all(not z for z in W)
            assert not any(j==64*g for i,j in use)
        if end==2100:
            if proof:
                assert bad==0
            excluded += l+r
            H[g,s] = W[:2101]
    assert not remaining
    for g in range(11,19):
        assert H[g,"++"]==[-v for v in H[g,"--"]]
        assert all(v%2==0 for v in H[g,"++"])
        if g>=14:
            assert H[g,"++"]==[2*v for v in base[:2101]]
        assert H[g,"++"][-1]==2*(g not in (12,13))
    if details:
        print("occupied boundary cells through 2100",excluded)
    return H


def targets(parts,H,proof,base,new,curves,details):
    active = iter(table("changes"))
    last = None
    for t,u in enumerate(base):
        a,b = u-int(t>=1593),u+int(t>=1593)
        values = u,a,curves["A"][t],b,curves["B"][t]
        if t in (2100,6000) or last!=values:
            r = next(active)
            keys = "tick U predicted_A W_A predicted_B W_B"
            assert tuple(int(r[k]) for k in keys.split())==(t,*values)
            last = values
    assert next(active,None) is None
    untested = set(product("AB",(2100,6000)))
    for r in table("transfers"):
        name,end = r["case"],int(r["through"])
        untested.remove((name,end))
        sequence = ["++","++","+-","--","-+"] if name=="A" else ["--","-+","++","++","+-"]
        forecast = [0]*2101
        predicted = {}
        offset = 447
        for g,sign in zip((13,14,14,14,14),sequence,strict=True):
            forecast = [w+z for w,z in zip(forecast,H[g,sign],strict=True)]
            for (t,j),(p,n) in parts[g,sign][1].items():
                if j<g*128 and t<=end:
                    key = t,(j+offset)%(69*128)
                    assert key not in predicted
                    predicted[key] = p,n
            offset += g*128
        def hits(delta):
            total = 0
            for (t,j),(p,n) in predicted.items():
                u,v = new[name].get((t,(j+delta)%(69*128)),(0,0))
                total += min(u,p)+min(v,n)
            return total
        found = hits(0)
        k = sum(map(sum,predicted.values()))
        y = sum(p+n for (i,j),(p,n) in new[name].items() if i<=end)
        errors = Counter()
        for (t,j),(p,n) in predicted.items():
            errors[t] += p-n
        value = wrong = 0
        for t in range(end+1):
            value += errors[t]
            wrong += value!=curves[name][t]
        keys = "predicted actual matches missing extra shifted wrong_turns"
        assert tuple(int(r[k]) for k in keys.split())==(k,y,found,k-found,y-found,hits(128),wrong)
        if end==2100 and proof:
            assert k==found==y and wrong==0
            assert forecast==[2*w for w in curves[name][:2101]]
        if details:
            d = -1 if name=="A" else 1
            misses = sum(curves[name][t]!=base[t]+d*(t>=1593) for t in range(end+1))
            print(name,end,"forecast misses",misses,"location misses",k-found,"extras",y-found)
    assert not untested


def verify(replay,details):
    csv.field_size_limit(1_000_000)
    lib.shape.check_pi()
    layout = rings()
    geometry(layout)
    curves,new = lib.trajectories("148",layout,replay,details)
    if len(curves)!=len(layout):
        assert all(not list(table(t)) for t in ("boundaries","transfers","changes"))
        print("Incomplete trajectories",list(curves))
        return
    assert all(not any(curves[f"r{g}"]) for g in range(11,19))
    base,_,_ = lib.archived("124-triples",27,"026")
    parts,proof = references(new,details)
    H = sectors(parts,base,proof,details)
    targets(parts,H,proof,base,new,curves,details)
    print("148 checked 32 sectors and ten launches",
          "with replay" if replay else "conditional on recorded trajectories","transfer",proof)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to verify.")
    verify("--replay" in sys.argv,"--details" in sys.argv)
