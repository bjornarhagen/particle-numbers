"""Prospective stress tests for two signed winding relations. Run python run.py 130."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import csv
from itertools import combinations
import os
from pathlib import Path


HERE = Path(__file__).resolve().parent
MESHES = ("base","fine","finer","time")
MASKS = "mask role pair side marks size span D013 D025 D026 D0137 D028 D027 D0168"
TERMS = "relation size span mask weight"
RESPONSES = "setting mesh relation tick D3 D4 D5 D6 R3 R4 R5 R6"
TAPS = ((0,1,3),(0,2,5),(0,2,6),(0,1,3,7),(0,2,8),(0,2,7),(0,1,6,8))
RELATIONS = dict(U=((729,),(744,743,737)),V=((734,724,714,689),(732,726,712,690)))


def origin(m):
    return min(tuple(sorted((j-k)%27 for j in m)) for k in m)


def reverse(m):
    return origin(tuple(-i for i in m))


def span(m):
    return 28-max(b-a for a,b in zip(m,m[1:]+(27,)))


def earlier():
    path = HERE/"masks111.csv"
    if not path.is_file():
        path = HERE.parent/"111-subsets"/"masks.csv"
    with path.open() as f:
        return {int(r["mask"]):tuple(map(int,r["marks"].split()))
                for r in csv.DictReader(f) if int(r["size"])>=3}


def coefficients(masks):
    ids = {x:i for i,x in masks.items()}
    rows = []
    for name,(left,right) in RELATIONS.items():
        total = Counter()
        for i in left+right:
            for size in range(3,7):
                for t in combinations(masks[i],size):
                    x = origin(t)
                    y = reverse(x)
                    if x!=y:
                        j = min(ids[x],ids.get(y,ids[x]))
                        total[j] += (1 if i in left else -1)*(1 if masks[j]==x else -1)
        for j,c in sorted(total.items()):
            if c:
                x = masks[j]
                rows.append((name,len(x),span(x),j,c))
    return rows


def features(m):
    def count(s):
        return sum(all((i+j)%27 in m for j in s) for i in m)
    return tuple(count(s)-count(tuple(s[-1]-j for j in s)) for s in TAPS)


def controls(masks):
    def shape(x):
        return min(origin(x),reverse(x))
    used = {shape(m) for m in masks.values() if len(m)==6}
    pairs = []
    for a,b in combinations(sorted(set(range(27))-{0,2,7,8}),2):
        y = (0,*sorted((2,7,8,a,b)))
        if shape(y) in used or features(y)!=(0,0,0,0,0,1,-1):
            continue
        for z in sorted(set(range(27))-set(y)):
            x = (0,*sorted((2,7,a,b,z)))
            if shape(x) in used or shape(x)==shape(y) or features(x)!=(0,0,0,0,0,1,0):
                continue
            pairs.append((x,y))
            used.update((shape(x),shape(y)))
            break
    assert len(pairs)==15
    for i in range(12):
        yield pairs[(2*i+1)*len(pairs)//24]


def geometry():
    masks = earlier()
    terms = coefficients(masks)
    smaller = sorted({j for _,s,_,j,_ in terms if s<6})
    complete = sorted(i for i,m in masks.items() if len(m)==6)
    assert len(smaller)==65 and len(complete)==59
    rows = []
    def store(j,role,pair,side,m):
        rows.append((j,role,pair,side," ".join(map(str,m)),len(m),span(m),*features(m)))
    for j in smaller+complete:
        store(j,"deletion" if j in smaller else "full","","",masks[j])
    for i,pair in enumerate(controls(masks)):
        for z,m in enumerate(pair):
            store(747+2*i+z,"toggle",i,"XY"[z],m)
    return rows,terms


def changes(ac):
    values = list(map(int,ac.split()))
    return {t:p-n for t,p,n in zip(values[::3],values[1::3],values[2::3],strict=True) if p!=n}


def responses(setting,mesh,end,terms,signals):
    for name in RELATIONS:
        rows = defaultdict(lambda:[0,0,0,0])
        for relation,size,_,j,c in terms:
            if name==relation:
                for tick,step in signals[j].items():
                    rows[tick][size-3] += c*step
        for tick in sorted({0,end,*rows}):
            a,b,c,d = rows[tick]
            if tick in (0,end) or a or b or c or d:
                yield setting,mesh,name,tick,a,b,c,d,a,b-3*a,c-2*b+3*a,d-c+b-a


def run():
    # Import the staged version to use exactly the pulse, normalization and
    # numerical checks of 111, with its own corrected 95 chord implementation.
    import subsets
    if subsets.HERE!=HERE:
        raise RuntimeError("Stage with python run.py 130")
    rows,terms = geometry()
    masks = [subsets.Mask(j,tuple(map(int,text.split())),size,w,-1,-1,-1,0)
             for j,role,pair,side,text,size,w,*other in rows]
    kernel = subsets.chords.compile_ring().ring
    jobs_done = 0
    with ExitStack() as stack:
        def table(name,header):
            f = stack.enter_context((HERE/(name+".csv")).open("w",newline=""))
            cols = header.split()
            writer = csv.writer(f,lineterminator="\n")
            writer.writerow(cols)
            def add(row):
                assert len(row)==len(cols)
                writer.writerow(row)
            return add
        record_mask = table("masks",MASKS)
        record_term = table("terms",TERMS)
        trial = table("trials",subsets.TRIALS)
        log = table("changes","id ac bd_changes")
        response = table("responses",RESPONSES)
        for row in rows:
            record_mask(row)
        for term in terms:
            record_term(term)
        pool = stack.enter_context(ThreadPoolExecutor(
            max_workers=max(1,min(4,int(os.environ.get("WORKERS","2"))))))
        def simulate(job):
            return subsets.simulate(kernel,job)
        for s,gamma in enumerate((.05,.04,.03,.02,.066)):
            case = subsets.Case(s,2.2,gamma)
            for mesh in MESHES:
                signals = {}
                for group in ((masks[124:],) if s==4 else (masks[:65],masks[65:124])):
                    power = subsets.compare_power(case,group,mesh) if group[0].size==6 else {}
                    jobs = [(jobs_done+i,case,m,mesh,power.get(m.index)) for i,m in enumerate(group)]
                    for row,events,_ in pool.map(simulate,jobs):
                        assert jobs_done==row[0]==events[0]
                        trial(row)
                        log(events)
                        signals[row[4]] = changes(events[1])
                        jobs_done += 1
                if s!=4:
                    end = round(320/subsets.MESH[mesh][1])
                    for line in responses(s,mesh,end,terms,signals):
                        response(line)
                print("130",gamma,mesh,jobs_done,"of 2080 trajectories",flush=True)
        assert jobs_done==2080


if __name__=="__main__":
    run()
