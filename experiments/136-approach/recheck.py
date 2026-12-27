"""Optional post-scoring audit. Run from the repository, with -B. No files written.

The spacing-12 targets and study 111's 0,4,10 timings were known when
this comparison was chosen. The original score remains unchanged.
"""
from collections import Counter, defaultdict
import csv
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE)] + [str(HERE.parent/name) for name in (
    "119-launch","127-sites","115-protect","106-barriers","95-chords",
    "89-homometry","72-slips")]
import check as audit
import launch
import sites


wave = audit.wave
CASE = "0410"


def table(header,values):
    return dict(zip(header.split(),map(str,values),strict=True))


def trajectory(replay):
    launch.CASES = {CASE:(0,4,10)}
    wave.MASKS = {CASE:1+16+1024}
    wave.N,wave.L = 3456,216
    wave.coeff.cache_clear()
    assert launch.L==216 and launch.STEPS==wave.END==6000
    for bits in (1536,2048,2560):
        raw,records = launch.trajectory(CASE,bits)
        control = table(launch.CONTROL,raw)
        if records is None:
            print("0410 insufficient precision",bits,raw[:5])
            if replay:
                wave.replay(CASE,control)
            continue
        summary,steps,layers,patches = records
        break
    else:
        raise ArithmeticError("0410 inconclusive")
    row = table(launch.TRIAL,summary)
    trace = [table(launch.PROFILE,v) for v in steps]
    cells = [table(launch.PATCH,v) for v in patches]
    assert row["case"]==CASE and int(row["ticks"])==len(trace)==int(control["tick"])==6000
    caps = [int(v["cap"]) for v in trace]
    assert max(caps)==int(row["peak_cap"])
    assert wave.budget(bits,caps,trace)==(6000,int(row["safe_bits"]))
    assert row["safe_bits"]==control["safe_bits"] and int(row["safe_bits"])>=80
    wave.start(CASE,bits,control)
    states = {side:list(zip(map(int,x.split()),map(int,y.split()),strict=True))
              for _,side,x,y in layers}
    assert all(len(items)==3456 for items in states.values())
    wave.terminal(row,states,control)
    by_tick,history = wave.count_events(cells,row,False)
    if replay:
        wave.replay(CASE,control,trace,by_tick,states)
    print("0410 at 150", {k:row[k] for k in
          ("bits","safe_bits","positive","negative","unresolved","last_tick","winding","certified")})
    return history,cells


def widths():
    # Recover all observed integer-tick histories from the saved changes.
    rows = {int(v["tick"]):v for v in wave.data("changes")}
    assert len(rows)==len(list(wave.data("changes"))) and 0 in rows and 6000 in rows
    traces = {}
    for i in range(6001):
        if i in rows:
            w = rows[i]
            assert int(w["W14"])==int(w["W15"])==2*int(w["W026"])
            assert int(w["pred12"])==int(w["W14"])-int(w["W028"])
        traces[i] = [int(w["W"+str(g)]) for g in range(12,16)]
    def first(test):
        return next(t for t,w in traces.items() if test(*w))
    assert first(lambda a,b,c,d:any((a,b,c,d)))==967
    assert first(lambda a,b,c,d:a!=b)==1373
    assert first(lambda a,b,c,d:b!=c)==1593

    def deck(g,k):
        S = audit.CASES[str(g)]
        return Counter(tuple(int((j+s)%30 in S) for s in range(k)) for j in range(30))
    for g in range(12,16):
        H = deck(g,6)
        assert all(H[w[::-1]]==n for w,n in H.items())
    for g,k in ((12,8),(13,9)):
        H = deck(g,k)
        H.subtract(deck(g+1,k))
        assert all(H[w[::-1]]==n for w,n in H.items())
    audit.geometry()
    for g in range(12,16):
        H = deck(g,10)
        def triple(i):
            return sum(n*w[0]*(w[2]-w[i-2])*w[i] for w,n in H.items())
        a,b,c = [triple(i) for i in (6,8,9)]
        p,q = [sum(n*w[0]*w[i] for w,n in H.items()) for i in (6,7)]
        for u,v,z,t in traces.values():
            assert z%2==0 and t==z
            assert (u,v,z,t)[g-12]==a*(z//2)+b*(z-u)+c*(z-v)
            assert (u,v,z,t)[g-12]==(a//2)*(z-(p-2)*(z-u)-q*(z-v))
    print("checked widths on the eight rings from 0, 967, 1373, 1593")
    return traces


def locations(cells):
    result = defaultdict(list)
    for row in cells:
        p,n = int(row["positive"]),int(row["negative"])
        if p+n:
            corners = [(int(row[k+"x"]),int(row[k+"y"])) for k in "abcd"]
            z = sites.locate(p,n,corners)
            if p+n==1:
                a,b,c,d = corners
                audit.axis(a,b,d,c,*z.time)
                audit.axis(a,d,b,c,*z.space)
            result[int(row["tick"])].append((int(row["site"]),z))
    return result


def verify(replay,details):
    csv.field_size_limit(1_000_000)
    traces = widths()
    wave.N = 3840
    full = [r for r in wave.data("patches") if r["case"]=="12"]
    summary, = (r for r in wave.data("trials") if r["case"]=="12")
    _,actual = wave.count_events(full,summary,False)
    assert all(actual[i]==traces[i][0] for i in range(6001))
    forecast = []
    rows = {int(v["tick"]):v for v in wave.data("changes")}
    for i in range(6001):
        if i in rows:
            base = int(rows[i]["pred12"])
        forecast.append(base)
    residual = [a-b for a,b in zip(actual,forecast,strict=True)]
    desired = [(t,residual[t]-residual[t-1]) for t in range(1,6001)
               if residual[t]!=residual[t-1]]
    assert desired==[(1858,-1),(1878,1),(1987,1),(2081,-1)] and sum(bool(x) for x in residual)==114
    history,patches = trajectory(replay)
    observed = [(t,history[t]-history[t-1]) for t in range(1,6001)
                if history[t]!=history[t-1]]
    misses = [t for t in range(6001) if residual[t]!=history[t]]
    print("0410 changes",observed,"previous misses",114,"remaining",len(misses))
    source,target = locations(patches),locations(full)
    close = matched = 0
    # Only the four retrospectively selected ticks. Source slots 0,4,10
    # shift by +2 to give 2,6,12. Fractions in units of 2^-36.
    for t,sign in desired:
        if len(source[t])!=1 or len(target[t])!=1:
            print("0410 cells",t,source[t],target[t])
            continue
        x,a = source[t][0]
        y,b = target[t][0]
        translated = ((x+1024)%3456-1024+256)%3840
        same = a.positive-a.negative==b.positive-b.negative==sign and sum(a[:2])==sum(b[:2])==1
        offset = (y-translated+1920)%3840-1920
        mapped = tuple(v+offset*sites.GRID for v in b.space)
        delta = sites.displacement(a.time,b.time)+sites.displacement(a.space,mapped)
        matched += int(same and not offset)
        close += int(same and max(delta)<2**16)
        if details:
            print("0410",t,"translated/actual",translated,y,"single signs",same,
                  "time and space displacement bounds in 2^-36 units",delta)
    print("0410 retrospective comparisons",len(desired),"matched cells",matched,"subcell",close,
          "with independent replay" if replay else "without independent replay")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to verify.")
    verify("--replay" in sys.argv,"--details" in sys.argv)
