"""Check the single-edit attribution. Use --replay for launch reconstruction."""
import csv
import importlib.util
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
MARKS = {"X":{0,7,8,16,17,19}, "Y":{0,1,9,16,17,19},
         "XP":{0,1,7,8,16,17,19}, "YM":{0,9,16,17,19},
         "C":{0,16,17,19}, "CP":{0,1,16,17,19},
         "D0":{1,16,17,19}, "D16":{0,1,17,19},
         "D17":{0,1,16,19}, "D19":{0,1,16,17},
         "SHIFT":{0,2,16,17,19}}
MAIN = {"XP","YM","C","CP"}


def nearest(j,slots):
    if not slots:
        return -1
    for dist in range(27*128):
        if any((i//128)%27 in slots for i in (j-dist,j+1+dist)):
            return dist
    raise AssertionError(slots)


def audit_cells(fields,caps,details):
    reference = {key:pair for key,pair in fields["Y"].items() if key[0]>1688}
    assert len(reference)==7 and all(t<=1688 for t,j in fields["X"])
    ticks = (1840,1855,1868,2037,2070,2082,2136)
    sites = (2937,2937,2939,2979,2984,2980,2966)
    assert reference=={(t,j):(1-i%2,i%2) for i,(t,j) in enumerate(zip(ticks,sites,strict=True))}
    rows = list(table("contacts"))
    contacts = {(q["case"],int(q["tick"])):q for q in rows}
    assert len(rows)==len(contacts)==len(MARKS)*len(reference)
    lib.transfer_bound()
    limit = 16*65536
    for name,marks in MARKS.items():
        truth = "Y" if 1 in marks else "X"
        hits = flags = extra = 0
        for (t,j),event in sorted(reference.items()):
            row = contacts[name,t]
            assert int(row["site"])==j
            got = fields[name].get((t,j),(0,0))
            more = sum(a+b for (u,k),(a,b) in fields[name].items() if u==t and k!=j)
            assert tuple(int(row[k]) for k in ("positive","negative","extra"))==(*got,more)
            if name in MAIN or name in ("X","Y"):
                want = (event[0]-event[1])*(1 in marks)
            else:
                want = int(name=="D16") if t==1840 else ""
            assert row["predicted"]==str(want)
            m = nearest(j,marks^MARKS[truth])
            cap = max(caps[name],caps[truth])
            good = cap<=limit and (m==-1 or lib.allowed(m,t,cap))
            assert (int(row["distance"]),int(row["guaranteed"]))==(m,int(good))
            if good:
                assert got==fields[truth].get((t,j),(0,0))
            for i in MARKS["X"]^MARKS["Y"]:
                safe = lib.allowed(nearest(j,{i}),t,limit)
                assert int(row["slot"+str(i)])==int(safe)
            far = nearest(j,{7,8,9})
            assert far==min(j-1279,4351-j)
            assert int(row["all_far"])==int(lib.allowed(far,t,limit))
            hits += got==event
            flags += int(good)
            extra += more
        if details:
            print(name,"first",fields[name].get((1840,2937),(0,0)),"Y hits",hits,
                  "bounds",flags,"extras",extra)


def compare(curves,details):
    rows = iter(table("changes"))
    backgrounds = {"known":("Y","X"), "seven":("XP","X"), "nine":("Y","YM"), "isolated":("CP","C")}
    previous = None
    series = {tag:[a-b for a,b in zip(curves[x],curves[y],strict=True)]
              for tag,(x,y) in backgrounds.items()}
    for t in range(6001):
        values = {k:w[t] for k,w in curves.items()}
        if values!=previous or t in (1688,6000):
            row = next(rows)
            assert int(row["tick"])==t
            assert all(int(row[name])==val for name,val in values.items())
            assert all(int(row[key])==curve[t] for key,curve in series.items())
            previous = values
    assert next(rows,None) is None
    base = series["known"]
    assert all(x==0 for x in base[:1840]) and base[1840]==base[-1]==1
    if details:
        for tag,curve in series.items():
            late = sum(curve[i]-curve[1688]!=base[i] for i in range(1689,6001))
            print(tag,"relative late misses",late,"all raw misses",
                  sum(x!=y for x,y in zip(curve,base,strict=True)),"end",curve[-1])


def verify(replay,details):
    csv.field_size_limit(1_000_000)
    lib.shape.check_pi()
    layout = {name:(27,tuple(sorted(taps))) for name,taps in MARKS.items() if name not in ("X","Y")}
    curves,fields = lib.trajectories("155",layout,replay,details)
    if len(fields)!=len(layout):
        assert not list(table("contacts")) and not list(table("changes"))
        print("155 incomplete launches")
        return
    caps = {r["case"]:int(r["peak_cap"]) for r in table("trials")}
    for s in ("X","Y"):
        curves[s],fields[s],caps[s] = lib.archived("142-hidden",27,"127"+s)
    audit_cells(fields,caps,details)
    compare(curves,details)
    print("155 verified seven targets and nine interventions",
          "with replays" if replay else "conditional on recorded trajectories")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to verify.")
    verify("--replay" in sys.argv,"--details" in sys.argv)
