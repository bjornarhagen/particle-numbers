"""Certify the selected gains in study 182. Generate via python run.py 191."""
from collections import Counter
from fractions import Fraction as F

import edge
import rebound


FIRST = 1688
SINGLE = ("case q W2921 W6000 last_event last_bonds first_discrepancy mismatches "
          "H_upper protected below55 energy_match")
PAIR = ("power first returns separation pattern clock_match count minus_bonds plus_bonds "
        "narrow_width")


def initial(q,bits):
    old,cur = edge.launch(q,bits)
    return old[:2],cur[:2]


def read182():
    records = {}
    for row in rebound.table("sweep",182):
        tag = row["role"]
        if tag=="grid":
            continue
        name = "mid" if tag=="middle" else tag[0]+row["i"]
        records[name] = row
    q = F(423503255033,549755813888)
    expected = {"mid":q}
    for k in range(5,11):
        expected["m"+str(k)] = q-F(1,10**k)
        expected["p"+str(k)] = q+F(1,10**k)
    assert {a:F(z["q"]) for a,z in records.items()}==expected
    return records


def sites(cells,tick):
    return " ".join(f"{j}={pos},{neg}" for (t,j),(pos,neg) in sorted(cells.items()) if t==tick)


def evaluate(name,row,cells,trial):
    changes = Counter()
    for (t,j),(positive,negative) in cells.items():
        changes[t] += positive-negative
    values = [0]
    for t in range(1,6001):
        values.append(values[-1]+changes[t])
    assert values[-1]==int(trial["winding"])
    data = {int(s):int(w) for s,w in (pair.split("=") for pair in row["changes"].split())}
    expected = int(row["W1688"])
    misses = []
    for t in range(FIRST,6001):
        expected = data.get(t,expected)
        if values[t]!=expected:
            misses.append(t)
    last = max(t for t,j in cells)
    center,error = F(trial["energy"]),F(trial["error"])
    delta = abs(center-F(row["H"]))
    ok = 1 if delta+error<=F(1,1000) else 0 if delta-error>F(1,1000) else ""
    upper = center+error
    protected = int(trial["certified"])
    small = int(upper<F(11,20))
    result = (name,F(row["q"]),values[2921],values[-1],last,sites(cells,last),
              misses[0] if misses else "",len(misses),upper,protected,small,ok)
    return result,values


def pair(control,winding,events,successful,gains):
    p = control["power"]
    l,r = "m"+p,"p"+p
    x,y = winding[l],winding[r]
    comparison = [a==b for a,b in zip(x,y,strict=True)]
    first = next((t for t in range(FIRST,6001) if not comparison[t]),"")
    returns = sum(comparison[t] and not comparison[t-1] for t in range(FIRST+1,6001))
    sep = next((t+1 for t in range(6000,FIRST-1,-1) if comparison[t]),None)
    if sep is None or sep>6000:
        sep = pattern = count = a = b = ""
    else:
        pattern = int(set(x[sep-1:])=={-2} and set(y[sep:])=={-1})
        a,b = sites(events[l],sep),sites(events[r],sep)
        count = sum(i+j for group in (l,r) for (t,k),(i,j) in events[group].items() if t==sep)
    agreed = int((first,returns,sep,pattern)==(int(control["first"]),int(control["returns"]),
                 round(float(control["separated"])*40),int(control["pattern"])))
    labels = [l,"mid",r]
    best = min((gains[v]-gains[u] for u in labels for v in labels
                if gains[v]>gains[u] and successful[u] and successful[v]
                and (winding[u][-1],winding[v][-1])==(-2,-1)),default="")
    return int(p),first,returns,sep,pattern,agreed,count,a,b,best


def main():
    baseline = read182()
    gains = {name:F(row["q"]) for name,row in baseline.items()}
    # In this private staged execution the case data carry the gain, not a mask.
    rebound.initial = initial
    complete = rebound.generate("191",{name:(27,q) for name,q in gains.items()})
    single,comparison = [],[]
    if complete:
        curves,events,ok = {},{},{}
        for trial in rebound.table("trials"):
            name = trial["case"]
            cells = events[name] = rebound.events("",name)
            data,curves[name] = evaluate(name,baseline[name],cells,trial)
            ok[name] = data[9] and data[10]
            single.append(data)
        comparison = [pair(c,curves,events,ok,gains) for c in rebound.table("controls",182)]
    edge.save("comparison",SINGLE,single)
    edge.save("pairs",PAIR,comparison)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
