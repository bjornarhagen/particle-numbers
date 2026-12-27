"""Transfer signed event cells between groups. Use python run.py 139."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction
from itertools import accumulate
from pathlib import Path

import launch
import limits


HERE = Path(__file__).resolve().parent
ORDERS = {"g11":(11,), "g12":(12,), "g13":(13,), "g14":(14,),
          "A":(12,14,13), "B":(12,13,14)}
TRIAL = launch.TRIAL+" "+" ".join("limit_"+k for k in limits.TEST.split())
SECTOR = "gap reference start tick site offset positive negative"
CHANGES = "case tick forecast assembled actual"
CHECKS = ("case through forecast_misses assembled_misses predicted observed matched "
          "missing extra shifted")


def initial(marks,bits):
    blocks = launch.block(bits)
    y = [v for j in range(launch.L//8) for v in blocks[int(j in marks)]]
    unit = [1<<bits]*len(y)
    return (unit,y),(unit,[0]*len(y))


def references(number):
    with (HERE/f"patches{number}.csv").open() as stream:
        for row in csv.DictReader(stream):
            assert not int(row["unresolved"])
            yield (row["case"],*(int(row[k]) for k in launch.PATCH.split()[1:6]))


def records(patches):
    events = defaultdict(Counter)
    for rows in (references(124),references(136),patches):
        for r in rows:
            label,_,tick,j,p,n = r[:6]
            if p:
                events[label][tick,j,1] += p
            if n:
                events[label][tick,j,-1] += n
    return events


def sectors(events):
    for g in range(11,19):
        src = "g11" if g==11 else str(min(g,30-g))
        start = 0 if g<=15 else 30-g
        size = 128*(11 if g==11 else 30)
        cells = events[src]
        for t,j in sorted({(t,j) for t,j,s in cells}):
            delta = (j-128*start-448)%size
            if delta<128*g:
                yield g,src,start,t,j,delta,cells[t,j,1],cells[t,j,-1]


def curve(cells):
    history = [0]*(launch.STEPS+1)
    for (i,j,s),n in cells.items():
        history[i] += n*s
    return list(accumulate(history))


def formula(spacings,u,t):
    if spacings==(11,):
        return 1 if t==launch.STEPS else ""
    return (len(spacings)*u-spacings.count(13)*(t>=1593)
            +spacings.count(12)*(-(1373<=t<1387)-(t>=1428)-(1858<=t<1878)+(1987<=t<2081)))


def compare(events):
    base = curve(events["026"])
    sector = list(sectors(events))
    changes,checks = [],[]
    for name,order in ORDERS.items():
        expected = Counter()
        for start,gap in zip(accumulate(order,initial=0),order):
            for g,src,origin,i,j,offset,p,n in sector:
                if g==gap:
                    target = (128*start+448+offset)%(128*sum(order))
                    if p:
                        expected[i,target,1] += p
                    if n:
                        expected[i,target,-1] += n
        actual = events[name]
        predicted = [formula(order,u,t) for t,u in enumerate(base)]
        values = list(zip(predicted,curve(expected),curve(actual),strict=True))
        for i,triple in enumerate(values):
            if i in (0,2100,6000) or values[i-1]!=triple:
                changes.append((name,i,*triple))
        if name=="g11":
            continue
        for end in (2100,6000):
            def subset(cells,shift=0):
                return Counter({(t,(j+shift)%(128*sum(order)),s):count
                                for (t,j,s),count in cells.items() if t<=end})
            x,y,z = subset(expected),subset(actual),subset(expected,128)
            misses = [sum(v[k]!=v[2] for v in values[:end+1]) for k in (0,1)]
            checks.append((name,end,*misses,x.total(),y.total(),(x&y).total(),
                           (x-y).total(),(y-x).total(),(z&y).total()))
    return sector,changes,checks


def main():
    if launch.HERE!=HERE:
        raise RuntimeError("Use python run.py 139 to stage the driver.")
    launch.initial = initial
    launch.CASES = {label:tuple(j+k for j in accumulate(seq[:-1],initial=0) for k in (0,2,6))
                    for label,seq in ORDERS.items()}
    trials,controls,envelopes,states,patches = [],[],[],[],[]
    for name,seq in ORDERS.items():
        launch.L = 8*sum(seq)
        launch.factors.cache_clear()
        for bits in (128,1536,2048,2560):
            control,result = launch.trajectory(name,bits)
            controls.append(control)
            if result is None:
                continue
            row,profile,layers,cells = result
            winding,energy,error,ok = row[10:14]
            state = limits.State("139",name,launch.L,launch.H,launch.D,winding,energy+error,ok)
            tests = [float(v) if isinstance(v,Fraction) else v for v in limits.tests(state)]
            trials.append((*row,*tests))
            envelopes.extend(profile)
            states.extend(layers)
            patches.extend(cells)
            print("139",name,"through certification",row[:14],flush=True)
            break
        else:
            print("139",name,"no enclosure",flush=True)
    launch.save("trials",TRIAL,trials)
    launch.save("controls",launch.CONTROL,controls)
    launch.save("states",launch.STATE,states)
    launch.save("envelope",launch.PROFILE,envelopes)
    launch.save("patches",launch.PATCH,patches)
    complete = len(trials)==len(ORDERS) and all(row[8]==0 for row in trials)
    parts,changes,checks = compare(records(patches)) if complete else ([],[],[])
    launch.save("sectors",SECTOR,parts)
    launch.save("changes",CHANGES,changes)
    launch.save("checks",CHECKS,checks)


if __name__=="__main__":
    main()
