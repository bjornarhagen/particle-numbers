"""Sweep the distance between two 026 groups. Run python run.py 136."""
from collections import Counter
import csv
from fractions import Fraction
from pathlib import Path

import launch
import limits
import sites


HERE = Path(__file__).resolve().parent
GROUP = (0,2,6)
PAIRS = {str(g):GROUP+tuple(g+j for j in GROUP) for g in range(12,16)}
CASES = {"029": (0,2,9), **PAIRS}
TRIAL = launch.TRIAL+" "+" ".join("limit_"+k for k in limits.TEST.split())
CHANGES = "tick W026 W028 W029 W12 W13 W14 W15 base pred12 pred13 observed13 pred14 pred15"
CONTACT = ("gap source tick bond offset sign target reach weighted predicted_pos predicted_neg "
           "actual_pos actual_neg shifted_pos shifted_neg "
           "source_t0 source_t1 source_x0 source_x1 target_t0 target_t1 target_x0 target_x1 "
           "time_min time_max space_min space_max")


def initial(marks,bits):
    blocks = launch.block(bits)
    y = [v for j in range(launch.L//8) for v in blocks[int(j in marks)]]
    unit = [1<<bits]*len(y)
    return (unit,y),(unit,[0]*len(y))


def events(patches):
    def cells():
        with (HERE/"patches124.csv").open() as stream:
            for row in csv.DictReader(stream):
                name = row["case"]
                if name in ("026","028"):
                    assert not int(row["unresolved"])
                    yield name,*(int(row[k]) for k in launch.PATCH.split()[1:])
        yield from patches
    found,net = {},Counter()
    for row in cells():
        name,_,i,j,p,n = row[:6]
        if p+n:
            key = name,i,j
            assert key not in found
            found[key] = sites.locate(p,n,list(zip(row[8::2],row[9::2])))
            net[name,i] += p-n
    return found,net


def changes(net):
    turns = Counter()
    no = ("026","028","029",*PAIRS)
    for i in sorted({0,1373,1387,1428,1593,6000}|{t for (_,t),v in net.items() if v}):
        turns.update({name:net[name,i] for name in no})
        base = 2*turns["026"]
        yield (i,*(turns[name] for name in no),base,
               base-int(1373<=i<1387 or i>=1428),base-int(i>=1593),
               base-turns["029"],base,base)


def reach(source,target,j,offset,sign):
    # Slot k on the extended target line corresponds to (k-offset)*sign
    # on the source line. Both extensions repeat in 270 slots.
    def differs(k):
        a = (k-offset)*sign%27 in source
        b = k%30 in target
        return a!=b
    first = j//128
    return min(max(0,k*128-j-1,j-(k*128+127))
               for k in range(first-270,first+272) if differs(k))


def contacts(found,net,trials):
    caps = {r[0]:int(r[3]) for r in trials}
    with (HERE/"trials124.csv").open() as stream:
        for row in csv.DictReader(stream):
            if row["case"] in ("026","028"):
                caps[row["case"]] = int(row["peak_cap"])
    for label,mask in PAIRS.items():
        g = int(label)
        tests = [("026",0,1),("026",g,1)]
        if g in (12,13):
            tests.append(("028" if g==12 else "029",g+2,-1))
        for name,offset,sign in tests:
            for (src,i,j),cell in sorted(found.items()):
                if src!=name or not net[src,i]:
                    continue
                x = (j+8*128)%(27*128)-8*128
                mapped = 128*offset+(x if sign>0 else 126-x)
                site = mapped%(30*128)
                bound = reach(tuple(map(int,src)),mask,mapped,offset,sign)
                a = sites.transform(cell,sign)
                b = found.get((label,i,site),sites.EMPTY)
                control = found.get((label,i,(site+128)%(30*128)),sites.EMPTY)
                limits0 = ("",)*4
                if sum(a[:2])==sum(b[:2])==1:
                    limits0 = (*sites.displacement(a.time,b.time),*sites.displacement(a.space,b.space))
                valid = max(caps[src],caps[label])<=16*65536
                weighted = valid and 2**160*37**i<=3**(2*bound)*13**i
                yield (g,src,i,j,offset,sign,site,bound,int(weighted),*a[:2],*b[:2],*control[:2],
                       *cell.time,*cell.space,*b.time,*b.space,*limits0)


def main():
    if launch.HERE!=HERE:
        raise RuntimeError("Use python run.py 136 to stage the driver.")
    launch.initial = initial
    launch.CASES = CASES
    trials,controls,envelopes,states,patches = [],[],[],[],[]
    for name in CASES:
        launch.L = 216 if name=="029" else 240
        launch.factors.cache_clear()
        for bits in (128,1536,2048,2560):
            control,result = launch.trajectory(name,bits)
            controls.append(control)
            if result is None:
                continue
            row,profile,layers,cells = result
            winding,energy,error,ok = row[10:14]
            state = limits.State("136",name,launch.L,launch.H,launch.D,winding,energy+error,ok)
            tests = [float(v) if isinstance(v,Fraction) else v for v in limits.tests(state)]
            trials.append((*row,*tests))
            envelopes.extend(profile)
            states.extend(layers)
            patches.extend(cells)
            print("136",name,"through certification",row[:14],flush=True)
            break
        else:
            print("136",name,"no enclosure",flush=True)
    launch.save("trials",TRIAL,trials)
    launch.save("controls",launch.CONTROL,controls)
    launch.save("states",launch.STATE,states)
    launch.save("envelope",launch.PROFILE,envelopes)
    launch.save("patches",launch.PATCH,patches)
    complete = len(trials)==len(CASES) and all(row[8]==0 for row in trials)
    found,net = events(patches) if complete else ({},Counter())
    launch.save("changes",CHANGES,changes(net) if complete else [])
    launch.save("contacts",CONTACT,contacts(found,net,trials) if complete else [])


if __name__=="__main__":
    main()
