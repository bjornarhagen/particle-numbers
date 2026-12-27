"""Intervene on the first unequal impulse of pair 127. Use python run.py 155."""
from collections import Counter, defaultdict

import rebound as lib


CORE = (0,16,17,19)
PLUS = (0,1,16,17,19)
MARKS = {"X":CORE+(7,8), "Y":PLUS+(9,), "XP":PLUS+(7,8), "YM":CORE+(9,),
         "C":CORE, "CP":PLUS, **{"D"+str(x):tuple(y for y in PLUS if y!=x) for x in CORE},
         "SHIFT":CORE+(2,)}
TARGET = ((1840,2937,1),(1855,2937,-1),(1868,2939,1),(2037,2979,-1),
          (2070,2984,1),(2082,2980,-1),(2136,2966,1))
EVENT = ("case tick site predicted positive negative extra distance guaranteed all_far "
         "slot1 slot7 slot8 slot9")
CHANGE = "tick "+" ".join(MARKS)+" known seven nine isolated"


def distance(j,diff):
    if not diff:
        return -1
    n = 27*128
    # Neither endpoint of any target lies in a varied slot.
    return min(min((i*128-j-1)%n,(j-i*128-127)%n) for i in diff)


def small(m,t,cap):
    return int(cap<=16*65536 and (m<0 or 2**84*1289**t<2**(2*m)*711**t))


def contacts(cells,caps):
    for name,marks in MARKS.items():
        on = 1 in marks
        source = "Y" if on else "X"
        contrast = set(marks)^set(MARKS[source])
        count = Counter()
        for (t,j),(p,n) in cells[name].items():
            count[t] += p+n
        for t,j,sign in TARGET:
            found = cells[name].get((t,j),(0,0))
            m = distance(j,contrast)
            cap = max(caps[name],caps[source])
            far = min(j-1279,4352-j-1)
            tests = [small(distance(j,[s]),t,16*65536) for s in (1,7,8,9)]
            if name.startswith("D") or name=="SHIFT":
                predicted = int(name=="D16") if t==1840 else ""
            else:
                predicted = sign if on else 0
            yield (name,t,j,predicted,*found,count[t]-sum(found),m,small(m,t,cap),
                   small(far,t,16*65536),*tests)


def changes(cells):
    delta = defaultdict(Counter)
    for name,events in cells.items():
        for (t,j),(p,n) in events.items():
            delta[t][name] += p-n
    w = Counter()
    for t in sorted({0,1688,6000,*delta}):
        if t not in (0,1688,6000) and not any(delta[t].values()):
            continue
        w.update(delta[t])
        yield (t,*(w[name] for name in MARKS),w["Y"]-w["X"],w["XP"]-w["X"],
               w["Y"]-w["YM"],w["CP"]-w["C"])


def main():
    inputs = {name:(27,tuple(sorted(marks))) for name,marks in MARKS.items() if name not in ("X","Y")}
    ready = lib.generate("155",inputs)
    if ready:
        cells = {name:lib.events("",name) for name in inputs}
        caps = {r["case"]:int(r["peak_cap"]) for r in lib.table("trials")}
        for side in ("X","Y"):
            key = "127"+side
            cells[side] = lib.events(142,key)
            caps[side], = [int(r["peak_cap"]) for r in lib.table("trials",142) if r["case"]==key]
    lib.launch.save("contacts",EVENT,contacts(cells,caps) if ready else [])
    lib.launch.save("changes",CHANGE,changes(cells) if ready else [])


if __name__=="__main__":
    main()
