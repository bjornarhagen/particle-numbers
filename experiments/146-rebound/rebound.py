"""Predict the two isolated triples from the eleven-slot ring. Use python run.py 146."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction
from pathlib import Path

import launch
import limits


HERE = Path(__file__).resolve().parent
TRIAL = launch.TRIAL+" "+" ".join("limit_"+k for k in limits.TEST.split())
CONTACTS = ("tick source positive negative target actual_pos actual_neg shifted_pos shifted_neg "
            "extra distance guaranteed")
CHANGES = "tick W11 W026 W027 W049 baseline primary both opposite"


def initial(marks,bits):
    blocks = launch.block(bits)
    y = [v for j in range(launch.L//8) for v in blocks[int(j in marks)]]
    unit = [1<<bits]*len(y)
    return (unit,y),(unit,[0]*len(y))


def generate(study,rings):
    """Use the same 119 pulse on variable-length rings, keeping density 2/9."""
    if launch.HERE!=HERE:
        raise RuntimeError(f"Stage with python run.py {study}.")
    launch.initial = initial
    launch.CASES = {label:marks for label,(n,marks) in rings.items()}
    trials,controls,envelopes,states,patches = [],[],[],[],[]
    for name,(n,marks) in rings.items():
        launch.L = 8*n
        launch.factors.cache_clear()
        for bits in (128,1536,2048,2560):
            control,result = launch.trajectory(name,bits)
            controls.append(control)
            if result is None:
                continue
            row,profile,layers,cells = result
            winding,energy,error,ok = row[10:14]
            state = limits.State(study,name,launch.L,launch.H,launch.D,winding,energy+error,ok)
            tests = [float(v) if isinstance(v,Fraction) else v for v in limits.tests(state)]
            trials.append((*row,*tests))
            envelopes.extend(profile)
            states.extend(layers)
            patches.extend(cells)
            print(study,name,"through certification",row[:14],flush=True)
            break
        else:
            print(study,name,"no enclosure",flush=True)
    launch.save("trials",TRIAL,trials)
    launch.save("controls",launch.CONTROL,controls)
    launch.save("states",launch.STATE,states)
    launch.save("envelope",launch.PROFILE,envelopes)
    launch.save("patches",launch.PATCH,patches)
    complete = len(trials)==len(rings) and all(row[8]==0 for row in trials)
    return complete


def table(name,number=""):
    with (HERE/(name+str(number)+".csv")).open() as stream:
        yield from csv.DictReader(stream)


def events(study,case):
    return {(int(row["tick"]),int(row["site"])):(int(row["positive"]),int(row["negative"]))
            for row in table("patches",study)
            if row["case"]==case and (int(row["positive"]) or int(row["negative"]))}


def contacts(cells,caps):
    count = Counter()
    for (i,j),(p,n) in cells["027"].items():
        count[i] += p+n
    for (i,j),(p,n) in sorted(cells["g11"].items()):
        if i not in {1218,1225,1231,1235,1252,1254,1416,1426}:
            continue
        k = 1790-j
        target = cells["027"].get((i,k),(0,0))
        shifted = cells["027"].get((i,k+128),(0,0))
        m = min(j-383,2175-j)
        ok = max(caps)<=16*65536 and 1289**i*2**84 < 711**i*2**(2*m)
        yield i,j,p,n,k,*target,*shifted,count[i]-sum(target),m,int(ok)


def changes(cells):
    net = defaultdict(Counter)
    for name,events0 in cells.items():
        for (i,j),(p,n) in events0.items():
            net[i][name] += p-n
    now = Counter()
    for i in sorted({0,*net,6000}):
        if i and i<6000 and not any(net[i].values()):
            continue
        now.update(net[i])
        a,b,c = now["026"],now["027"],now["049"]
        yield i,now["g11"],a,b,c,a,a-b,a-b+c,a+b


def main():
    ready = generate("146",{"027":(27,(0,2,7)),"049":(27,(0,4,9))})
    if ready:
        cells = {name:events(number,name) for number,name in
                 (("","027"),("","049"),(124,"026"),(139,"g11"))}
        caps = [int(r["peak_cap"]) for num in ("",139) for r in table("trials",num)
                if r["case"] in ("027","g11")]
    launch.save("contacts",CONTACTS,contacts(cells,caps) if ready else [])
    launch.save("changes",CHANGES,changes(cells) if ready else [])


if __name__=="__main__":
    main()
