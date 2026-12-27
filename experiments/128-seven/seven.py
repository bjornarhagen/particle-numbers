"""Permanent winding and limiting shape from separated triples. Run python run.py 128."""
import csv
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import launch
import limits
import protect
import sites


HERE = Path(__file__).resolve().parent
TAPS = ("026","017","037")
PADDING = 49*128
SITES = 106*128
CONTACT = ("case tick source target reach predicted_pos predicted_neg actual_pos actual_neg "
           "shifted_pos shifted_neg time_lo time_hi space_lo space_hi "
           "time_min time_max space_min space_max")
CLASS = ("family n turns certified "+protect.PROOF+" "+
         " ".join("limit_"+v for v in limits.TEST.split()))


def initial(marks,bits):
    # Keep the same reference density as the 27-slot launch.
    blocks = launch.block(bits)
    y = [v for j in range(106) for v in blocks[int(j-49 in marks)]]
    assert len(y)==SITES
    unit = [1<<bits]*SITES
    return (unit,y),(unit,[0]*SITES)


def expanding(operator):
    tick = 0
    def step(b,u,p0,p1,p2):
        nonlocal tick
        trim = PADDING-tick-2
        tick += 1
        assert trim>0
        def center(layer):
            return tuple(v[trim:-trim] for v in layer)
        channels,cap = operator(center(b),center(u),p0,p1,p2)
        assert all(v[0]==v[-1] for v in channels)
        return tuple([v[0]]*trim+v+[v[0]]*trim for v in channels),cap
    return step


def contacts(patches):
    old,new = {},{}
    with (HERE/"events127.csv").open() as stream:
        for r in csv.DictReader(stream):
            case = r["case"]
            if r["study"]!="124" or case not in TAPS:
                continue
            j = int(r["site"])
            x = (j+1216)%3456-1216
            keys = "positive negative time_lo time_hi space_lo space_hi"
            p,n,t,u,v,w = (int(r[k]) for k in keys.split())
            old[case,int(r["tick"]),x+PADDING] = sites.Cell(p,n,(t,u),(v,w))
    for row in patches:
        case,_,tick,j,p,n = row[:6]
        if p+n:
            new[case,tick,j] = sites.locate(p,n,list(zip(row[8::2],row[9::2])))
    for key in sorted(set(old)|set(new)):
        case,t,j = key
        a,b = old.get(key,sites.EMPTY),new.get(key,sites.EMPTY)
        origin,reach = "",""
        delta,control = ("",)*4,("","")
        if key in old:
            x = j-PADDING
            origin = x%3456
            reach = min(x+3457-128*(1+int(case[-1])),3455-x)
            control = new.get((case,t,(j+128)%SITES),sites.EMPTY)[:2]
        if sum(a[:2])==sum(b[:2])==1:
            delta = (*sites.displacement(a.time,b.time),*sites.displacement(a.space,b.space))
        yield case,t,origin,j,reach,*a[:2],*b[:2],*control,*b.time,*b.space,*delta


def block(layers):
    pair = [list(zip(map(int,x.split()),map(int,y.split()))) for _,_,x,y in layers]
    for cells in pair:
        assert len(set(cells[:256]+cells[-256:]))==1
    h,d = launch.H,launch.D
    w,lower,base,err = protect.box(848,h,d,*pair)
    zero,edge,slot,pad = protect.box(8,h,d,*(v[:128] for v in pair))
    assert zero==0 and edge>=lower
    return w,lower,base+err,slot+pad,tuple(v[0] for v in pair)


def assemblies(blocks):
    for name,labels in (("seven",TAPS[:1]),("eight",TAPS)):
        if any(label not in blocks for label in labels):
            continue
        parts = [blocks[x] for x in labels]
        assert len({r[3:] for r in parts})==1
        choices = {s*r[0] for r in parts for s in (-1,1)}
        turns = sorted({abs(sum(t)) for t in product(choices,repeat=3)})
        minimum = min(p[1] for p in parts)
        start = 3*max(p[2] for p in parts)
        for n in range(318,541):
            H = start+(n-318)*parts[0][3]
            h,d = launch.H,launch.D
            for m in turns:
                decision = protect.proof(8*n,h,d,launch.GAMMA,m,H,minimum)
                ok = int(minimum>0 and any(decision[-2:]))
                state = limits.State(name,f"{n}/{m}",8*n,h,d,m,H,ok)
                yield name,n,m,ok,*decision,*limits.tests(state)


def main():
    if launch.HERE!=HERE:
        raise RuntimeError("Use python run.py 128 to stage the driver.")
    launch.L = 848
    launch.factors.cache_clear()
    launch.initial = initial
    launch.CASES = {label:tuple(map(int,label)) for label in TAPS}
    operator = launch.advance
    controls,trials,envelope,states,patches,blocks = [],[],[],[],[],{}
    for case in TAPS:
        for bits in (128,1536,2048,2560):
            launch.advance = expanding(operator)
            control,result = launch.trajectory(case,bits)
            controls.append(control)
            if result is None:
                continue
            row,steps,layers,cells = result
            blocks[case] = block(layers)
            trials.append(row)
            envelope.extend(steps)
            states.extend(layers)
            patches.extend(cells)
            print("128",case,"terminal",row[:14],flush=True)
            break
        else:
            print("128",case,"no valid enclosure",flush=True)
    launch.save("controls",launch.CONTROL,controls)
    launch.save("trials",launch.TRIAL,trials)
    launch.save("states",launch.STATE,states)
    launch.save("envelope",launch.PROFILE,envelope)
    launch.save("patches",launch.PATCH,patches)
    launch.save("contacts",CONTACT,contacts(patches))
    launch.save("classes",CLASS,([float(v) if isinstance(v,F) else v for v in row]
                                for row in assemblies(blocks)))


if __name__=="__main__":
    main()
