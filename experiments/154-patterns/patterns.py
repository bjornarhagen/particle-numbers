"""Test ordered sign patterns and their worst-case energy. Use python run.py 154."""
from collections import Counter
import csv
from fractions import Fraction as F
from itertools import accumulate, product
from math import lcm

import chains


lib = chains.lib
H,D,Z = chains.H,chains.D,chains.Z
GAPS = (13,14)
SETS = ((139,"g","+"),(148,"r","+-"),("","p","+++-"),("","b","++--"))
SECTOR = ("g word case start reflected positive negative missing extra shifted_hits wrong_ticks final2 "
          "A_units D_units X_units low_units center error")
BOUND = "g k m word winding "+chains.protect.PROOF


def layouts():
    return {prefix+str(g):(g*len(signs),tuple(i*g+j for i,c in enumerate(signs)
                for j in (0,2 if c=="+" else 4,6)))
            for g in GAPS for source,prefix,signs in SETS if not source}


def reflect(word):
    return "".join("+" if c=="-" else "-" for c in word[::-1])


def flux(piece,width):
    return Counter({(t,width-j,-s):v for (t,j,s),v in piece.items()})


def energy(layers,lo,width):
    # Same vertex terms twice, right- and left-going gradient in turn.
    right = chains.energy(layers,lo+1,width)
    flipped = {key:row[::-1] for key,row in layers.items()}
    left = chains.energy(flipped,-1-lo-width,width)
    center = (left[-2]+right[-2])/2
    units = tuple(max(r,l) for r,l in zip(right[:3],left[:3],strict=True))
    low = min(left[3],right[3])
    a,t,x = (F(v,Z) for v in units)
    e = F(1,Z)
    delta = e*(2*a+e)
    error = width*H*(2*e*(t+e)/D**2+2*e*(x+e)/H**2+(2*(1+a*a)*delta+delta*delta)/4)
    return *units,low,center,error


def assemble(g):
    width = 128*g
    records = {}
    pairs = {}
    for source,prefix,cycle in SETS:
        name = prefix+str(g)
        cells = lib.events(source,name)
        layers = {r["side"]:list(zip(map(int,r["real"].split()),map(int,r["imag"].split()),strict=True))
                  for r in lib.table("states",source) if r["case"]==name}
        for i in range(len(cycle)):
            word = "".join(cycle[j%len(cycle)] for j in range(i-1,i+3))
            lo = 447+i*width
            field = chains.crop(cells,g*len(cycle),lo,width+1)
            if len(cycle)==1:
                field.update({(t,width,s):v for (t,j,s),v in field.items() if j==0})
            values = energy(layers,lo,width)
            for flip,text in enumerate((word,reflect(word))):
                piece = flux(field,width) if flip else field
                row = name,i*g,flip,piece,values
                if text in records:
                    assert records[text][3:]==row[3:]
                else:
                    records[text] = row
                if source:
                    pairs[text[1:3]] = piece
    assert len(records)==16 and len(pairs)==4
    return records,pairs


def sectors(g):
    base = chains.history(chains.crop(lib.events(124,"026"),27,0,128*27))
    records,pairs = assemble(g)
    width = g*128
    for word,(name,start,flip,field,data) in sorted(records.items()):
        predicted = pairs[word[1:3]]
        shifted = Counter({(t,(j+128)%width,s):v for (t,j,s),v in predicted.items() if j<width})
        p = sum(v for (t,j,s),v in field.items() if s>0)
        ticks = [0]*6001
        for (t,j,s),v in field.items():
            ticks[t] += v*s*(1 if j in (0,width) else 2)
        sign = 2*(word[1:3].count("+")-1)
        curve = list(accumulate(ticks))
        misses = sum(z!=sign*(base[t]-(g==13 and t>=1593)) for t,z in enumerate(curve))
        yield (g,word,name,start,flip,p,field.total()-p,(predicted-field).total(),
               (field-predicted).total(),(field&shifted).total(),misses,curve[-1],*data)


def worst(cost):
    scale = lcm(*(v.denominator for v in cost.values()))
    weight = {k:int(v*scale) for k,v in cost.items()}
    best = {}
    for prefix in product("+-",repeat=3):
        start = "".join(prefix)
        active = {(start,0):(0,"")}
        for k in range(1,33):
            following = {}
            for (last,m),(total,word) in active.items():
                for c in "+-":
                    dest = last[1:]+c,m+(last[1]=="+")
                    candidate = total+weight[last+c],word+last[1]
                    if dest not in following or candidate>following[dest]:
                        following[dest] = candidate
            active = following
            for (last,m),pair in active.items():
                if last==start and ((k,m) not in best or pair>best[k,m]):
                    best[k,m] = pair
    for (k,m),(total,word) in sorted(best.items()):
        yield k,m,F(total,scale),word


def bounds(g,rows):
    cost = {r[1]:r[-2]+r[-1] for r in rows}
    lower = min(F(1,2),F(min(r[-3] for r in rows)-1,Z))
    for k,m,upper,word in worst(cost):
        winding = 0 if g==13 else 2*m-k
        proof = chains.protect.proof(8*g*k,H,D,F(3,50),winding,upper,lower)
        record = (float(x) if isinstance(x,F) and col not in {"H","lower","S1"} else x
                  for col,x in zip(chains.protect.PROOF.split(),proof,strict=True))
        yield g,k,m,word,winding,*record


def checked(g,rows):
    for source,prefix,cycle in SETS:
        trial, = [q for q in lib.table("trials",source) if q["case"]==prefix+str(g)]
        if int(trial["peak_cap"])>15*65536 or int(trial["safe_bits"])<80:
            return False
    return all(r[11]==2*(r[1][1:3].count("+")-1)*(g==14) for r in rows)


def main():
    csv.field_size_limit(1_000_000)
    ready = lib.generate("154",layouts())
    record,tests = [],[]
    if ready:
        for g in GAPS:
            rows = list(sectors(g))
            record.extend(rows)
            if checked(g,rows):
                tests.extend(bounds(g,rows))
    lib.launch.save("sectors",SECTOR,record)
    lib.launch.save("bounds",BOUND,tests)


if __name__=="__main__":
    main()
