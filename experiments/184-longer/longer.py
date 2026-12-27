"""Ordered signs at larger gaps. Regenerate with python run.py 184."""
from collections import Counter
import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import accumulate

import patterns as signs


lib, chains = signs.lib, signs.chains
CONTACT = ("g word clock isolated boundary isolated_missing isolated_unsafe least_clearance "
           "extra unpaired unsafe contaminated extra_clearance")


def cycles(g):
    return ((139 if g<15 else "", "g", "+"),
            (148, "r", "+-"),
            (154 if g<15 else "", "p", "+++-"),
            (154 if g<15 else "", "b", "++--"))


def layouts():
    return {name+str(g):(g*len(word),tuple(i*g+j for i,sign in enumerate(word)
                                     for j in (0,2 if sign=="+" else 4,6)))
            for g in range(15,19) for study,name,word in cycles(g) if not study}


def layers(n, label):
    return {r["side"]:list(zip(map(int,r["real"].split()),map(int,r["imag"].split()),strict=True))
            for r in lib.table("states",n) if r["case"]==label}


def check_single(g, cells, states, trial):
    expected = {}
    for r in lib.table("sectors",139):
        t = int(r["tick"])
        if int(r["gap"])==g and t<=2100:
            j = (448+int(r["offset"]))%(128*g)
            expected[t,j] = int(r["positive"]),int(r["negative"])
    assert {k:v for k,v in cells.items() if k[0]<=2100}==expected
    if g==15:
        doubled = {(t,j+offset):v for (t,j),v in cells.items() for offset in (0,15*128)}
        assert doubled==lib.events(136,"15")
        assert {k:v+v for k,v in states.items()}==layers(136,"15")
        pair, = [r for r in lib.table("trials",136) if r["case"]=="15"]
        assert F(pair["energy"])==2*F(trial["energy"])


def references(g):
    width = 128*g
    records, pairs = {},{}
    for study,prefix,cycle in cycles(g):
        case = prefix+str(g)
        trial, = [r for r in lib.table("trials",study) if r["case"]==case]
        assert int(trial["peak_cap"])<=15*65536 and int(trial["safe_bits"])>=80
        cells = lib.events(study,case)
        states = layers(study,case)
        if not study and len(cycle)==1:
            check_single(g,cells,states,trial)
        for i in range(len(cycle)):
            text = "".join(cycle[k%len(cycle)] for k in range(i-1,i+3))
            start = i*width+447
            box = chains.crop(cells,g*len(cycle),start,width+1)
            if len(cycle)==1:
                box.update({(t,width,s):v for (t,j,s),v in box.items() if j==0})
            cost = signs.energy(states,start,width)
            for flip,word in enumerate((text, signs.reflect(text))):
                part = signs.flux(box,width) if flip else box
                value = case,i*g,flip,part,cost
                assert records.setdefault(word,value)[3:]==value[3:]
                if len(cycle)<=2:
                    pairs[word[1:3]] = part
    assert len(records)==16 and len(pairs)==4
    return records,pairs


@lru_cache(None)
def required(t):
    # Smallest whole clearance with 1289^t < 711^t * 2^(2d-84).
    x, y = 1289**t, 711**t
    d = 42+(x.bit_length()-y.bit_length())//2
    return d+int((y << (2*d-84))<=x)


def clock(g):
    lo,hi = 0,6000
    while hi-lo>1:
        m = (lo+hi)//2
        if required(m)<=64*(g-5):
            lo = m
        else:
            hi = m
    return lo


def contact(g,word,part,isolated):
    width = 128*g
    expected = Counter()
    for i,c in enumerate(word[1:3]):
        for (t,j,z),v in isolated.items():
            r = (j-447+1728)%3456-1728
            if c=="-":
                r,z = -r,-z
            assert abs(r)<width//2
            r += i*width
            if 0<=r<=width:
                expected[t,r,z] += v
    extra = part-expected
    boundary = missing = unsafe = polluted = 0
    first, second = [], []
    for (t,j,z),v in expected.items():
        margin = width-448-min(j,width-j)-required(t)
        first.append(margin)
        if j in (0,width):
            boundary += v
        if margin<0:
            unsafe += v
        else:
            assert part[t,j,z]==v
        missing += max(0,v-part[t,j,z])
    unpaired = weak = 0
    for (t,j,z),v in extra.items():
        assert width-448-min(j,width-j)<required(t)
        margin = min(j,width-j)-192-required(t)
        second.append(margin)
        if margin<0:
            weak += v
        else:
            assert part[t,j,z]==part[t,width-j,-z]
        polluted += v*int(any(expected[t,width-j,d] for d in (-1,1)))
        unpaired += max(0,v-extra[t,width-j,-z])
    return (g,word,clock(g),expected.total(),boundary,missing,unsafe,min(first),
            extra.total(),unpaired,weak,polluted,min(second,default=""))


def evaluate(g,word,row,predicted,curve):
    case,i,flip,actual,metrics = row
    width = 128*g
    shifted = Counter({(t,(j+128)%width,s):v for (t,j,s),v in predicted.items() if j<width})
    positive = 0
    diff = [0]*6001
    for (t,j,s),v in actual.items():
        positive += v*(s==1)
        diff[t] += s*v*(1 if j in (0,width) else 2)
    sign = 2*(word[1:3].count("+")-1)
    misses = sum(x!=sign*(curve[t]-(g==13 and t>=1593)) for t,x in enumerate(accumulate(diff)))
    return (g,word,case,i,flip,positive,actual.total()-positive,(predicted-actual).total(),
            (actual-predicted).total(),(actual&shifted).total(),misses,sum(diff),*metrics)


def main():
    csv.field_size_limit(1_000_000)
    complete = lib.generate("184",layouts())
    sectors,contacts,bounds = [],[],[]
    if complete:
        template, = [r for r in lib.table("trials",124) if r["case"]=="026"]
        assert int(template["peak_cap"])<=16*65536 and int(template["safe_bits"])>=80
        isolated = chains.crop(lib.events(124,"026"),27,0,3456)
        curve = chains.history(isolated)
        for g in range(13,19):
            records,pairs = references(g)
            rows = []
            for word,row in sorted(records.items()):
                rows.append(evaluate(g,word,row,pairs[word[1:3]],curve))
                contacts.append(contact(g,word,row[3],isolated))
            if g<15:
                previous = [list(r.values()) for r in lib.table("sectors",154) if int(r["g"])==g]
                assert [list(map(str,r)) for r in rows]==previous
            else:
                sectors.extend(rows)
                if all(row[11]==2*(row[1][1:3].count("+")-1) for row in rows):
                    bounds.extend(signs.bounds(g,rows))
    lib.launch.save("sectors",signs.SECTOR,sectors)
    lib.launch.save("contacts",CONTACT,contacts)
    lib.launch.save("bounds",signs.BOUND,bounds)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
