"""First-reach interactions of elementary cellular automata on the 104 probes."""

import csv
from functools import cache
from pathlib import Path


HERE = Path(__file__).resolve().parent
MOVING = (30,62,73,82,97,98,106,114,121,158,166,210,234,242)
STATIC = (6,14,113,134,142)
AFFINE = (90,105,150,165)
ACTIVE = (22,122,181,182,218,250)
LONG = (22,26,90,122,146,150,151,160,161,164,181,182,218,250)
WIDTHS = (*range(3,130,2),137,255,257,511,513,1023,1025,2047,2049,4095,4097)


def f(rule,a,b,c):
    return (rule >> (4*a+2*b+c)) & 1


def dual(rule):
    return sum((1-f(rule,1-c,1-b,1-a)) << (4*a+2*b+c)
               for a in (0,1) for b in (0,1) for c in (0,1))


def gate(rule,m):
    return f(rule,1,m,1)-f(rule,1,m,0)-f(rule,0,m,1)+f(rule,0,m,0)


def classify():
    for rule in range(256):
        h0,h1 = gate(rule,0),gate(rule,1)
        left = right = 0
        row = [int(i%2==0 and i<0) for i in range(-9,10)]
        for t in range(1,4):
            if not left and f(rule,0,*row[1:3]) == f(rule,1,*row[1:3]):
                left = t
            if not right and f(rule,*row[-3:-1],0) == f(rule,*row[-3:-1],1):
                right = t
            row = [f(rule,*triple) for triple in zip(row,row[1:],row[2:])]
        if not (h0 or h1):
            kind = "gate"
        elif left or right:
            kind = "path"
        elif rule in MOVING:
            kind = "strip"
        elif rule in STATIC:
            kind = "fixed"
        elif rule in AFFINE:
            kind = "affine"
        else:
            assert rule in ACTIVE
            kind = "active"
        yield rule,dual(rule),h0,h1,left,right,kind


def evolve_strip(rule,sites,reverse):
    extended = sites[:2] + sites
    pairs = zip(extended,extended[1:],extended[2:])
    return tuple(f(rule,c,b,a) if reverse else f(rule,a,b,c) for a,b,c in pairs)


def digits(bits):
    return "".join(str(x) for x in bits)


def cycles():
    for rule in MOVING:
        for j in (0,1):
            def initial(x):
                return int(x%2==0 and x<=2*j-2)
            a = tuple(initial(i) for i in range(-2,8))
            b = tuple(initial(-i) for i in range(-2,8))
            seen = {}
            while (a,b) not in seen:
                t = seen[a,b] = len(seen)
                left = [int(f(rule,0,u,v)==f(rule,1,u,v)) for u,v in zip(a[2::2],a[3::2])]
                right = [int(f(rule,v,u,0)==f(rule,v,u,1)) for u,v in zip(b[2::2],b[3::2])]
                new = evolve_strip(rule,a,False),evolve_strip(rule,b,True)
                yield rule,j,t,digits(a),digits(b),seen.get(new,t+1),digits(left),digits(right)
                a,b = new


@cache
def polynomial(rule):
    """Boolean multilinear coefficients, using addition modulo two."""
    a = [(rule >> i)&1 for i in range(8)]
    for bit in (1,2,4):
        for i in range(8):
            if i&bit:
                a[i] ^= a[i^bit]
    return tuple(i for i,value in enumerate(a) if value)


@cache
def word(p,force):
    # Within each byte, bit a+2*b+4*c follows one of the eight actual words.
    sites = bytearray(2*p+1)
    sites[0],sites[-1] = 0xaa,0xf0
    sites[1:p:2] = bytes([255])*(p//2)
    sites[2:2*p:2] = bytes([0xcc])*(p-1)
    if force:
        sites[p] = 255
    return int.from_bytes(sites,"little")


def outputs(p,rule,force=False):
    row = word(p,force)
    terms = polynomial(rule)
    # Only the low 2*(p-t)+1 bytes are used after t contractions.
    for _ in range(p):
        a,b,c = row,row>>8,row>>16
        basis = (-1,c,b,b&c,a,a&c,a&b,a&b&c)
        row = 0
        for i in terms:
            row ^= basis[i]
    return row & 255


def interactions(bits):
    u = [(bits>>j)&1 for j in range(8)]
    return u[5]-u[1]-u[4]+u[0],u[7]-u[3]-u[6]+u[2]


def predict(p,rule):
    if p<9:
        return ""
    plus = ((p+1)&p)==0
    minus = ((p-1)&(p-2))==0
    if rule in (160,250):
        return 1
    if rule in (122,161):
        return 2
    if rule in (26,181,182):
        return -2
    if rule==146:
        return 2 if plus else -2
    if rule in (164,218):
        return 1 if minus else 2
    if rule==22 and p%4==3:
        return -1 if plus else 2
    if rule==151 and p%4==1:
        return 2
    return 0


def trials():
    for p in WIDTHS:
        for rule in range(256) if p<=1025 else LONG:
            out = outputs(p,rule)
            low,high = interactions(out)
            control = ""
            if rule==146:
                a,b = interactions(outputs(p,rule,True))
                control = b-a
            yield p,rule,out,low,high,high-low,predict(p,rule),control


def write(name,header,records):
    with (HERE/name).open("w",newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(records)


def run():
    write("classification.csv","rule dual H0 H1 left_lost right_lost kind",classify())
    write("cycles.csv","rule j t left right next blocked_left blocked_right",cycles())
    write("trials.csv","p rule outputs E0 E1 gap predicted forced_center",trials())
    print(f"108  Tested {len(WIDTHS)} radii and the two boundary strips.")


if __name__=="__main__":
    run()
