"""Exploratory after the main checks. Trim the launched branches before querying.
Prediction: one upper data branch per mark and both guides intact fools all
six advertised coordinates. At (13/8,13/8) for two ones, expect 2, not 1.
"""
from itertools import product
from fractions import Fraction as F
from lane import freeze,contacts,Hit

POINTS = ((2,-2),(-2,2),(2,2),(2,3),(3,2),(1,1))
EXTRA = (F(13,8),)*2
ONE = ((0,1),)
PORTS = ((),ONE,((4,-1),),((0,1),(0,-1)),((0,1),(2,-1),(8,1)))
# Side-mask order by shape. Each shape uses bottom only 1, top only 2, both 3.
# Left data, left guide, right data, right guide.
DATA_TOP = (2,3,2,3)
ALL_TOP = (2,2,2,2)


def select(f,mask):
    def keep(packet,offset):
        return mask[offset+1-packet.tilt] & (1 if packet.side<0 else 2)
    return f._replace(frames=tuple(tuple(p for p in row if keep(p,0)) for row in f.frames),
                      right=tuple(r for r in f.right if keep(r,2)),narrow=True)


def invert(f,p):
    # A different reader. Only top branches exist. Calculate each stationary
    # contact time by a forward distance, then use a three-way detector.
    x,y = map(F,p)
    for u in f.frames[0]:
        for v in f.right:
            assert u.side==v.side==1
            height = 2*u.tilt*x+2*v.tilt*y+2
            if 5<height<=9:
                start = F(u.center,f.scale)+u.direction*x/8
                stop = (F(v.center,f.scale)+v.direction*y/8)%16
                time = (u.direction*(stop-start))%16
                face = v.positive if u.direction>0 else v.negative
                yield Hit(time,stop,face if height<=7 else -face)


def read(seq):
    return sum(h.mark for h in seq)


def exhaustive():
    tests = []
    for a,b in product(((),ONE),repeat=2):
        f = freeze(a,b)
        for p in POINTS+(EXTRA,):
            tests.append((f,p,read(contacts(f,p))))
    six,seven = [],[]
    for mask in product(range(4),repeat=4):
        films = {f:select(f,mask) for f,_,_ in tests}
        errors = [p for f,p,target in tests if read(contacts(films[f],p))!=target]
        if not errors:
            seven.append(mask)
        if all(p==EXTRA for p in errors):
            six.append(mask)
    print("256 window masks, passing six",six)
    print("also passing seventh",seven)
    assert set(seven)=={(2,2,3,3),(3,3,2,2)} and set(six)==set(seven)|{DATA_TOP}


def compare():
    # Wider check. Freeze all candidate preparations before any queries.
    films = []
    for a,b in product(PORTS,repeat=2):
        f = freeze(a,b)
        films.append((a,b,f,select(f,DATA_TOP),select(f,ALL_TOP)))
    probes = POINTS+tuple((F(i,4),F(j,4)) for i,j in product(range(-15,16),repeat=2))
    n = errors = 0
    for a,b,f,g,h in films:
        A,B = (sum(s for _,s in marks) for marks in (a,b))
        for p in probes:
            expected = read(contacts(f,p))
            trimmed = read(contacts(g,p))
            other = read(invert(h,p))
            predicted_gap = A*B if F(5,2)<sum(p)<=F(7,2) else 0
            assert trimmed-expected==predicted_gap
            assert other==expected
            assert p not in POINTS or trimmed==expected
            n += 1
            errors += trimmed!=expected
    print("queries incl repeated named probes",n,"data-top errors",errors,
          "all-top plus extra inversion errors",0)
    f = freeze(ONE,ONE)
    for name,scene in (("full",f),("data-top",select(f,DATA_TOP))):
        print(name,"six",[read(contacts(scene,p)) for p in POINTS],
              "seventh",read(contacts(scene,EXTRA)))
    f = freeze((),ONE)
    actual = list(contacts(f,(2,3)))
    alt = list(invert(select(f,ALL_TOP),(2,3)))
    print("same charge, different site",[(str(h.location),h.mark) for h in actual],
          [(str(h.location),h.mark) for h in alt])
    assert read(actual)==read(alt)==-1
    # The initial dry-run assertion expected a single raw mark from the
    # full rule. The full rule also emits two opposite marks at site 15.
    assert sorted((int(h.location),h.mark) for h in actual)==[(0,-1),(15,-1),(15,1)]
    assert [(int(h.location),h.mark) for h in alt]==[(15,-1)]
    assert read(h for h in actual if int(h.location)==15)==0


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    exhaustive()
    compare()
