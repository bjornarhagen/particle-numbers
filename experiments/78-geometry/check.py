"""Audit bilinear zeros and the visible-only prediction without rerunning the solver."""
from collections import Counter, defaultdict
import csv
from itertools import combinations, product
from math import acos, degrees, dist, isclose, pi
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
FAMILIES = ("centered","plus","minus","uneven")
GRIDS = (.125,.0625)
ANGLES = (0,.37,1.10)


def read(name):
    f = HERE/name
    if not f.exists() and name=="zeros.csv":
        f = HERE.parent/"59-recheck"/name
    with f.open() as stream:
        yield from csv.DictReader(stream)


def cross(u,v):
    return u.real*v.imag-u.imag*v.real


def dot(u,v):
    return u.real*v.real+u.imag*v.imag


def check(row, **expected):
    for key,value in expected.items():
        assert isclose(float(row[key]),value,rel_tol=1e-10,abs_tol=1e-10), (key,value,row)


def verify_zero(row, h):
    x,y,w = (float(row[k]) for k in ("x0","y0","width"))
    assert any(w==h/2**i for i in range(7))
    assert all(abs(t-round(t))<1e-8 for t in ((x-.31*h)/w,(y-.17*h)/w))
    a,b,c,d = (complex(float(row[k+"r"]),float(row[k+"i"])) for k in "abcd")
    s = float(row["sign"])
    assert abs(s)==1
    assert min(s*cross(u,v) for u,v in ((a,b),(b,c),(c,d),(d,a)))>1e-12*w*w
    assert min(s*cross(dx,dy) for dx,dy in product((b-a,c-d),(d-a,c-b)))>1e-12*w*w
    p = complex(float(row["x"]),float(row["y"]))
    u,v = (p.real-x)/w,(p.imag-y)/w
    assert 0<u<1 and 0<v<1
    assert abs((1-v)*((1-u)*a+u*b)+v*((1-u)*d+u*c)) < 1.1e-10
    return p,s


def visible_only(anchors,visible):
    # The opposite vertex P minimizes the imbalance of the two remaining
    # points relative to the distant pair. No root labels or signs are supplied.
    total = sum(visible)
    score = lambda p: abs(total-p-sum(anchors))/2
    p,q,r = sorted(visible,key=score)
    first,second = sorted((q,r),key=lambda z:(z.real,z.imag))
    def remaining_distance(p):
        u,v = visible-{p}
        return abs(u-v)
    alt = max(visible,key=remaining_distance)
    return first,second,p,score(q)-score(p),total-2*p,sum(anchors)-p,total-2*alt


def verify_geometry(row,z,s,guesses):
    far = max(combinations(range(6),2),key=lambda ij:abs(z[ij[0]]-z[ij[1]]))
    anchors = {z[i] for i in far}
    others = set(range(6))-set(far)
    # Squared distances summed to both endpoints give the same rank as distance to C.
    inner = sorted(others,key=lambda i:sum(abs(z[i]-a)**2 for a in anchors))
    assert (*far,*inner)==tuple(int(row[k+str(i)]) for k in ("far","near","mid") for i in range(2))
    near,mid = inner[:2],inner[2:]
    relative = all(s[i]*s[far[0]]==(-1 if i in mid else 1) for i in range(6))
    e,v,w = (z[i]-z[j] for i,j in (far,near,mid))
    shear = cross(v,e)*dot(v,e)/(abs(v)*abs(e))**2
    acute = degrees(acos(min(1,abs(dot(v,w))/(abs(v)*abs(w)))))
    span = max(abs(z[i]-z[j]) for i,j in combinations(inner,2))
    check(row,relative=int(relative),shear=shear,acute=acute,diameter=span,ratio=abs(v)/abs(w))
    assert sorted(int(r["hidden"]) for r in guesses)==sorted(others)
    for g in guesses:
        hidden = int(g["hidden"])
        visible = {z[i] for i in others if i!=hidden}
        a,b,p,gap,guess,reflect,longest = visible_only(anchors,visible)
        assert (a,b,p)==tuple(z[int(g[k])] for k in "abp")
        area = (cross(a,b)+cross(b,p)+cross(p,a))/2
        error = abs(guess-z[hidden])
        check(g,gap=gap,resolved=int(gap>1e-10),area=area,guess_x=guess.real,guess_y=guess.imag,
              error=error,fraction=error/span,reflect_error=abs(reflect-z[hidden]),
              longest_error=abs(longest-z[hidden]))


def tables():
    reference = defaultdict(list)
    blocks = defaultdict(list)
    predictions = defaultdict(list)
    for row in read("zeros.csv"):
        reference[int(row["case"]),float(row["t"])].append(tuple(float(row[k]) for k in ("x","y","sign")))
    for data,name in ((blocks,"roots.csv"),(predictions,"shapes.csv")):
        for row in read(name):
            data[int(row["case"]),int(row["tick"])].append(row)
    cases = list(product(FAMILIES,GRIDS,ANGLES))
    expected = {(i,tick) for i,(_,h,_) in enumerate(cases) for tick in range(round(20/h)+1)}
    frames = {}
    for row in read("frames.csv"):
        key = i,tick = int(row["case"]),int(row["tick"])
        assert key in expected and key not in frames
        family,h,angle = cases[i]
        time = tick*h/2
        assert row["family"]==family
        cells = blocks.pop(key,[])
        guesses = predictions.pop(key,[])
        assert [int(r["index"]) for r in cells]==list(range(len(cells)))
        z,s = zip(*(verify_zero(r,h) for r in cells))
        contour = int(row["winding"]) if row["winding"] else None
        assert (contour is not None)==(float(row["jump"])<.85*pi and float(row["edge"])>.01)
        resolved = contour==sum(s) and int(row["uncertain"])==0
        check(row,n=len(z),h=h,angle=angle,time=time,signed=sum(s),resolved=int(resolved))
        if angle==0 and family!="minus":
            axis_case = {"centered":7,"plus":8,"uneven":9}[family]+(18 if h<.1 else 0)
            old = reference[axis_case,time]
            assert len(old)==len(z)
            err = max(dist((v.real,v.imag,sign),t) for v,sign,t in zip(z,s,old))
            assert err < 1e-8
            check(row,reference_error=err)
        else:
            assert not row["reference_error"]
        if resolved and len(z)==6:
            verify_geometry(row,z,s,guesses)
        else:
            assert not guesses and not row["relative"]
        frames[key] = row,guesses
    assert frames.keys()==expected and not predictions and not blocks
    return frames


def summarize(frames,details=False):
    assert len(frames)==5784
    assert sum(len(g) for r,g in frames.values())==2884
    assert sum(r["resolved"]=="0" for r,g in frames.values())==5
    for family in FAMILIES:
        for primary in (True,False):
            chosen = [(r,g) for r,g in frames.values() if r["family"]==family
                      and primary==(9<=float(r["time"])<=9.25)]
            rows = [r for r,g in chosen if g]
            guesses = [t for r,g in chosen for t in g]
            assert all(t["resolved"]=="1" for t in guesses)
            assert all(r["relative"]=="1" for r in rows)
            if family=="centered":
                assert all(float(r["acute"])>=87 for r in rows)
            failures = [r for r in rows if not (abs(float(r["shear"]))<.01 if family=="centered"
                        else float(r["shear"])*(-1 if family=="minus" else 1)>=.01)]
            success = [sum(float(t[k])<=.05 for t in guesses)
                       for k in ("error","reflect_error","longest_error")]
            if primary:
                assert len(rows)==len(chosen)==42 and not failures
                assert success==([0,0,0] if family=="uneven" else [168,168,84])
            if details:
                print(family,"9–9.25" if primary else "other",
                      Counter(r["n"] for r,g in chosen),len(rows),"six",success,len(failures),"shear failures")
                for key,series in (("error",guesses),("fraction",guesses),("shear",rows),("acute",rows)):
                    values = [float(r[key]) for r in series]
                    print(key,min(values),max(values))
    print("78   Verified 5784 frames, 721 resolved six-point sets and 2884 completions.",
          "At 9–9.25, equal speeds passed 504/504 and unequal speeds passed 0/168.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    summarize(tables(),"--details" in sys.argv)
