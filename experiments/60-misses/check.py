"""Check all 59-style bilinear witnesses and the stricter two-grid pass test."""
import importlib.util
from itertools import product
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent
path=HERE/"verify_cells.py"
if not path.is_file():
    path=HERE.parent/"59-recheck"/"check.py"
spec=importlib.util.spec_from_file_location("verify_cells",path)
cells=importlib.util.module_from_spec(spec)
spec.loader.exec_module(cells)


def qualify(times,gaps):
    if any(x is None for x in gaps):
        return None
    least=min(gaps)
    if 2<least<=min(gaps[0],gaps[-1])-.5:
        return least,times[gaps.index(least)]
    return None


def both(a,b):
    return a is not None and b is not None and all(abs(x-y)<=.25 for x,y in zip(a,b))


def synthetic(h):
    """Two prescribed straight paths. This tests the count and event rule, not the dynamics."""
    times,gaps=[],[]
    for j in range(1+round(28/h)):
        t=j*h/2
        center=complex(-6+.9*t,3.)
        # Analytic profile (z-c) times conjugate(z+c). Its only two roots
        # are at ±c. Probe the two cells known to contain them.
        for sign in (-1,1):
            z=sign*center
            x=h*(math.floor(z.real/h-.31)+.31)
            y=h*(math.floor(z.imag/h-.17)+.17)
            w=complex(x,y)
            q=[(p-center)*(p+center).conjugate() for p in (w,w+h,w+h+1j*h,w+1j*h)]
            # Locate each root by Newton iteration on the interpolated patch.
            a,b,c,d=q
            s=u=.5
            for _ in range(6):
                v=(1-u)*((1-s)*a+s*b)+u*((1-s)*d+s*c)
                dx=(1-u)*(b-a)+u*(c-d)
                dy=(1-s)*(d-a)+s*(c-b)
                jac=(dx.conjugate()*dy).imag
                s-=(v.conjugate()*dy).imag/jac
                u-=(dx.conjugate()*v).imag/jac
            row=dict(sign=sign,x0=x,y0=y,width=h,x=x+s*h,y=y+u*h)
            for k,p in zip("abcd",q):
                row[k+"r"],row[k+"i"]=p.real,p.imag
            cells.witness(row,h)
            if sign==1:
                positive=complex(row["x"],row["y"])
            else:
                negative=complex(row["x"],row["y"])
        times.append(t)
        gaps.append(abs(positive-negative))
    result=qualify(times,gaps)
    assert result and abs(result[0]-6)<.01 and abs(result[1]-6/.9)<.05
    gaps[100]=None
    assert qualify(times,gaps) is None
    return result


def check():
    tests,frames,roots=cells.verify(HERE)
    assert len(tests)==12
    passes=[]
    for r,(h,v,b) in zip(tests,product((1/8,1/16),(.9,.97),(6,12,18)),strict=True):
        assert (r["h"],r["dt"],r["end"],r["L"])==(h,h/2,14,48)
        assert (r["second"],r["left"],r["right"],r["b"])==(-1,v,v,b)
        case=r["case"]
        rows=frames[case]
        passes.append(qualify([s["t"] for s in rows],[s["gap"] for s in rows]))
        # Midline crossing while still a continuously resolved pair.
        prefix=rows[:next(j for j,s in enumerate(rows) if s["state"]!="pair")]
        switched=any(all(p["x"]*p["sign"]>0 for p in roots[case,s["t"]]) for s in prefix)
        assert switched == (b==18 or (b==12 and v==.9))
        assert not r["unresolved"] and r["nearest14"]<2
        assert any(s["slab"]>.03 for s in rows[1:])
        if v==.97 and b==12:
            assert next(s["state"] for s in rows if s["t"]==6.25)=="clear"
            assert r["contact"]==(13.75 if h==1/8 else 6.1875)
            assert (r["empty"] is None)==(h==1/8)
    total=sum(both(a,b) for a,b in zip(passes[:6],passes[6:]))
    assert total==0
    assert both(synthetic(1/8),synthetic(1/16))
    print(f"60   Checked 12 offset launches, {total}/6 measured passes and a prescribed passing pair.")


if __name__=="__main__":
    check()
