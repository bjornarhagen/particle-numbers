"""Check a fixed grid of continuum windows without changing line identification."""
import sys
from optical_prediction import observed, synthetic, select, errors, rms

WINDOWS = (.006,.008,.010,.012,.014)


def compare(name,xy):
    base = select(xy)
    print(name,"flank percent, different positions, RMS and max relative errors in percent")
    for h in WINDOWS:
        w = select(xy,h)
        e = errors(w)
        print(f"{h*100:.1f}",sum(x!=y for x,y in zip(w,base)),
              f"{100*rms(e):.6f}",f"{100*max(map(abs,e)):.6f}")
        for label,a,b in (("lost",base,w),("gained",w,base)):
            if set(a)-set(b):
                print(label,*(f"{x/base[0]:.6f}" for x in sorted(set(a)-set(b))))


if __name__ == "__main__":
    if sys.argv[1:]==["--fits"]:
        compare(*observed(sys.stdin.buffer.read(2000001)))
    else:
        assert len(sys.argv)==1
        compare("synthetic",synthetic())
