"""Cross-ratio conditioning. The box is a stress test, not an uncertainty estimate."""
from itertools import combinations, product
from fractions import Fraction as F
import sys
from optical_calibration import cross, estimate
from optical_prediction import observed, synthetic, select


def box(values,eta=F(1,400)):
    pairs = [(F(x)*(1-eta),F(x)*(1+eta)) for x in values]
    if any(a[0]<=b[1] for a,b in zip(pairs,pairs[1:])):
        raise ValueError("Need separated, descending wavelength intervals")
    corners = [cross(xs) for xs in product(*pairs)]
    return min(corners),max(corners)


def compare(name,xy):
    w = select(xy)
    fits = []
    counts = [0]*3
    for ns in combinations(range(3,9),4):
        v = [w[i-3] for i in ns]
        a,b = box(v)
        p = estimate(v,ns)
        if p is not None:
            fits.append(p)
        # Rational exponents 9/5, 10/5, 11/5. Use an explicit margin check.
        for i,r in enumerate((1.8,2,2.2)):
            y = cross([n**(-r) for n in ns])
            assert min(abs(float(a)-y),abs(float(b)-y))>1e-9
            counts[i] += int(a<y<b)
    print(name,"fits in [0.1,6]",len(fits),"of 15")
    if fits:
        print("range",f"{min(fits):.5f}",f"{max(fits):.5f}")
    print("individual boxes containing 1.8, 2, 2.2",*counts)


if __name__=="__main__":
    if sys.argv[1:]==["--fits"]:
        compare(*observed(sys.stdin.buffer.read(2000001)))
    else:
        assert len(sys.argv)==1
        compare("synthetic",synthetic())
