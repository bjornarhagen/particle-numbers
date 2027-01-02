"""Compare the detector on a clean series and a deliberately stronger contaminant."""
from optical_prediction import select, errors, synthetic
from optical_flanks import WINDOWS
from math import exp


if __name__=="__main__":
    xy = synthetic()
    # The grid can accept a nonhydrogen feature if it is deep enough.
    bad = [(x,y*(1-.7*exp(-((x-4640)/12)**2))) for x,y in xy]
    for h in WINDOWS:
        a,b = select(xy,h),select(bad,h)
        assert max(map(abs,errors(a))) < .0025
        assert min(abs(x-4640) for x in b)<4
        assert max(map(abs,errors(b)))>.01
    print("clean control passed and single additional strong trough caused a miss at every width")
