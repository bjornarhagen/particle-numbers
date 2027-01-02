"""Recode a measurement to tolerate unknown correlations in the signs."""
from fractions import Fraction as F
from ring_late_limit import blend
from ring_large_certificate import LATE, certify, EPS
from ring_independent_clock import errors
from ring_affinity import exp_bracket

MID = (43200000, (F(".6864"),F(".69105")), (F(".248"),F(".25348")), F(".26182"))


def score(data,w):
    i,a,m = certify(*data)
    z = data[2]
    for c in (F(1,4),F(1)):
        upper = blend(c,i,m)[1]+w*(c*z[1]+(1-c)*EPS)
        lower = blend(c,a,m)[0]+w*c*z[0]
        yield upper,lower


if __name__ == "__main__":
    for x,y in score(LATE,F(3,2)):
        print("late, score upper I and lower A",float(x),float(y))
        assert x+F(".0395") < F(".6728") < y-F(".0395")
    v = 2*3400*(F(".0395")/F(3,2))**2
    assert exp_bracket(v)[0] > 100
    for x,y in score(MID,1):
        print("middle, score upper I and lower A",float(x),float(y))
        assert x<F(".581")<F(".655")<y
    e = errors(F(".581"),F(".655"),960,594)
    print("960 launches at threshold 594",*map(float,e))
    assert max(e)<F(".01")
