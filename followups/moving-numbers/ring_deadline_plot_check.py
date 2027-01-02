"""Certify sample signs and check the chart's coordinates."""
from fractions import Fraction as F
from xml.etree import ElementTree as ET
from ring_deadline_plot import series, figure
from ring_one_time import graph, launches, path_counts
from ring_blind_deadline import bounds, compare


if __name__=="__main__":
    data = series()
    seq = [[row[0] for row in path_counts(graph(5,[launches(5)],s),255)] for s in (0,1)]
    for k,(t,v) in enumerate(data):
        if k==67:
            assert 3.3315449989<t<3.331544999 and v==0
            continue
        lo,hi = compare(*(bounds(a,720,F(str(t))) for a in seq))
        assert max(abs(float(lo)*1e6-v),abs(float(hi)*1e6-v))<1e-7
        if t:
            assert hi<0 if t<3.33 else lo>0
    svg = ET.fromstring(figure(data))
    circles = svg.findall("{http://www.w3.org/2000/svg}circle")
    assert [c.get("cx") for c in circles]==["287.00","409.50","839.00"]
    assert all(abs(float(c.get("cy"))-y)<.01 for c,y in zip(circles,[409.35,292,191.94]))
    print("201 rational probability checks and three displayed coordinates")
