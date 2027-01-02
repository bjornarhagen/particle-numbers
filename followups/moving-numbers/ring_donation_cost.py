"""An ideal categorical experiment that can simulate the unlabelled histories."""
from fractions import Fraction as F
from ring_hidden_family import family
from ring_replacement import replace
from ring_four_signatures import donor
from ring_affinity import necessary

def law(s):
    t = replace(family(s),F(1,2))
    r = t[3][3]
    reuse = r[3]
    a = sum(w*donor(t,1,u,1) for u,w in enumerate(r) if u!=3)
    b = sum(w*donor(t,1,1,u) for u,w in enumerate(r) if u!=3)
    return reuse,a,b,1-reuse-a-b


if __name__ == "__main__":
    a,b = law(0),law(1)
    assert all(min(x)>0 and sum(x)==1 for x in (a,b))
    assert tuple((y-x)*115200 for x,y in zip(a,b))==(0,-144,-144,288)
    for s,data in enumerate((a,b)):
        print("parameter, masses in 115200",s,*(int(x*115200) for x in data))
    assert necessary(a,b)==388341
    print("necessary independent launches",necessary(a,b))
