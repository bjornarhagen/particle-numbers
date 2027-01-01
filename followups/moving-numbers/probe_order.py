"""Overlapping a linear reading with another can change one stored answer."""
from fractions import Fraction as Q
from itertools import permutations
from copy_views import probe


if __name__=="__main__":
    # Each receiver is split into two pieces with opposite horizontal means.
    actions=("u+","u-","v+","v-")
    bad=0
    for order in permutations(actions):
        src=[(1,2,3)]
        result={}
        for step in order:
            leg=[(Q(1,2),1 if step[1]=="+" else -1,0)]
            src,leg=probe(src,leg,int(step[0]=="u"),int(step[0]=="v"),1)
            result[step]=leg[0][2]
        assert src==[(1,2,3)]
        answer=[(result[x+"+"]+result[x+"-"])/2 for x in "uv"]
        bad+=answer!=[2,3]
        if order==("u+","v+","v-","u-"):
            print("nested order",answer)
            assert answer==[2,Q(7,2)]
    print("incorrect observed means despite restored source",bad,"of 24")
    assert bad==16
