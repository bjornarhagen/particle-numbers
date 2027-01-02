"""Blind equality versus one named standard. Charge independent preparations."""
from fractions import Fraction as F
from ring_hidden_family import family
from ring_affinity import exp_bracket


def same(row):
    return sum(x*x for x in row)


def risk(m,d,count):
    return count/exp_bracket(2*m*d*d)[0]


if __name__ == "__main__":
    for s in (-3,-1,0,1,3):
        r = family(s)[3][4]
        assert same(r)-same(family(0)[3][4])==F(s*s,200)
    for s in (0,1):
        r = family(s)[3][4]
        print("s, equality, median, X+",s,same(r),sorted(r)[2],r[1])
        assert sorted(r)[2]==F(7+2*s,40) and r[1]==F(7-2*s,40)
    for trials,gap,tails in ((380000,F(1,400),1),(5600,F(1,40),10),(3800,F(1,40),1)):
        v = risk(trials,gap,tails)
        assert v<F(".01")
        print("trials and error bound",trials,float(v))
