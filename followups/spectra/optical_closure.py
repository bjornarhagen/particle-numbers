"""Ritz combinations with disjoint wavelength boxes and a deliberately split alternative."""
from fractions import Fraction as F
from itertools import combinations
from optical_ratios import line


def branches(w):
    # Visible wavelengths for levels 3, 7, 8, then infrared 7, 8.
    b,g,h,p,q = [1/F(x) for x in w]
    return (b,g-p,h-q),(b,g+p,h+q)


def minimum(w,split=0,skip_red=False):
    d,r = branches(w)
    k = (1,1-split,1+split)
    assert min(k)>0 and min(d)>0
    v = [(x/z,y/z) for x,y,z in zip(d,r,k)]
    if skip_red:
        v = v[1:]
    return max(abs(x-a)/(y+b) for (x,y),(a,b) in combinations(v,2))


def toy(split=0):
    b = line(2,3)
    a,c = line(2,7)/b,line(2,8)/b
    return (F(1),1/a,1/c,1/(a-1+split),1/(c-1-split))


if __name__=="__main__":
    s = F(1,80)
    a,b = toy(),toy(s)
    assert a[:3]==b[:3]
    assert a[3:]==(F(49,32),F(16,11))
    assert b[3:]==(F(3920,2609),F(40,27))
    assert minimum(a)==minimum(b,s)==0
    assert minimum(b,skip_red=True)==F(49,9175)
    assert min(minimum(a,s),minimum(b))>F(1,200)
    print("infrared predictions",*a[3:],"versus",*b[3:])
    print("minimum tolerance for wrong rule in each direction",minimum(a,s),minimum(b))
