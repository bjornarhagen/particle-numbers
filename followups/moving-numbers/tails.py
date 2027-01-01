"""Scalar pulses checked with a different space-time Green function."""
from itertools import product


def g(h,b):
    return h*(4+h*h+3*b*(h+b))


def audit(x,y,z):
    # Packets carry a free profile plus arbitrary independent common offsets.
    # Relative active-minus-comparison impulse, orientation reversed for output.
    impulses=[]
    for xi in (x+10,10):
        impulses.append(sum(g(yj-xi,-w)-g(yj-xi,w)
                            for yj,w in [(y-7,1),(-7,-1)]))
    assert impulses[0]-impulses[1]==12*x*y
    # At a later snapshot, earlier impulses change both samples of one line.
    # A common unknown history can be different for each of the four lines.
    y2=[impulses[0]+8,8,impulses[1]+3,3]
    w2=[1,-1,-1,1]
    f=[sum(g(u-v,-w)-g(u-v,w) for u,w in zip(y2,w2))
       for v in (z+5,5)]
    assert f[0]-f[1]==144*x*y*z


for x,y,z in product(range(-4,5),repeat=3):
    audit(x,y,z)
print("two consecutive contrast identities with different prior histories",9**3)
# Unit impulses on an infinite line leave alternating tails.
for j in range(25):
    for arrival in range(31):
        def sample(r):
            lag=31-arrival-r-1
            return int(lag>=0 and lag%2==0)
        assert sample(j)-sample(j+2)==int(arrival==30-j)
print("impulse extraction across space and time",25*31)
