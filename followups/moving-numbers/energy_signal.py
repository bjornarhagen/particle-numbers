"""Drive the next multiplier by a signed difference of positive oscillator actions."""
from fractions import Fraction as Q
from itertools import product


def packet(value=0):
    return [(s,0,s+value) for s in (1,-1)]


def signal(item):
    s,q,p=item
    return s*(q*q+p*p-1)/Q(2)


def mean(items):
    return sum(map(signal,items))/2


def send(x,y,bad=False):
    work=packet()
    initial=list(work)
    out=packet()
    if bad:
        out=[(s,-p,q) for s,q,p in out]
    def check(items):
        assert all(100+s-(q*q+p*p)/Q(2)>90 for s,q,p in items)
    for driver in x:
        work=[(s,q+signal(driver)/2,p) for s,q,p in work]
        check(work)
    for driver in y:
        work=[(s,q,p+signal(driver)*q/2) for s,q,p in work]
        check(work)
    assert mean(work)==mean(x)*mean(y)
    for driver in work:
        out=[(s,q,p+signal(driver)/2) for s,q,p in out]
        check(out)
    # Copy recoil on work is a rotation by a multiple of mean output Q.
    assert sum(q for s,q,p in out)==0
    for driver in reversed(y):
        work=[(s,q,p-signal(driver)*q/2) for s,q,p in work]
    for driver in reversed(x):
        work=[(s,q-signal(driver)/2,p) for s,q,p in work]
    assert work==initial
    return out


if __name__=="__main__":
    n=0
    for a,b,c in product([Q(i,3) for i in range(-3,4)],repeat=3):
        mid=send(packet(a),packet(b))
        end=send(mid,packet(c))
        assert mean(mid)==a*b and mean(end)==a*b*c
        n+=1
    print("two energy stages",n)
    print("bad blank, intended one",mean(send(packet(1),packet(1),True)))
