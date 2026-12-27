"""Recheck the upper and lower norm estimates using moment recurrences."""
from collections import defaultdict
import csv
from fractions import Fraction as Q
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE/(name+".csv")).open("r",newline="") as stream:
        return list(csv.DictReader(stream))


def numbers(r,*labels):
    return tuple(Q(r[field]) for field in labels)


def integral(i,k):
    # Integral from zero to one of x^(2i)(1-x²)^k by parts.
    a = Q(1,2*i+1)
    for j in range(1,k+1):
        a *= Q(2*j,2*i+2*j+1)
    return a


def verify(details):
    cap_pass = []
    for i,r in zip(range(1,13),read("cap"),strict=True):
        assert int(r["j"])==i
        s,c,b = numbers(r,"sigma","coefficient","sup_square")
        assert 2*(2**i)*s==2**i+2 and Q(1,2)<s<=1
        assert c==33+2**(i+4) and b*2**14==c
        assert int(r["below"])==(25*b<4)
        if 25*b<4:
            cap_pass.append(i)
    # The squared derivatives are 36(x²−2x³+x⁴) and 36(1−4x+4x²).
    first = 36*(Q(1,3)-Q(2,4)+Q(1,5))
    second = 36*(1-Q(4,2)+Q(4,3))
    assert first==Q(6,5) and second==12
    powers = list(range(1,21))+[32,64,128]
    wanted = {(i,tag) for i in powers for tag in ("fixed","main","half") if i>1 or tag!="half"}
    passed = defaultdict(list)
    for r in read("costs"):
        i,tag = int(r["j"]),r["method"]
        wanted.remove((i,tag))
        k = int(r["K"])
        assert k=={"fixed":3,"main":1<<(2*i),"half":1<<(2*i-1)}[tag] and k>=3
        assert 3<=k and Q(3,2*k)<=Q(1,2)
        assert numbers(r,"first","second")== (first,second)
        bound,goal = numbers(r,"upper_square","target_square")
        assert bound*20*10**6*k**3==407**2*(6*k**2+60)
        assert goal*16*4**i==1
        assert int(r["below"])==(bound<goal)
        if bound<goal:
            passed[tag].append(i)
    assert not wanted
    a = 2*integral(1,4)
    # F'=(1−x²)(1−5x²).
    b = 2*(integral(0,2)-10*integral(1,2)+25*integral(2,2))
    assert 0<a<b and b==11*a
    for j,r in zip((1,4,8,16,32),read("controls"),strict=True):
        assert int(r["j"])==j and numbers(r,"A","J")== (a,b)
        h,low,high,crit = numbers(r,"width","rms_square_low","rms_square_high","critical_fourth_low")
        assert h*2**j==1
        assert low*2**j*88==b*7 and high*2**j*12==b
        assert crit*88**2==49*b*b*11
        assert int(r["passes"])==(25*crit>1)
    if details:
        print("sup below .4",cap_pass)
        print("cost passes",dict(passed))
        print("moments",a,b,"fixed-profile lower bound above .20",25*crit>1)
    print("198 norm inequalities checked")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify("--details" in sys.argv)
