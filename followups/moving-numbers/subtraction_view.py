"""Four operations on signed pairs using the same packet product at each gate."""
from fractions import Fraction as Q
from weight_cost import SIX, WEIGHTS
from whole_word import packet


def mul(x,y):
    return packet(SIX,x,y)


def read_pair(a):
    def w(x):
        return sum(i*j for i,j in zip(x,WEIGHTS[0]))
    return Q(w(a[0]),w(a[1]))


def combine(x,y,op):
    a,b=x
    c,d=y
    if op=="*":
        return mul(a,c),mul(b,d)
    if op=="/":
        return mul(a,d),mul(b,c)
    assert op in ("+","-")
    sign=1 if op=="+" else -1
    return tuple(i+sign*j for i,j in zip(mul(a,d),mul(b,c))),mul(b,d)


if __name__=="__main__":
    I,A,B,C=SIX[0]
    seven=((1,1,0,0),I)
    x,y=(A,I),(B,I)
    result=combine(combine(x,y,"*"),seven,"/")
    assert read_pair(result)==Q(36,7)
    assert read_pair(combine(result,seven,"*"))==36
    zero=combine(x,y,"-")
    assert any(zero[0]) and read_pair(zero)==0
    bad=combine(x,zero,"/")
    assert any(bad[1])
    try:
        read_pair(bad)
    except ZeroDivisionError:
        print("invalid denominator detected for a nonempty signed difference")
    else:
        raise AssertionError
    print("result and reused value",read_pair(result),read_pair(combine(result,seven,"*")))
