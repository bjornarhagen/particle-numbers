"""Exact propagation sampled on two sets of characteristics using rational rotations."""
from fractions import Fraction as F
from itertools import product


def givens(vec,j,c,s):
    assert c*c+s*s==1
    x=list(vec)
    x[0],x[j]=c*x[0]-s*x[j],s*x[0]+c*x[j]
    return tuple(x)


def march(rows,packets,reverse=False):
    # A right mover at i and a left mover at j pass once, at tick (j-i)/2.
    # All starts are even. A packet lists exact subrotations of its pulse.
    r={i:tuple(x) for i,x in rows.items()}
    k=dict(packets)
    first=(min(k)-max(r))//2
    last=(max(k)-min(r))//2
    for t in (range(last,first-1,-1) if reverse else range(first,last+1)):
        for i,x in r.items():
            if i+2*t not in k:
                continue
            j,c,s=k[i+2*t]
            r[i]=givens(x,j,c,-s if reverse else s)
    return r


def main():
    choices=[(F(1),F(0)),(F(0),F(1)),(F(-3,5),F(4,5)),
             (F(5,13),F(-12,13)),(F(3,5),F(4,5))]
    rows={-4:(F(3),0,0,0,0),-2:(F(-2),0,0,0,0),0:(F(1),0,0,0,0)}
    cases=0
    for seq in product(choices,repeat=4):
        packets={2*i:(i,c,s) for i,(c,s) in enumerate(seq,1)}
        out=march(rows,packets)
        assert march(out,packets,True)==rows
        for i,x in rows.items():
            p=x[0]
            for j,(c,s) in enumerate(seq,1):
                assert out[i][j]==s*p
                p*=c
            assert out[i][0]==p
            assert sum(a*a for a in out[i])==x[0]**2
        cases+=1
    print("sampled packets, output and reverse",cases)
    c,s=F(3,5),F(4,5)
    for axis in (2,1):
        out=march(rows,{2:(1,c,s),4:(axis,c,s)})
        print("second axis, primary",axis,str(out[0][0]))
        assert out[0][0]==(F(9,25) if axis==2 else F(-7,25))
    out=march(rows,{2:(1,c,s),4:(1,c,-s)})
    assert out==rows
    print("subsequent opposite rotation restored all coordinates")


if __name__=="__main__":
    main()
