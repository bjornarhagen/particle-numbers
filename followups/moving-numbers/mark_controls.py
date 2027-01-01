"""A mark certifies an ordered encounter only on a fresh outgoing carrier."""
from fractions import Fraction as Q
from packet_shear import blank, first, express
from stream_mark import extra, run


if __name__=="__main__":
    work=extra(blank())
    out=extra(blank())
    left,right=extra(express(2,1)),extra(express(3,1))
    stale=run(left,right,work,out)[3]
    a,b,w,y=run([],right,work,stale)
    assert (a,b,w)==([],right,work)
    assert (first(y),first(y,4))==(6,1)
    print("stale pass",first(y),first(y,4))
    # Half A and twice B can spoof completion when unit normalization fails.
    a=[(Q(1,2),0,2,0,0)]
    b=[(Q(2),0,9,0,0)]
    _,_,w,y=run(a,b,work,out)
    assert (first(y),first(y,4))==(18,1) and w==work
    print("nonunit mass",a[0][0],b[0][0],first(y),first(y,4))
    # A full-mass but wrong input is undetectable by a completion bit.
    wrong=extra(express(4,1))
    y=run(left,wrong,work,out)[3]
    assert first(y,4)==1 and first(y)==8
    print("substituted data",first(y),first(y,4))
