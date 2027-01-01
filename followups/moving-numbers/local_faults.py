"""Change the pulse area on one encounter in an otherwise balanced sum."""
from fractions import Fraction as Q
from string_return import contact, initial


if __name__=="__main__":
    line=initial()
    p=Q(0)
    for a in (Q(101,200),-Q(1,2)):
        drive,w,line,_=contact(a,0,line)
        assert w==[0,0] and line==initial()
        p+=drive[1]
    assert p==Q(1,200)
    print("one-percent imbalance on one lobe",p)
    # Shift the echo instead of the amplitude.
    drive,w,line,_=contact(Q(1,2),0,line,delay=1)
    assert line!=initial() and drive[0]!=0
    print("late echo",*drive,"work",*w)
