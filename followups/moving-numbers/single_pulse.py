"""Construct agreeing pulse histories for every single-chamber selection."""
from no_orientation import masks
from contact_reduction import contact
from one_view import weight


def lockstep(x,y,e,f):
    a=contact(x,*e)
    b=contact(y,*f)
    assert a is not None and b is not None and weight(a)==weight(b)
    return a,b


def test(mask):
    x,y=(5,5,8,5),(5,5,5,8)
    if (2,3) in mask:
        for _ in range(3):
            x,y=lockstep(x,y,(2,3),(3,2))
        assert x==y
        return
    if {(2,2),(3,3)}<=mask:
        x,y=lockstep(x,y,(2,2),(3,3))
        assert x==y
        return
    if (2,2) in mask:
        x,y=y,x
    while True:
        for edge in sorted(mask):
            e=edge[::-1] if edge in ((1,2),(1,3)) else edge
            if contact(x,*e) is not None:
                x,y=lockstep(x,y,e,e)
                break
        else:
            return


if __name__=="__main__":
    for k,m in enumerate(masks(),1):
        test(m)
    print("selections checked",k)
