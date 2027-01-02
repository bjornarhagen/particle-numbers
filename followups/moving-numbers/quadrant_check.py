"""Compensating harmonic terms for the two-step fair walk."""
from decimal import Decimal as D, localcontext


def images(n):
    with localcontext() as ctx:
        ctx.prec=80
        x=D(1)
        y=(D(5).sqrt()-1)/2
        for _ in range(n):
            yield x,y
            s=y**3/x
            x,y=y,2*s/((x*x+4*s).sqrt()+x)


def escape(a,b,n):
    with localcontext() as ctx:
        ctx.prec=60
        return 1+sum((-1)**(j+1)*(x**a*y**b+x**b*y**a)
                     for j,(x,y) in enumerate(images(n)))


if __name__=="__main__":
    for x,y in images(8):
        assert abs((x**3+y**3)/(2*x*y)-1)<D("1e-68")
        print("image",format(x,".12g"),format(y,".12g"))
    for a,b in ((1,1),(1,2),(2,2),(3,3),(4,4),(8,8)):
        e=escape(a,b,8)
        print("start, escape",a,b,format(e,".14f"))
        assert abs(e-(escape(a+2,b-1,8)+escape(a-1,b+2,8))/2)<D("1e-24")
