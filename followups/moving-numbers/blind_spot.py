"""Checks with integrable box functions via their analytic Fourier transforms."""
from math import pi,sin
from cmath import exp


def box(t,width,center):
    z=t*width/2
    return (sin(z)/z if z else 1)*exp(-1j*t*center)


def c(f,g,k,a,b):
    return lambda t:k(t)*f(a*t)*g(b*t)


f=lambda t:box(t,0.5,0)
g=lambda t:box(t,0.25,1)
h=lambda t:box(t,0.75,2)
k=lambda t:box(t,2,0)
for a,b in [(0.5,0.5),(1,1),(0.75,0.25),(1.5,0.5)]:
    op=lambda u,v:c(u,v,k,a,b)
    l=op(op(f,g),h)
    r=op(f,op(g,h))
    assert abs(l(pi))<1e-12 and abs(r(pi))<1e-12
    assert abs(f(pi)*g(pi)*h(pi))>0.5
    assert l(0)==r(0)==1
print("box blur kills a nonzero Fourier reading on all four settings")
# With a=b=2 the inner spread removes pi/2 only at the next interaction.
op=lambda u,v:c(u,v,k,2,2)
assert abs(op(f,g)(pi/2))>0.5
assert abs(op(f,op(g,h))(pi/2))<1e-12
assert abs(op(op(f,g),h)(pi/2))<1e-12
print("double blur blind at pi/2, single interaction visible")
