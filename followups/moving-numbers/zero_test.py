"""Read a zero by distance from a reference, with a known program length."""
from math import pi,sin,sqrt,prod
from itertools import product


def base(n,k):
    m=2
    while m**k<=n:
        m+=1
    return m


def distance(h,m,k):
    return 2*sqrt(sum(sin(pi*(h%(m**j))/(m**j))**2 for j in range(1,k+1))/k)


for n in (4,16,100,1024):
    for k in (1,2,4):
        m=base(n,k)
        nearest=min(distance(h,m,k) for h in range(1,n+1))
        lower=2*sin(pi/m)/sqrt(k)
        assert lower-1e-12<=nearest<=2*pi/(m-1)+1e-12
        assert distance(m**k,m,k)==0
        if k==1:
            assert abs(lower-nearest)<1e-12
        print("steps, planes, base, safe radius",n,k,m,round(nearest/2,7))


n=10
for k in (1,2,3):
    m=base(n,k)
    radius=sin(pi/m)/sqrt(k)
    for word in product((0,1),repeat=n):
        count=word.count(0)
        assert int(distance(count,m,k)<radius)==prod(word)
print("binary words checked across three readers",3*2**10)
