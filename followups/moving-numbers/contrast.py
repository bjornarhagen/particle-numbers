"""Check two-rail subtraction with arbitrary shifts and arbitrary zero-sum weights."""
from itertools import product
from random import Random


def tap(h,b):
    # Expanded form of the recentered cubic.
    return h*(h*h+3*b*h+3*b*b+4)


def experiment(x,y,a,b):
    total=sum(a[i]*(tap(w-z,-b[j])-tap(w-z,b[j]))
              for i,z in enumerate(x) for j,w in enumerate(y))
    expected=12*sum(u*v for u,v in zip(a,x))*sum(u*v for u,v in zip(b,y))
    assert total==expected


for numbers in product(range(-2,3),repeat=4):
    experiment(numbers[:2],numbers[2:],(1,-1),(-1,1))
rng=Random(117)
for _ in range(300):
    def data(n):
        a=[rng.randint(-6,6) for _ in range(n-1)]
        return [rng.randint(-30,30) for _ in range(n)],a+[-sum(a)]
    x,a=data(5)
    y,b=data(7)
    experiment(x,y,a,b)
    experiment([p+500 for p in x],[p-198 for p in y],a,b)
print("625 short balanced pairs and 300 shifted comparisons")
for b in range(-8,9):
    assert tap(0,b)==0
    assert all(tap(x,b)<tap(x+1,b) for x in range(-50,50))
print("monotone recentered forces checked on 17 offsets")
