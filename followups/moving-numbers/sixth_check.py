"""Exact coefficient comparisons against the five-shape derivation."""
from fractions import Fraction as Q
from itertools import product
from math import prod
from moments import response
from triples import launch, reader
from sixth import expand, signal, projections


def apply(layers,word):
    return [sum(v[i]*prod(word[j] for j in key) for key,v in layers.items()) for i in range(5)]


p,q,r = map(signal,expand())
x,y,z = map(projections,(p,q,r))
assert set(x)=={(0,3)}
assert len(z)==211 and all(sum(i<3 for i in key)%2==1 and
                          sum(i>=3 for i in key)%2==1 for key in z)
for word in product((-1,1),repeat=6):
    u,v = response(launch(word[:3],1,-1),launch(word[3:],1,1))
    assert apply(x,word) == [16*u,0,0,0,0]
    assert apply(y,word) == [256*value for value in v]

for word in [(2,-1,0,3,4,0),(1,1,1,1,-1,1),(0,1,0,0,-1,0)]:
    n = max(map(abs,word))
    w = [Q(a,n) for a in word]
    e = Q(1,16)
    lam = e**2/16
    values = [a*lam+b*lam**2+c*lam**3 for a,b,c in zip(apply(p,w),apply(q,w),apply(r,w))]
    out = [sum(a*b for a,b in zip(row,values)) for row in reader(e,n)]
    print("through sixth order",word,*(f"{float(v):.8f}" for v in out))

# Uniform projection bounds for |parameters| <= 1.
from tail import certify
from weight_budget import gains
m2 = Q(4,225)
strong = sum(abs(v[0]) for v in z.values())*Q(16,4096)/m2
weak2 = sum(abs(14*1536*v[4]) for v in z.values())/(4096*m2)
weak3 = sum(abs(196*512*v[3]+392*1536*v[4]) for v in z.values())/(4096*m2)
assert strong < Q(4,10**6) and weak2 < Q(1,5) and weak3 < Q(65,10)
assert all(a+b < 44*10**8 for a,b in gains())
c,_ = certify(16,3)
assert c < Q(125,10**9)
p4 = Q(385,48)*m2
p6 = weak3+385*strong
assert weak3>weak2 and p4+p6 < Q(67,10)
for D in (8,16):
    err = (p4+p6)/D**2+c*44*10**8/D**4
    noise = (Q(1,2)-err)/(44*10**8*D**4)
    assert err<Q(24,100)
    print("inverse coupling per capacity, error, extra tolerance before capacity scaling",D,
          f"{float(err):.6g}",f"{float(noise):.6g}")
