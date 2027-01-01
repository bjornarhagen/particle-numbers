"""Tests of identical smoothing, bias, shifts and the full tail."""
from fractions import Fraction as Q
from four import normalized_rows, r, W, knots, dot
from tail import certify


def test_cubic(offsets):
    # Recover the high coefficients after averaging translates of an arbitrary cubic.
    for j in range(4):
        values = [sum(p*(x+h)**j for p,h in offsets) for x in knots]
        assert dot(W[3],values) == int(j==3)
        assert dot(W[2],values) == int(j==2)+3*int(j==3)*sum(p*h for p,h in offsets)


for i in range(21):
    h = i*r/20
    test_cubic([(Q(1,2),h),(Q(1,2),-h)])
    test_cubic([(Q(1,3),h),(Q(2,3),-h/2)])
    test_cubic([(Q(1),h)])
print("common aperture tests",63)
budget = 33*10**9
D = 2048
for u in (0,Q(1,D*D)):
    assert all(sum(map(abs,row))<=budget for row in normalized_rows(u))
c,_ = certify(16,2,unit_carrier=True)
assert c<Q(26,10**6)
# At the interpolation intercept |F|, |J| <= 1.
assert Q(2,1536)+Q(2,128)+Q(2,512)+Q(9,1024)+Q(3,1536) < Q(1,16)
bias = Q(385*900,16*D*D)
tail = Q(26*budget,10**6*D*D)
offset = Q(420,2500)
noise = Q(budget*D**4,10**25)
print("bias, tail, common offset, noise",*map(float,(bias,tail,offset,noise)))
assert bias+tail+offset+noise<Q(44,100)
