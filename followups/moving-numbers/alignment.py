"""A fifth, separate strain measurement estimates a shared spatial offset."""
from fractions import Fraction as Q
from four import r, carrier
from tail import certify


def estimate(value,n):
    lo,hi = -r/4,r/4
    while (hi-lo)*n*n > Q(1,100000):
        mid = (lo+hi)/2
        # Center of the rise of the first bump, which starts at r.
        if carrier(3*r/2+mid)<value:
            lo=mid
        else:
            hi=mid
    return (lo+hi)/2


if __name__=="__main__":
    c,_ = certify(16,1,unit_carrier=True,initial_strain=True)
    assert c<Q(27,1000)
    rho = Q(1,200)+c/2048**2
    err = rho/Q(63,2)+Q(1,100000)
    assert err<Q(1,5000)
    print("strain correction per coupling squared, offset error at unit capacity",float(c),float(err))
    total = Q(385*900,16*2048**2)+Q(26*33*10**9,10**6*2048**2)+Q(33*10**9*2048**4,10**25)
    assert total+420*err < Q(35,100)
    print("corrected third reading error",float(total+420*err))
    for n in (1,2,10,100):
        for i in range(-40,41):
            offset = r*i/160
            v = carrier(3*r/2+offset)
            for sign in (-1,1):
                shift = estimate(v+sign*rho/n**2,n)
                assert abs(shift-offset)<=err/n**2
    print("endpoint and noisy offset checks",4*81*2)
