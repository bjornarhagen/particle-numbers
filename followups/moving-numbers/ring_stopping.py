"""When can a stopping rule conceal the full histogram?"""
from fractions import Fraction as F
from ring_histogram_clock import histogram


def stopping_range(rows):
    early,late=rows
    lo=max(z[1] for z in early[1:])
    hi=min(z[0] for z in late[1:])
    assert lo<hi
    q=(lo+hi)/2
    # Each formula uses the actual probabilities. Report a surrounding interval.
    def chance(a,b):
        assert a[1]<q<b[0]
        return (q-a[1])/(b[1]-a[1]),(q-a[0])/(b[0]-a[0])
    return q,late[0],[chance(a,b) for a,b in zip(early[1:],late[1:])]


if __name__=="__main__":
    for t in (8,16,32):
        q,z,params=stopping_range(histogram(32,4,16,[6*(t-1),6*(t+1)]))
        assert all(0<lo<hi<1 and hi-lo<F(1,10**7) for lo,hi in params)
        print(t,"matched histogram 1,2,3",float(q),float(1-q-z[0]),float(z[0]),
              "late probabilities",*[float(x) for x,y in params])
