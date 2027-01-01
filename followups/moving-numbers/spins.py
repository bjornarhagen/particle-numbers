"""Rational midpoint encounters. A and B are increments along the two rays."""
from fractions import Fraction as Q
from itertools import product


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def cross(a,b):
    x,y,z = a
    u,v,w = b
    return y*w-z*v,z*u-x*w,x*v-y*u


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def scale(k,a):
    return tuple(k*x for x in a)


def cell(a,b,k):
    d = scale(k*Q(1,2),add(a,scale(-1,b)))
    h = scale(k,cross(a,b))
    c = scale(1/(1+dot(d,d)),add(h,cross(d,h)))
    return add(a,c),add(b,c)


def collide(a,b,k):
    a,b = list(a),list(b)
    for i in range(len(a)):
        for j in range(len(b)):
            a[i],b[j] = cell(a[i],b[j],k)
    return a,b


def read(x,y,k):
    a,b = collide([(i,0,0) for i in x],[(0,j,0) for j in y],k)
    u,v = [tuple(sum(z[i] for z in stream) for i in range(3)) for stream in (a,b)]
    assert u[2]==v[2]
    return u,v


if __name__ == "__main__":
    k = Q(1,48)
    words = [w for n in range(5) for w in product((-1,1),repeat=n)]
    readings = {}
    worst = bits = 0
    for x,y in product(words, repeat=2):
        i,j = sum(x),sum(y)
        u,v = read(x,y,k)
        assert add(u,scale(-1,v)) == (i,-j,0)
        assert readings.setdefault((i,j),(u,v)) == (u,v)
        error = abs(u[2]/k-i*j)
        assert error <= k*k*abs(i*j)*(abs(i)+abs(j))**2/2
        worst = max(worst,error)
        bits = max(bits,*(Q(z).denominator.bit_length() for z in u+v))
    print("launch pairs, distinct signed inputs",len(words)**2,len(readings))
    print("largest product error and output denominator bits",f"{float(worst):.8f}",bits)
    full = read([1],[1],k)
    halves = read([Q(1,2)]*2,[1],k)
    assert full!=halves
    print("third components, one step and split step",full[0][2],halves[0][2])
