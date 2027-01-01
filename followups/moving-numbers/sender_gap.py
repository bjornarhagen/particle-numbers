"""A uniform positive envelope on a larger rectangle for mobile input pulses."""
from fractions import Fraction as Q
import numpy as np
from tail import SCALE, up


def envelope(n=16,k=2,r=16):
    # Absolute amplitudes ≤1 and slopes ≤5, larger than the prepared pulses.
    assert n%2==0 and 0<=k<=2
    shape = (k+1,n,5*n)
    zero = np.zeros(shape,dtype=object)
    free = [zero.copy() for _ in range(5)]
    free[0][0] = SCALE
    for start,i in ((0,1),(2*n,3)):
        free[i][0,:,start:start+3*n//2] = SCALE
        free[i+1][0,:,start:start+3*n//2] = 5*SCALE
    f,g,gp,h,hp = free

    def mul(a,b):
        out = zero.copy()
        for i in range(k+1):
            for j in range(k+1):
                m = min(i+j,k)
                out[m] += up(a[i]*b[j],SCALE*r**(i+j-m))
        return out

    def shift(a):
        out = zero.copy()
        out[1:] = a[:-1]
        out[k] += up(a[k],r)
        return out

    def integrate(a,axis):
        return up(np.cumsum(a,axis=axis),n)

    def rays(a):
        return integrate(a,1)+integrate(a,2)

    def cone(a):
        return integrate(integrate(a,1),2)

    def step(state):
        q,b,u,v,vt,d,w,z,zt = state
        T,H = mul(v,q),mul(z,b)
        first = mul(v,b)+mul(u,vt)
        second = mul(z,d)+mul(w,zt)
        react = shift(mul(u,q))
        load = shift(shift(mul(w,b)))
        return (f+shift(rays(first)),rays(T)+shift(rays(second)),
                cone(T)+shift(rays(mul(w,z))),g+cone(react),gp+rays(react),
                rays(H),cone(H),h+cone(load),hp+rays(load))

    a = [zero]*9
    for it in range(1,80):
        b = step(a)
        if all(np.array_equal(x,y) for x,y in zip(a,b)):
            break
        assert max(x.max() for x in b) < SCALE*10**7
        a = b
    else:
        raise AssertionError("no certificate")
    assert all(np.all(x>=y) for x,y in zip(a,step(a)))
    return Q(int(a[5][k].max()),SCALE*16**(k+1)),it


if __name__ == "__main__":
    for k in (0,1,2):
        c,it=envelope(k=k)
        print("degree, iterations and uniform bound",k,it,c,float(c))
        assert c<[Q(53,100),Q(29,100),Q(87,1000)][k]
    cost=(4400000000*Q(87,1000)+1)/2**36
    assert cost < Q(56,10000)
    assert Q(28,60)+Q(98,3600)+cost<Q(1,2)
    assert Q(28,55)-cost>Q(1,2)
    print("all-order error beyond translated labels",float(cost))
