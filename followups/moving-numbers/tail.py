"""Integer upper bounds for the continuum Taylor tail. No sampling of the solution."""
from fractions import Fraction as Q
import numpy as np

SCALE = 1 << 40


def up(a,d):
    return (a+d-1)//d


def caps(n):
    # Phi is even and decreasing away from the midpoint.
    def envelope(j):
        left,right = Q(j,n)-Q(1,2),Q(j+1,n)-Q(1,2)
        v = max(abs(left),abs(right))
        u = 0 if left<=0<=right else min(abs(left),abs(right))
        phi = (1-4*u*u)**2
        ang = max(abs(28*u*u-1),abs(28*v*v-1))
        bound = (1+2*v+3*ang/14)/4
        slope = 16*v*(1-4*u*u)*bound + phi*(2+12*v)/4
        return [int(-((-x*SCALE)//1)) for x in (phi,phi*bound,slope)]
    return np.array([envelope(j) for j in range(n)],dtype=object).T


def certify(n=12,k=2,r=16,*,unit_carrier=False,initial_strain=False):
    # Store |a_0|,...,|a_{k-1}|, sum_{j>=k} |a_j|/r^{j-k}.
    shape = (k+1,n,4*n)
    zero = np.zeros(shape,dtype=object)
    free = [zero.copy() for _ in range(5)]
    carrier,amp,slope = caps(n)
    free[0][0] = SCALE if unit_carrier else carrier[:,None]
    for start,i in ((0,1),(2*n,3)):
        free[i][0,:,start:start+n] = amp
        free[i+1][0,:,start:start+n] = slope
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
    i = np.arange(n)
    diag = a[0 if initial_strain else 5][k,i,4*n-1-i]
    return Q(int(diag.max()),SCALE*16**(k if initial_strain else k+1)),it


if __name__ == "__main__":
    for cells in (8,12,16):
        for k in (2,3):
            c,it = certify(cells,k)
            print("cells, tail power, iterations, coefficient",cells,2*k+2,it,c,f"{float(c):.6g}")
