"""Independent characteristic grid. Advance every cell on a diagonal together."""
import numpy as np


def cross_grid(a, b, k):
    a, b = a.copy(), b.copy()
    n,m = len(a),len(b)
    idx = np.arange(n)
    for d in range(n+m-1):
        i = idx[max(0,d-m+1):min(n,d+1)]
        j = d-i
        x,y = a[i],b[j]
        diff = k*(x-y)/2
        src = k*np.cross(x,y)
        update = (src+np.cross(diff,src))/(1+(diff*diff).sum(axis=1,keepdims=True))
        a[i] += update
        b[j] += update
    return a,b


def packets(n):
    z = (np.arange(n)+0.5)/n
    p = (1-np.cos(2*np.pi*z))/n
    zig = p*(1+3*np.sin(2*np.pi*z))
    bal = 3*p*np.sin(2*np.pi*z)
    return p,zig,bal


if __name__ == "__main__":
    ex,ey,ez = np.eye(3)
    for n in (48,96,192,384):
        p,zig,bal = packets(n)
        results = []
        for f in (p,zig,bal):
            a,b = f[:,None]*ex, p[:,None]*ey
            u,v = cross_grid(a,b,.2)
            assert np.max(abs(np.linalg.norm(u,axis=1)-abs(f))) < 1e-14
            assert np.max(abs((u-a).sum(axis=0)-(v-b).sum(axis=0))) < 1e-13
            results.append(u[:,2].sum())
            if f is bal:
                assert np.max(abs(v-b)) < 1e-13
                assert abs(results[-1]) < 1e-13
                assert abs(u[:,2]).sum() > .25
        print("mesh and total third components",n,*(f"{x:.9f}" for x in results))
    assert max(abs(x-.1973125321) for x in results[:2]) < 3e-7
