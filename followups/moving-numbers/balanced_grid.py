"""Direct displacement evolution without any symbolic integrals."""
import numpy as np


def pulse(x, balanced):
    z = np.clip(x, 0, 1)
    return (4*z*(1-z))**2 * (1-2*z if balanced else 1)


def run(n, eps, a, b):
    grid = np.arange(-2*n, 3*n+1)/n
    z = np.zeros((3,len(grid)))
    prev = z.copy()
    for k in range(n+1):
        u,w,v = z
        v = v+pulse(grid+k/n,b)
        link = eps*w*v
        q = pulse(k/n-grid,a)[1:-1]+(u[2:]-u[:-2])*(n/2)-link[1:-1]
        nxt = np.zeros_like(z)
        nxt[:,1:-1] = z[:,2:] + z[:,:-2] - prev[:,1:-1]
        nxt[0,1:-1] -= (link[2:]-link[:-2])/(2*n)
        nxt[1,1:-1] += eps*v[1:-1]*q/n**2
        nxt[2,1:-1] += eps*w[1:-1]*q/n**2
        if k<n:
            prev,z = z,nxt
    p = -(nxt[1]-prev[1])*(n/2)
    return np.array([w[2*n], np.trapezoid(p[2*n:3*n+1], dx=1/n)])


def cubic(n,a,b):
    def normalized(e):
        return run(n,e,a,b)/e
    return (normalized(1/8)-normalized(1/16))*256/3


for a,b,w3,p3 in [(0,0,-152128/118243125,21484592/18091198125),
                   (0,1,-14152/2584456875,-84808/18091198125),
                   (1,0,-12752/70945875,12325328/68746552875),
                   (1,1,-64/34459425,512/280598175)]:
    c1,c2 = (cubic(n,a,b) for n in (128,256))
    exact = np.array([w3,p3])
    error = np.max(abs(c2/exact-1))
    print("balanced flags, relative error at 128 and 256",a,b,
          f"{np.max(abs(c1/exact-1)):.3g}", f"{error:.3g}")
    assert error < 0.01 and np.all(c2*exact>0)
