"""Use mechanical momentum and the explicit curvature, with no canonical energy code."""
from math import pi
import numpy as np


def trajectory(gap,n):
    h=20.
    start=np.array([-4.,-4-gap,12., 1.,1.,-1., 0.,0.,0.,0.,0.])
    def k(r):
        return max(0,1-4*r*r)**3*(35/16)
    def flow(t,z):
        x,y,w,p,q,r,u0,u1,u,v,out=z
        # The fourth point has zero internal horizontal coordinate and free motion.
        A,B,C=k(x-w),k(y-w),k(2*t-pi*h-8-w)
        f=6*u*A*B
        return np.array([p,q,r,
                         -(x+4)/400+f*(q-r),
                         -(y+4+gap)/400-f*(p-r),
                         -(w-12)/400+f*(p-q),
                         v*A*(p-r),-.5*u*u*B*(q-r),
                         2*A*(p-r),3*u*B*(q-r),v*C*(2-r)])
    dt=2*pi*h/n
    z=start.copy()
    # Three-eighths Runge-Kutta rule
    for j in range(n):
        t=j*dt
        a=flow(t,z)
        b=flow(t+dt/3,z+dt*a/3)
        c=flow(t+2*dt/3,z+dt*(b-a/3))
        d=flow(t+dt,z+dt*(a-b+c))
        z+=dt*(a+3*b+3*c+d)/8
    return z[-1],max(abs(z[:-1]-start[:-1]))


if __name__=="__main__":
    for gap in (4,0):
        value,rest=trajectory(gap,40000)
        print("mechanical check",gap,"output %.9g residual %.7g"%(value,rest))
        if gap:
            assert abs(value-6)<1e-6 and rest<1e-5
        else:
            assert abs(value+.310876)<1e-5 and rest>19
