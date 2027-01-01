"""Full canonical particle model. Each row of state is x,p,u,v, all masses one."""
import numpy as np


def kernel(r):
    # Unit integral on [-1/2,1/2]. Two continuous derivatives.
    a=max(0.,1-4*r*r)
    return (35/16)*a**3,-(105/2)*r*a**2


def generator(z,j,i,kind,sign):
    y=z[j,3]
    u,v=z[i,2:]
    if kind=="horizontal":
        h,du,dv=v,0,1
    elif kind=="vertical":
        h,du,dv=-u,-1,0
    elif kind=="shear":
        h,du,dv=-u*u/2,-u,0
    else:
        raise ValueError(kind)
    return sign*y*h,sign*h,sign*y*du,sign*y*dv


def evaluate(z,origins,h,wires):
    # Last row is the straight output port. Each wire is driver, target,
    # signed longitudinal orientation, generator name and arithmetic sign.
    pi=z[:,1].copy()
    data=[]
    for j,i,s,kind,sign in wires:
        r=s*(z[j,0]-z[i,0])
        if abs(r)>=.5:
            continue
        k,kp=kernel(r)
        g,gy,gu,gv=generator(z,j,i,kind,sign)
        pi[j]+=s*k*g
        pi[i]-=s*k*g
        data.append((j,i,s,g,gy,gu,gv,k,kp))
    force=np.zeros_like(z)
    offset=z[:-1,0]-origins
    energy=.5*(pi@pi+offset@offset/h**2)
    force[:,0]=pi
    force[:-1,1]=-offset/h**2
    for j,i,s,g,gy,gu,gv,k,kp in data:
        speed=pi[j]-pi[i]
        force[j,1]-=kp*g*speed
        force[i,1]+=kp*g*speed
        rate=s*k*speed
        force[j,2]+=rate*gy
        force[i,2]+=rate*gv
        force[i,3]-=rate*gu
    return energy,force


if __name__=="__main__":
    rng=np.random.default_rng(205)
    worst=0.
    for _ in range(40):
        z=rng.uniform(-1,1,(4,4))
        z[:,0]*=.21
        args=(np.zeros(3),20.,[(0,2,1,"horizontal",1),(1,2,1,"shear",1),(2,3,-1,"vertical",1)])
        energy,f=evaluate(z,*args)
        assert energy>=0
        grad=np.column_stack((-f[:,1],f[:,0],-f[:,3],f[:,2]))
        for r in range(4):
            for c in range(4):
                dz=np.zeros_like(z)
                dz[r,c]=1e-6
                diff=(evaluate(z+dz,*args)[0]-evaluate(z-dz,*args)[0])/2e-6
                worst=max(worst,abs(grad[r,c]-diff))
    assert worst<2e-7
    print("640 derivatives, maximum absolute discrepancy %.3g"%worst)
