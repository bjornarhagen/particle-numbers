"""Study 264. Exact projection in orthogonal frames with a diagonal metric."""
import csv
from fractions import Fraction as F


class C:
    """Complex coefficients with rational components."""
    def __init__(self,x=0,y=0):
        self.x,self.y = F(x),F(y)

    def __add__(self,b):
        if not isinstance(b,C):
            b = C(b)
        return C(self.x+b.x,self.y+b.y)
    __radd__ = __add__

    def __neg__(self):
        return C(-self.x,-self.y)

    def __sub__(self,b):
        return self+-b

    def __rsub__(self,b):
        return -self+b

    def __mul__(self,b):
        if isinstance(b,C):
            return C(self.x*b.x-self.y*b.y,self.y*b.x+self.x*b.y)
        return C(self.x*b,self.y*b)
    __rmul__ = __mul__

    def __truediv__(self,b):
        return self*(F(1)/b)

    def conj(self):
        return C(self.x,-self.y)

    def norm(self):
        return self.x*self.x+self.y*self.y


I = C(0,1)
CASES,CONTROLS = [],[]


def bracket(a,b):
    return a.x*b.y-a.y*b.x


def field(a,b,c,d,e,f):
    return ((a,d,e),(d,b,f),(e,f,c))


def entry(M,x,y):
    return sum(a*b*z for a,row in zip(x,M) for b,z in zip(y,row))


def disc(M,target):
    x,y,r = target
    u,v = (-y,x,0),(-r,0,x)
    a,b,c = entry(M,u,u),entry(M,v,v),entry(M,u,v)
    return bracket(a,c)*bracket(c,b)-bracket(a,b)**2/4


def scores(pair,target):
    return tuple(disc(M,target) for M in pair)


def sectors(M,n,g):
    x,y,z = n
    if x==0:
        e,v = (1,0,0),(0,g*z,-y)
    else:
        assert y==0
        e,v = (g*z,0,-x),(0,1,0)
    E,V,N = (a*a+b*b+g*c*c for a,b,c in (e,v,n))
    assert E*V==g*N and E*V>0
    p = (entry(M,e,e)/E-entry(M,v,v)/V)/2
    q = entry(M,e,v)
    a,b,r = entry(M,e,n),entry(M,v,n),entry(M,n,n)/(-2*N)
    assert (entry(M,e,e)/E+entry(M,v,v)/V-2*r).norm()==0
    return (6*r.norm(),2*(a.norm()/E+b.norm()/V)/N,4*bracket(a,b)/N,
            2*(p.norm()+q.norm()/(E*V)),4*bracket(p,q))


def certify(name,p,target,d,g,pair,steps,control,expect,explain):
    x,y,r = target
    a,b = scores(pair,target)
    good = a*b<0
    m,n = control
    CONTROLS.append(dict(name=name,steps=steps,success=int(good),test=explain,
                         left=m,right=n,passes=int(expect)))
    if not good:
        return
    for axis,normal in enumerate(((0,1,0),(0,0,1),(0,3,4),d)):
        u,v = [sectors(M,normal,g) for M in pair]
        assert u==v
        assert u[0]+u[1]+u[3]>0
        CASES.append(dict(name=name,p=p,x=x,y=y,r=r,axis=axis,left=a,right=b,
                          zero=u[0],sum1=u[1],split1=u[2],sum2=u[3],split2=u[4]))


def ordinary():
    targets = [(1,2,1),(1,2,2),(1,2,3),(3,4,1),(1,-1,1),(2,-1,-4)]
    for i,d in enumerate(((3,0,4),(1,0,0))):
        for j,target in enumerate(targets+[(3,4,5)]):
            x,y,r = target
            strength = 4/sum(abs(F((x+eta*y)**2,r*r)-1) for eta in (1,-1))
            def make(k):
                return tuple(field(I-a*k,-I,C(a*k),C(1),C(),C()) for a in (1,-1))
            pair = make(strength)
            name = f"ordinary{i}_{j}"
            if j==len(targets):
                a,b = scores(pair,target)
                CONTROLS.append(dict(name=name,steps=0,success="",test="nodal",
                                     left=a,right=b,passes=int(a*b==0)))
            else:
                ctrl = scores(make(strength/4),target)
                certify(name,"",target,d,F(1),pair,0,ctrl,min(ctrl)>0,"quarter")


def make_pair(p,h,k,L,eps=1,drop=False):
    delta = 2*p-1
    h,k,L = F(h),F(k),F(L)
    J = L*C(1,k/h)
    t = I*eps/(3*p*p)
    M = field(p*J+(5*p-2)*t,-delta*J-(4*p-1)*t,
              p*(1-p)*(1-p)*(t-J),-delta*L/h+eps*I*C(h,k)/p,
              C(int(not drop)),C() if drop else C(h,k))
    N = tuple(tuple(z.conj()*(1 if (i==0)==(j==0) else -1)
                    for j,z in enumerate(row)) for i,row in enumerate(M))
    return M,N


def tilted(name,p,target):
    x,y,r = target
    if y:
        def make(step,control=False):
            return make_pair(p,2**step,0,0,drop=control)
        explain = "drop"
    elif p!=F(1,4):
        def make(step,control=False):
            return make_pair(p,1,1,0,F(1,2**step) if not control else 0)
        explain = "eps0"
    elif r!=-p:
        def make(step,control=False):
            return make_pair(p,F(1,2),0,F(1,2**step) if not control else 0)
        explain = "L0"
    else:
        def make(step,control=False):
            return make_pair(p,F(3,2),0 if control else F(-57,128),-2)
        explain = "k0"
    for step in range(1 if explain=="k0" else 21):
        pair = make(step)
        a,b = scores(pair,target)
        if a*b<0:
            break
    ctrl = scores(make(step,True),target)
    ok = min(ctrl)>0 if explain=="k0" else ctrl==(0,0)
    certify(name,p,target,(1-p,0,1),p*(1-p),pair,step,ctrl,ok,explain)


def main():
    ordinary()
    pvals = "1/17 1/5 1/4 1/3 1/2 4/5 16/17"
    radii = "20/17 2 0 2/3 5/2 2 20/17"
    for i,(p,r) in enumerate(zip(map(F,pvals.split()),map(F,radii.split()))):
        tilted(f"flat{i}",p,(3,4,0))
        if r:
            t = (1,1,r) if p==F(1,3) else (3,4,r)
            assert r*r==p*(1-p)*(t[0]**2+t[1]**2)
            tilted(f"cone{i}",p,t)
        for j,q in enumerate((-2,-1,F(-1,2),F(1,2),2)):
            tilted(f"side{i}_{j}",p,(1,0,p*q))
    for file,rows in (("cases",CASES),("controls",CONTROLS)):
        with open(file+".csv","w",newline="") as handle:
            writer = csv.DictWriter(handle,rows[0],lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__=="__main__":
    main()
