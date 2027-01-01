"""Check preservation of the weighted canonical two-form and the inverse."""
from fractions import Fraction as Q
from itertools import product
from driver_recoil import interact


if __name__=="__main__":
    m,n=Q(1,3),Q(3,5)
    count=0
    for u,y,mode in product(range(-3,4),range(-3,4),("horizontal","vertical","shear")):
        def apply(z):
            a,b=interact([(m,z[0],z[1])],[(n,z[2],z[3])],mode,1)
            return [*a[0][1:],*b[0][1:]]
        at=[1,y,u,-2]
        cols=[]
        for j in range(4):
            # Centered differences are exact on these degree-two maps.
            plus=apply([v+int(i==j) for i,v in enumerate(at)])
            minus=apply([v-int(i==j) for i,v in enumerate(at)])
            cols.append([(p-q)*Q(1,2) for p,q in zip(plus,minus)])
        def form(p,q):
            return m*(p[0]*q[1]-p[1]*q[0])+n*(p[2]*q[3]-p[3]*q[2])
        for i,j in product(range(4),repeat=2):
            expected={(0,1):m,(1,0):-m,(2,3):n,(3,2):-n}.get((i,j),0)
            assert form(cols[i],cols[j])==expected
        x,v,r,s=apply(at)
        a,b=interact([(m,x,v)],[(n,r,s)],mode,-1)
        assert [*a[0][1:],*b[0][1:]]==at
        count+=1
    print("weighted canonical and inverse checks",count)
