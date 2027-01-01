"""One reference contact detects a one-site error. No external arithmetic decoder."""
from itertools import product
from polynomial import observe
from marked import readings


def protocol(a,b,degree,capacity,da=0,db=0):
    assert abs(da)<=1 and abs(db)<=1
    assert all(s is None or len(s)<=degree+1 for s in (a,b))
    d=max(3,degree+2)
    r=d+2*degree+4
    limit=r+d
    p=[0]*(limit+1)
    q=p.copy()
    if a is not None:
        p[:len(a)]=a
        p[r]=1
    if b is not None:
        q[0]=q[r+d]=1
        q[d:d+len(b)]=b
    _,row=observe(p,q,limit,capacity+2,offset=db,shift=da)
    places=[k for k in range(r-1,r+2) if row[k]]
    if len(places)!=1 or row[places[0]]!=1:
        return None
    z=places[0]-r
    assert row[2*r+d+z]==1
    return row[r+d+z:r+d+z+degree+1],row[d+z:d+z+2*degree+1],1


def multiply(p,q):
    # Independent conventional control, never called by the protocol.
    z=[0]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            z[i+j]+=x*y
    return z


def main():
    cases=[None,[0,0],[1,0],[0,1],[1,1],[2,1]]
    yes=no=0
    for a,b,da,db in product(cases,cases,(-1,0,1),(-1,0,1)):
        out=protocol(a,b,1,3,da,db)
        if a is None or b is None or (da-db)%2!=0:
            assert out is None
            no+=1
        else:
            assert out==([x+y for x,y in zip(a,b)],multiply(a,b),1)
            yes+=1
    print("degree one valid",yes,"rejected",no)
    count=0
    for a,b,da,db in product(range(4),range(4),(-1,0,1),(-1,0,1)):
        out=protocol([a],[b],0,3,da,db)
        assert out==(None if (da-db)%2 else ([a+b],[a*b],1))
        count+=1
    print("degree zero cases",count)
    for da,db in [(0,0),(0,-1),(-1,1),(1,1)]:
        y=protocol([2],[1,1,1],2,3,da,db)
        print("shifts",da,db,"answers",None if y is None else readings(y,-2))


if __name__=="__main__":
    main()
