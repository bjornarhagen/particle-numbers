"""Verify collision families across multiplicities with integer arithmetic."""


def check(k,stock,l,h,a,b):
    i0,a0,h0=stock
    L=k*l+i0+a0
    H=k*h+h0
    assert 0<=a<b<=l and h>=0
    def j(x):
        y=k*x+a0
        return y*((y-1)*(L+H-2)+H*(L-4*H+3))
    assert j(a)==j(b),(k,stock,l,h,a,b)


for k in range(2,10001):
    check(k,(0,0,1),12*k*k+2*k-6,6*k*k-5*k-1,0,4*k*k-10*k+6)
    check(k,(1,0,1),4*k*k-5*k+5,k*k,0,k)
    check(k,(0,1,1),3,2,0,2)
print("29,997 lower-weight counterexamples")
for k,l,h,s in ((5,31,11,4),(10,17,9,7)):
    check(k,(0,0,2),l,h,0,s)
    print("exception",k,l,h,s)
for i0 in range(12):
    for a0 in range(12):
        for h0 in range(1,30,2):
            H=101+2*((i0+a0+1)%2)
            L=(3*H-1)//2
            assert (L-i0-a0)%2==0
            check(2,(i0,a0,h0),(L-i0-a0)//2,(H-h0)//2,0,(H+1-2*a0)//2)
print("doubling with odd heavy stock, 2,160 checks")
