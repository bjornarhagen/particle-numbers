"""Adversarial local faults and amplification of a single value error."""
from fractions import Fraction as Q


if __name__=="__main__":
    for m in range(1,9):
        a=(1-Q(1,1024))**(2**m)
        assert Q(2**m,2048)<=1-a<=Q(2**m,1024)
        if m in (1,4,8):
            print("level and value error",m,round(float(1-a),7))
    d=Q(1,2)
    r=Q(1,40)
    e=Q(1,50)
    c=Q(8,5)
    count=0
    for k in range(19):
        z=Q(6+k,24)
        for j in range(16):
            x,y,p,q=[1 if j>>m&1 else -1 for m in range(4)]
            g=(1-e)*c*(2-c*(z+x*r))
            a=g*(z+y*r)+p*e
            b=g*(z+x*r)+q*e
            assert d<=b<=1 and abs(a/b-1)<=(2*r*g+2*e)/d
            count+=1
    print("error corners",count)
