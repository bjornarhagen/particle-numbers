"""Use matched stock to expand a hidden split before sending the packet."""
from length_overlap import totals, original
from noisy_receipt import spaced
from order_capacity import start
from prepare_length import relabel
from whole_word import packet
from weight_cost import SIX


def allocate(x,n,L,g):
    i,a,b,c=x
    T=a+b
    base=(T-2**n+1)//2
    assert min(a,b)>=base
    var_a=a-base
    var_b=b-base
    used=(g-1)*(var_a+var_b)
    spare=2*base-used
    fixed_a=g*start(n,L)
    assert spare>=fixed_a
    return i,g*var_a+fixed_a,g*var_b+spare-fixed_a,c


def beta(n,L,g):
    return g*(2*start(n,L)+2**n-1)-totals(n)[1]


def adjust(i,j,L,g):
    v=beta(i+j,L,g)-(-1)**i*beta(j,L,g)-2**j*beta(i,L,g)
    assert v%2==0
    return v//2


if __name__=="__main__":
    for i,j,L,g in ((11,11,22,3),(11,12,23,1),(12,12,24,3)):
        delta=adjust(i,j,L,g)
        checks=0
        for a in range(2**i):
            for b in (0,2**(j-1),2**j-1):
                x=spaced(i,a,L,g)
                y=spaced(j,b,L,g)
                z=packet(SIX,x,y)
                r=packet(SIX,original(i,a),original(j,b))
                assert relabel(z,delta)==allocate(r,i+j,L,g)
                checks+=1
        print("lengths, g, correction, comparisons",i,j,g,delta,checks)
