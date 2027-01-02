"""Integer uniformization and rational error bounds for an absorbing event."""
from fractions import Fraction as F
from ring_one_time import graph, path_counts, launches
from ring_affinity import multiplier, dot, trial_bound, necessary


def bounds(seq,Q,t,rate=1):
    # At tick k success is seq[k]/(16 Q^k).
    a,b = (F(t)*(4+6*rate)).as_integer_ratio()
    length = len(seq)-1
    assert length*b>a
    den,num,power = 1,seq[0],1
    for k,c in enumerate(seq[1:],1):
        power *= a
        num = num*(b*k*Q)+c*power
        den = den*(b*k)+power
    # Both sums now have common scale length! b^length.
    # Omitted mass is bounded by last term times mu/(length+1-mu).
    rem = F(power*a,b*(length+1)-a)
    val = F(num,16*Q**length)
    assert 0<=val<=den
    return val/(den+rem),(val+rem)/(den+rem)


def certificate(n,settings,times,steps=180,rate=1):
    output = []
    for s in (0,1):
        g = graph(n,settings,s,rate)
        series = list(zip(*path_counts(g,steps)))
        output.append([[bounds(counts,g[2],t,rate) for t in times] for counts in series])
    return output


def compare(x,y):
    return y[0]-x[1],y[1]-x[0]


def costs(x,y):
    # Rounded-out event probabilities. Place both hypotheses as close as possible.
    if x[0]>y[1]:
        x,y = y,x
    assert x[1]<y[0]
    scale = 10**23
    a = F(1+int(scale*x[1]),scale)
    b = F(int(scale*y[0]),scale)
    assert 0<a<b<1
    p,r = (a,1-a),(b,1-b)
    lo,hi = multiplier(p,r)
    sufficient = trial_bound(max(dot(p,hi),dot(r,[1/u for u in lo])))
    # For a lower bound, use the farthest endpoints instead.
    c,d = F(int(scale*x[0]),scale),F(1+int(scale*y[1]),scale)
    assert 0<c<d<1
    return necessary((c,1-c),(d,1-d)),sufficient


if __name__=="__main__":
    err = F(1,100000)
    ts = [1,2-err,2,2+err,4,8]
    a,b = certificate(5,[launches(5)],ts,210)
    x,y = a[0],b[0]
    for t,i,j in zip(ts,x,y):
        lo,hi = compare(i,j)
        assert hi-lo<F(1,10**22)
        assert hi<0 if t<4 else lo>0
        print(t,"gap %.10g"%float(lo),"caps",*costs(i,j))
    left = (x[1][0],x[3][1])
    right = (y[1][0],y[3][1])
    print("timing tolerance",err,"robust gap",float(left[0]-right[1]),"caps",*costs(left,right))
