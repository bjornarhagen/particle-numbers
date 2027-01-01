"""Continuous contacts, reversed actions, recoil and spread controls."""
from fractions import Fraction as Q
from partial_mark import forward
from stream_mark import pass_gate


if __name__=="__main__":
    # Uniform simultaneous forward profiles on [0,1].
    # Integrate u'=2, w'=1, v'=3u, z'=w, p'=v, c'=z by midpoint.
    for n in (16,64,256,1024):
        h=1/n
        u=w=v=z=p=c=0.
        for j in range(n):
            p+=h*(v+h*3*u/2)
            c+=h*(z+h*w/2)
            v+=3*h*(u+h)
            z+=h*(w+h/2)
            u+=2*h
            w+=h
        assert abs(c-1/6)<1/n**2 and abs(p-1)<2/n**2
        print(n,round(p,8),round(c,8))
    # Each cumulative mass stays between zero and the lobe's assigned mass.
    # Reverse A before B, then repeat in forward order before the other A arrives.
    data=[("a",Q(1,2),4),("b",1,3),("a",-Q(1,2),4),("b",-1,3),
          ("a",Q(1,2),4),("b",1,3),("c",1,0),("a",Q(1,2),-4)]
    assert forward(data)==(12,1)
    print("reversal and repetition, true zero, observed",forward(data))
    # A spread working blank with zero means. Only one lobe receives A.
    # B touches one before C copies both. No amplitudes are supplied by A.
    w=[(Q(1,2),1,0,0,0),(Q(1,2),-1,0,0,0)]
    a=[(1,0,0,0,0)]
    b=[(1,0,2,0,0)]
    a,w0=pass_gate(a,w[:1],"a")
    b,w0=pass_gate(b,w0,"b")
    w0,c=pass_gate(w0,[(1,0,0,0,0)],"out")
    # Complete the other lobe's B only after C. The partial reading is biased.
    _,c=pass_gate(w[1:],c,"out")
    assert c[0][2]==1 and c[0][4]==Q(1,2)
    print("partial nonpoint blank",c[0][2],c[0][4])
