"""Compare two words by swapping labels in the second packet and pairing."""
from itertools import product
from weight_cost import SIX
from whole_word import packet


def swap(x):
    i,a,b,c=x
    return i,b,a,c


def compare(x,y):
    a,b=x[1]+y[2],x[2]+y[1]
    d=min(a,b)
    return (a-d,b-d,d)


def code(word):
    z=0
    for i,letter in enumerate(word):
        z=2*z+int(letter=="AB"[i%2])
    return z


if __name__=="__main__":
    E=SIX[0]
    for x,y in product(E,repeat=2):
        assert swap(packet(SIX,x,y))==packet(SIX,swap(x),swap(y))
    words={"":E[0]}
    for n in range(1,13):
        words={s+y:packet(SIX,x,z) for s,x in words.items() for y,z in zip("AB",E[1:3])}
        ordered=sorted(words,key=code)
        for s in ordered:
            x=words[s]
            assert (x[1]>x[2])==(s[0]=="A")
            assert compare(x,x)[:2]==(0,0)
        for s,t in zip(ordered,ordered[1:]):
            assert compare(words[s],words[t])[:2]==(0,2)
        if n<=7:
            for s,t in product(ordered,repeat=2):
                a,b,d=compare(words[s],words[t])
                assert a*b==0 and a-b==2*(code(s)-code(t))
                assert a+b+2*d==sum(words[s][1:3])+sum(words[t][1:3])
    print("all pairs through seven, all neighbors and self-tests through twelve")
    print("dimer count for two equal length-twelve words",compare(x,x)[2])
