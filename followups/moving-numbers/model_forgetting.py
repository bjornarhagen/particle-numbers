"""When can the next operation remove every distinction within a packet fiber?"""
from integer_memory import ordered
from constant_family import totals
from mixing_reader import act


if __name__=="__main__":
    for c in range(1,9):
        t=totals(c,41)
        killed=[j for j in range(1,42) if c*t[j-1]==t[j]]
        assert killed==([2] if c==1 else [])
        T=ordered(c)
        for j in range(1,11):
            y=(c*t[j-1],0,t[j])
            x=[(5,a,8-a) for a in range(9)]
            assert len({act(T,z,y) for z in x})==(1 if j in killed else 9)
            assert len({act(T,y,z) for z in x})==(1 if j==1 else 9)
        print("emitted identities, annihilating right lengths",c,killed)
