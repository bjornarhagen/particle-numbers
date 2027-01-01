"""Expand literal ordered encounters, retaining every emitted symbol."""
from itertools import product
from hidden_order import hit, I, A, B, read


def combine(x,y):
    out=[]
    for i in x:
        for j in y:
            if i=="I" or j=="I":
                out.append(j if i=="I" else i)
            else:
                out.extend(["I","B" if i=="A" else "A"])
    return "".join(out)


if __name__=="__main__":
    count=0
    for n in range(1,10):
        views=set()
        for word in product("AB",repeat=n):
            letters="I"
            packet=I
            for char in word:
                letters=combine(letters,char)
                packet=hit(packet,A if char=="A" else B)
            assert tuple(letters.count(t) for t in "IAB")==packet
            views.add(read(packet))
            count+=1
        assert len(views)==1
    print("literal encounter programs",count)
