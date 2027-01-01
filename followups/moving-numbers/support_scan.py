"""All admissible products by shifted supports, independent of the prefix encoding."""
from fractions import Fraction as Q


def scan():
    values=[sum(4**(10-i) for i in range(11) if (a>>i)&1) for a in range(2048)]
    count=worst=0
    for a in range(2048):
        shifts=[j+1 for j in range(11) if (a>>j)&1]
        for b in range(a+1):
            v=0
            for j in shifts:
                term=(b<<j)&2047
                if v&term:
                    break
                v|=term
            else:
                count+=1
                worst=max(worst,values[a]*values[b]-values[v]*4**11)
    return count,Q(worst,4**10)


if __name__=="__main__":
    count,worst=scan()
    assert count==186797 and worst==Q(5417561,4**10)<Q(31,6)
    print("eligible products, worst scaled defect",count,worst)
