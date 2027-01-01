"""Check arbitrary componentwise losses by maxima and check one wrong label separately."""
from order_capacity import encode
from prepare_length import receive, relabel


if __name__=="__main__":
    packets=[encode(n,z,8) for n in range(5,9) for z in range(2**n)]
    ambiguous=aliases=0
    for x in packets:
        # Every strict subpacket is <= x, so another accepted vector would appear here.
        ambiguous+=sum(y!=x and all(a<=b for a,b in zip(y,x)) for y in packets)
        aliases+=int(receive(relabel(x,1),5,8) is not None)
    assert ambiguous==0 and aliases==476
    print("arbitrary loss ambiguities, one-label aliases",ambiguous,aliases)
