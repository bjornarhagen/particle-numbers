"""A counterexample to dropping the calibration chamber at unknown setting."""
from blind_comparison import words
from one_view import weight
from history_readback import exposure


if __name__=="__main__":
    x=words(14,5)["LLLLL"]
    y=words(30,4)["RRRR"]
    assert weight(x)==weight(y)
    a,b=exposure(x),exposure(y)
    assert all(s<=t for s,t in zip(a[:2],b[:2])) and a[2]>b[2]
    print("same weight, comparable two, incomparable three",weight(x),a,b)
