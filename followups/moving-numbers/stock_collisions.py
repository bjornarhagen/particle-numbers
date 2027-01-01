"""Produce indistinguishable branch inputs using actual products."""
from itertools import product
from blind_comparison import BINARY, mul, diff, words
from stock_minimum import budget_two


if __name__=="__main__":
    xs=words(2,2)
    count=0
    for r in sorted(budget_two()):
        for left in product(range(3),repeat=4):
            outputs=[diff(mul(mul(left,x),r)) for x in xs.values()]
            assert len(set(outputs))<len(xs)
            count+=1
    print("left and right pairs with a collision",count)
