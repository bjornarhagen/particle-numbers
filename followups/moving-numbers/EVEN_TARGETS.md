# The exact price of arbitrary pairing

Experimental theorem for a restricted model · [Search](UNSCHEDULED_SUMS.md) · [Upper bound](SIGNAL_COST.md) · [Verifier](even_targets.py) · [Control](merge_forests.py)

**For T identical inputs, the minimum number of active types is the position of the highest set bit of T, counting from zero, plus the number of set bits.** In particular detecting 1,023 units requires 19 types. Detecting 1,024 needs only 11. The input count alone does not predict the cost.

## Scope of the claim

A fixed collection of rules operates on an unordered multiset with no auxiliary stock. Every move consumes two active tokens and returns one active token. Inert waste is permitted. A token type may include a location. A distinguished active type signals success. It must never appear on fewer than T inputs and must appear on every maximal run at T. The input type and signal both count. For T=1 the input itself can be the signal. There are no absence tests, additional clocks, external controllers or unary relabelings.

The rules can choose among multiple outputs and even use arbitrary names for types. No integer value for an intermediate token is assumed. Our theorem does not extend automatically to [general population protocols](https://arxiv.org/abs/2110.12452), where a meeting can return two active participants. The [binary construction](SIGNAL_COST.md) attains the stated size. The issue is necessity.

## Step 1. The number of leaves becomes a value

Draw the ancestry of the first signal as a binary tree. Every leaf is one original input. The tree must contain all T leaves, since otherwise its contacts would already produce the signal on fewer inputs.

In this tree, two nodes of the same type must contain the same number of leaves. If one had fewer, replace the larger subtree by a copy of the smaller one. It provides exactly the type required by the next contact. Replaying the resulting smaller tree would signal early. This argument also works for a descendant replacing its ancestor.

Thus distinct subtree sizes force distinct active types on any successful run.

## Step 2. Force an awkward beginning

Deliver all inputs. Repeatedly pair as many identical units as possible, choosing one common output for all these pairs. Do the same at the next size. Stop just before a missing doubling rule, or when the current group has a single token. These choices are a legal finite prefix, so they must still allow success.

Write d=2ʲ for the last size reached. At this point we have seen j+1 sizes, namely the powers from one through d. The remaining forest consists of

* Q=floor(T/d) identical tokens of size d
* s smaller tokens, one for each set bit of the remainder T−Qd.

If Q is greater than one, the pair of identical size-d tokens has no rule. In particular if there are no smaller tokens either, the process is stuck and the proposed system cannot be correct.

## Step 3. Every remaining merge needs a fresh size

Every new internal node must use at least one of the smaller tokens. A subtree built entirely from the size-d tokens would have to begin by combining two of them.

Its size modulo d is therefore a nonzero subset sum of distinct smaller powers of two. Disjoint new nodes use disjoint nonempty subsets, with different binary sums. Nested nodes have strictly increasing sizes. No two new nodes can have equal size. No new node has a size seen in step 2 either. A node containing d exceeds it, while one built only from smaller tokens contains at least two distinct powers.

There are Q+s−1 new merges. Adding the earlier sizes forces at least j+Q+s types. But

    floor(log₂ T) + popcount(T) = j + floor(log₂ Q) + popcount(Q) + s
                               ≤ j + Q + s.

Here popcount means the number of ones in the binary expansion. The inequality follows by induction using the even and odd cases. For Q=1 there is equality. For Q=2m the middle two terms involving Q are one more than for m. For Q=2m+1 they are two more. Both are strictly less than Q once Q≥4.

This proves the formula for all T. Doubling a target adds one type. Doubling and adding one adds two. The verifier compares the formula to the small search. The audit independently tries 37,649 residual merge orders from 101 small forests, checking that every new size is fresh. These finite tests complement the argument above.

## Interpretation

The construction was originally designed around binary carries. The lower bound derives the same price from the freedom to choose partners in any order. A scheduled plan is cheaper at some thresholds. Conversely a specially prepared controller or a nonidentical starting population changes the question. No claim of priority is made.
