# What can the observer safely forget?

Experimental · [The wave reader](TRIPLES.md) · [Memory classes](forget_triples.py) · [Direct comparisons](observer_triples.py)

**One ordinary arithmetic reading is possible on the full triples. Other observations can require strictly more memory.** This follows from the familiar algebra represented by the three labels. The special question for the waves is when the labels survive reading, handoff and another operation.

## A zero that can have a visible square

Represent a triple by a polynomial a+bt+ct², use componentwise addition and discard all powers from t³ onward after multiplication. Let t denote (0,1,0).

| State | Triple | Ordinary reading |
|---|---|---:|
| Empty | (0,0,0) | 0 |
| t | (0,1,0) | 0 |
| t × t | (0,0,1) | 0 |
| (t × t) × t | (0,0,0) | 0 |

The last row describes composition of the labels. The [wave experiment](INTEGRAL.md) for a single pair does not by itself realize a second multiplication without a new preparation. Even all three labels being zero need not imply that the physical state is empty.

## Why only one ordinary view survives

Suppose a nonzero real-valued reading preserves addition and multiplication on integer triples. The reading of the identity must be 1, since multiplying by it fixes a nonzero answer. The reading of t has cube zero and hence is zero. Multiplication then sends t² to zero too. Additivity fixes the reading of every triple as a. Conversely this projection works. There is no continuity or linearity assumption.

This is a standard property of elements called nilpotents. A nonzero element can have a power equal to zero in this algebra. Its image under a map preserving multiplication and zero must vanish in the real numbers. The same argument works on a box of capacity at least one if the rules are required whenever the inputs and result are in the box. The products of the generators fit, and we can build every triple by coordinatewise additions staying in range.

The other two coefficients can carry arithmetic, including another product on special inputs. Neither defines a second ordinary scalar arithmetic on every triple.

## Which history matters later?

Suppose a future observer asks for just one coefficient after arbitrary additions and multiplications, with intermediate results kept as exact triples. Which part of the current triple has to survive? Take a current range from −N to N in each coordinate. Allow unbounded intermediate integers or sufficiently large working capacity.

| Future observation | Minimum retained information | Distinct states at N=4 |
|---|---|---:|
| Constant | a | 9 |
| Linear | a,b | 81 |
| Quadratic | a,b,c | 729 |

The coefficient through degree k depends only on the inputs through degree k. For necessity multiply by 1, t or t². Those tests bring any earlier coefficient to the observed degree. A fixed prediction state must distinguish every possible prefix. A lower bound of (2N+1)^(k+1) states follows and storing the prefix attains it for the current range. For a linear combination whose highest nonzero weight is at k, the same tests recover that prefix by triangular substitution.

For example t² is invisible forever to a constant or linear reader under these operations. A quadratic reader can see it immediately. Safe deletion therefore depends on future actions. It says nothing about whether a physical device can erase the information or how to implement that erasure reversibly.
