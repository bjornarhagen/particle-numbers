# Ordinary arithmetic hides the order of particle collisions

Experimental · [Unfiltered grouping](DROP_ASSOCIATIVITY.md) · [Exact packet tests](hidden_order.py) · [Literal collisions](literal_hits.py) · [Memory](FIBONACCI_MEMORY.md)

**Three copies of the same particle can give two different packets with exactly the same ordinary number.** One extra count sees how they were grouped. The ordinary reading of every future sum and product remains identical if the later gates only use that reading to compare answers.

## The rule

Take the first noncommutative survivor of the binary census in lexicographic order on the twelve coefficients. An I particle is an identity. For the other four ordered pairs use this table.

| Left then right | A | B |
| --- | --- | --- |
| A | I+B | I+B |
| B | I+A | I+A |

Each cross-packet pair contributes its listed symbols to a new packet. Addition pools particles. A and B always release one I and the opposite of the left particle when they hit a nonidentity partner. There are no real-valued weights in this program.

## Find the ordinary reading

Let I count as one. Any nonnegative arithmetic view assigns positive weights a,b to A,B because their squares include I. Since AA=AB, we need a=b. Then a²=1+a, so a is the golden ratio φ. Conversely the table verifies all products with this choice. The signed conjugate (1−√5)/2 also works if negative species weights are acceptable.

Write a packet as (p,t,h), where p counts I, t counts all nonidentity particles and h counts A minus B. Ordinary value is p+φt. A packet product has the exact coordinates

    (p,t,h) times (q,u,k)
       = (pq+tu, pu+tq+tu, pk+(q−u)h).

The first two entries are precisely ordinary multiplication with φ²=1+φ. The third carries information that multiplication of the ordinary numbers removes. For integer counts the irrationality of φ makes p,t unique given the exact value. It does not fix h.

## Two comparisons

* AB gives I+B. BA gives I+A. Their ordinary value is 1+φ. Their signed differences are −1 and 1.
* (AA)A gives I+2A. A(AA) gives I+A+B. Their ordinary value is 1+2φ. Their differences are 2 and zero. No input changed.

The exact code checks 4,096 pairs of packets, and a separate program constructs the emitted strings for 1,022 input words. The [memory calculation](FIBONACCI_MEMORY.md) counts how many different splits can occur. The scalar view is a valid arithmetic quotient here. This supplies no shortcut for the underlying pair count or evidence of a fundamental role for φ in nature.
