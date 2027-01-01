# How many histories survive inside one number?

Experimental · [Particle law](HIDDEN_ORDER.md) · [Write a target state](fibonacci_memory.py) · [Enumerate all short words](literal_memory.py)

**Twelve inputs of equal value give one numerical answer and 145 different final packets.** Each has 89 copies of I and a total of 144 copies of A and B. The number of A particles can be anything from zero through 144. A single species counter tells which packet we have.

## Exactly how much survives

In the [ordered collision law](HIDDEN_ORDER.md), start with a letter A or B, then multiply on the right by one fresh letter at a time. Let F₀=0, F₁=1 and Fⱼ=Fⱼ₋₁+Fⱼ₋₂. Every length n≥1 gives scalar φⁿ. Its packet must have Fₙ₋₁ identities and Fₙ nonidentities. This follows either by multiplication or by expanding φⁿ and using the irrationality of φ. Any parenthesization has the same two totals.

Let aⱼ count copies of A after j letters in the specified left-to-right evaluation. The next A particles come from all previous B particles, plus one per identity when the new letter is A.

    aⱼ = Fⱼ₋₁ − aⱼ₋₁ + Fⱼ₋₂ · [letter j is A],     j≥2.

The first letter gives either zero or one. If the previous counts fill their range, appending B fills 0 through Fⱼ₋₁, and appending A fills Fⱼ₋₂ through Fⱼ. The ranges overlap. Induction proves that the upper bound of Fₙ+1 packets is attained even with this one fixed grouping.

The proof supplies a writer. Given a target a at length j, append B if a≤Fⱼ₋₁ and recurse with Fⱼ₋₁−a. Otherwise append A and recurse with Fⱼ−a. At length one pick A for one and B for zero. The verifier checks every target through length sixteen. The separate replay emits individual particles from each input word through length twelve.

## What it costs

| Inputs | Possible words | Packets | Particles per packet |
| ---: | ---: | ---: | ---: |
| 3 | 8 | 3 | 3 |
| 6 | 64 | 9 | 13 |
| 12 | 4,096 | 145 | 233 |
| 16 | 65,536 | 988 | 1,597 |

The logarithm base two of the packet count grows by about 0.694 bits per input in the limit, since Fₙ=(φⁿ−(1−φ)ⁿ)/√5 by the recurrence. This is the ideal capacity with chosen messages and exact counts. The original word is generally lost. At length twelve the least and most common packets have two and 48 preimages. The second letter never matters.

The collision table forces the recurrence. No Fibonacci list was used to choose its entries. Our writer does use the recurrence, and an ordinary counter can simulate the process with only linearly many bits. A literal implementation needs exponentially many particles. This is a way of separating two observations on the same packet, with no computational advantage established.
