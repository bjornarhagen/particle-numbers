# A packet that remembers the whole word

Experimental construction · [Three readings](THREE_READINGS.md) · [All short words](whole_word.py) · [Independent emission test](literal_words.py)

**Every A/B string gives a different packet, in any grouping. Yet every real arithmetic reading of that packet sees only the length.** This is an explicit constructed example. Binary positional storage is the mechanism. There is no evidence of compression or of a natural process choosing the table.

## The collision program

Every cross-pair produces a packet. Pooling adds packets. The identity I is unchanged. In the table, 4213 means 4I+2A+B+3C.

| Left times right | A | B | C |
| --- | --- | --- | --- |
| A | 4213 | 4303 | 2025 |
| B | 4033 | 4123 | 2205 |
| C | 2115 | 2115 | 4224 |

Use these rows as four ways to inspect the counts in I,A,B,C order.

| Coordinate | I | A | B | C |
| --- | ---: | ---: | ---: | ---: |
| w | 1 | 7 | 7 | 8 |
| u | 1 | −1 | −1 | 0 |
| v | 1 | 2 | 2 | −2 |
| h | 0 | 1 | −1 | 0 |

The determinant is 80. On all sixteen pairs the first three readings multiply and the fourth obeys h(xy)=u(x)h(y)+h(x)v(y). By bilinearity and invertibility this proves associativity, as these are [scalar and triangular matrix products](THREE_READINGS.md). There are exactly three real unital arithmetic readings and only w is strictly positive.

For instance AB gives 4I+3A+3C. BA gives 4I+3B+3C. Both read 49, 1 and 4, respectively. The A minus B count is 3 or −3.

## Decode without a log of earlier operations

Write σⱼ=1 for A and −1 for B. After n letters the readings are

    (w,u,v) = (7ⁿ, (−1)ⁿ, 2ⁿ)
    h = Σⱼ (−1)ʲ⁻¹ σⱼ 2ⁿ⁻ʲ      for j from 1 through n.

The formula follows by appending one letter, which doubles h and adds its sign times the current u. Consequently z=(h+2ⁿ−1)/2 has n binary digits, allowing leading zeros. Digit j is one if (−1)ʲ⁻¹σⱼ=1 and zero otherwise. Reverse the alternating signs to recover the word. The length is supplied by the word protocol or can be recovered from v. Decoding uses ordinary integer operations. A device restricted to the three arithmetic readings can never recover the order.

This is closely related to the upper triangular encodings in [Paul Bell's thesis, §2.2.1](https://www.csc.liv.ac.uk/research/techreports/tr2008/ulcs-08-005.pdf#page=35). The alternating signs are a reversible change of digit convention. The question here is whether such an encoding can coexist with nonnegative integer collisions, two-sided mixing and appropriate scalar arithmetic in the same packet.

## Scale and verification

A direct calculation checks every word through length twelve. A separate program emits actual particle lists for right-associated words through length five and checks all triples. At length twelve the 4,096 words all have w=13,841,287,201, u=1 and v=4,096. The alternating word ABABABABABAB ends with counts (692,065,180, 346,034,637, 346,030,542, 1,038,095,721). This is 2,422,226,080 particles to retain twelve bits. Nearby records can differ by a single A in place of a B.

A conventional shift register stores the word directly with n bits. Our computation uses integer counts instead of allocating billions of particles. The interesting property is that a reusable, associative product can preserve the whole word even when all its ordinary arithmetic views discard that word. This statement concerns exact packets and a designed input alphabet.
