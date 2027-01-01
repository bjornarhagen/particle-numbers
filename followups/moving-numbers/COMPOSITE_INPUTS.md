# Changing the input can beat the single-particle bound

Experimental control · [Binary table](ORDER_OBSTRUCTION.md) · [Three views](THREE_READINGS.md) · [New writer](composite_inputs.py) · [All small letters](packet_letters.py)

**Give each letter two extra identity particles and the same binary table goes from retaining one bit to retaining the entire input word.** The new letters consume three particles each. At length twelve the final packet uses 11,184,811 particles. That undercuts the [single-species minimum](EXACT_COST.md) because the preparation has changed.

## One intervention

On the small associative table, plain B and C have scalar coordinates (w,u,v)=(2,0,−1). Their h coordinates are +1 and −1. The zero u kills the contribution of all later letters. Keep the table unchanged and use these input packets instead.

| Letter | Packet | w | u | v | h |
| --- | --- | ---: | ---: | ---: | ---: |
| L | 2I+B | 4 | 2 | 1 | 1 |
| R | 2I+C | 4 | 2 | 1 | −1 |

The [triangular rule](THREE_READINGS.md) gives (w,u,v)=(4ⁿ,2ⁿ,1) on every length-n word. The remaining entry is Σⱼ σⱼ 2ʲ⁻¹, with signs +1 for L and −1 for R. Adding 2ⁿ−1 and halving gives an integer whose low-to-high bits mark the L positions. All words are recovered. Grouping does not matter. The ordinary values now change with length in a different base. This cannot replace the original letters if the application requires their numerical value to remain fixed.

The total count equals (2w+v)/3 and therefore (2·4ⁿ+1)/3. The code checks every word through length twelve. A conventional binary writer directly stores the same data in n bits.

## Why two extra identities?

In this particular table, any two different nonnegative integer packets with identical w,u,v must have the same I,A and combined B+C counts, with at least one B or C in each packet. At weight two this forces u=0. At weight three the packets must have one B or C and one I or A, forcing v=0. Either zero forgets an endpoint of the word. Hence four is the smallest possible common weight for full storage in this table. The second program tests every such pair through weight four.

The design deliberately trades preparation for internal memory. It is a control on what our earlier minimum meant. It leaves open which costs apply beyond this table, and it supplies no computational advantage.
