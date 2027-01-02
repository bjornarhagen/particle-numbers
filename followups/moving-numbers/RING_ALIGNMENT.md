# When the starting directions can imitate a different particle

Experimental · [Large-ring test](RING_LARGE_CERTIFICATE.md) · [Verifier](ring_alignment.py) · [Control](ring_alignment_check.py)

Start three identical lights equally spaced, drawing the three headings independently of all later motion and reaction randomness. Let c be the probability they all agree. **The entire law of the weight history depends on the distribution of headings only through c.**

A rotation cycles the three occupied sites. Reflecting the ring reverses the signs and permutes the sites. These symmetries, together with the freedom to exchange identical particles, connect all six mixed choices and both equal choices within their groups. Rates, reactions and weight readings are unchanged. This conclusion applies to a prescribed time or an observation policy based only on weight. A policy using absolute directions need not respect the symmetry.

For signs x,y,z taking values ±1, the indicator of agreement is (1+xy+yz+zx)/4. Fair pairwise independence already gives c = 1/4. For example choose x and y independently and put z = xy. The product of the three signs is fixed and even the full weight history misses that dependency.

## A different kind of uncertainty

Fair individual signs allow c to vary. Mix an independent draw with a single shared fair sign. At the fixed time 60,000,000 of the [finite certificate](RING_LARGE_CERTIFICATE.md), the probability of weight one has these bounds.

| Input and starting rule | Lower | Upper |
| --- | ---: | ---: |
| A, all agree | 0.53414 | 0.541975 |
| I, independent | 0.58352874925 | 0.58708000075 |
| A, independent | 0.66783499925 | 0.67138000075 |

Linearity in the mixture gives an A preparation that imitates the I reading exactly. Repeating that single binary observation cannot tell these two possible worlds apart. This argument permits a different unknown c under each hypothesis. With a common known c the comparison changes. On the [large-ring time scale](RING_LATE_LIMIT.md) at a given c the gap tends to 3c(S−Z)/4. If c = 0 the late signal vanishes in that limit.
