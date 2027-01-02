# One ordering for every deadline

Experimental · [Ring model and notation](RING_WALK.md) · [Verifier](ring_deadline.py) · [Control](ring_orders.py)

For n≥3, at **every fixed t>0** the probability of seeing a weight below four is strictly larger for BC than for BB. This includes any common independent deadline with positive probability of a strictly positive finite time. A single observation can still give either result.

## Count possible starting gaps

First consider the hidden reaction. Generate m relative hops by time t at rate 2α and r potential contact checks at rate κ, independently. The first check at zero gap causes the reaction. Draw the entire free path even if a reaction would interrupt it.

Conditional on m,r every interleaving is equally likely. Each is a weak composition of r checks into the m+1 intervals between and around the hops. Write cⱼ for the number of intervals at gap j along the path starting from zero. Average over a uniform starting offset. For r≥1, survival is

    sum over j of binom(m−cⱼ+r, r) / [n binom(m+r, r)].

Indeed cⱼ intervals are forbidden for one of the possible offsets. Zero allowed intervals give zero ways. For r=0 survival is one.

At fixed sum m+1, this expression is smallest when the cⱼ differ by at most one. Moving a unit from an entry at least two above another to that smaller entry cannot increase the sum, by Pascal's identity for consecutive binomial coefficients. For r=1 it stays constant. For r=2 every such move strictly improves it.

The directed gap always attains this balance. With m=r=2 a backtrack visits its starting point twice. When n≥3 this increases survival by 1/(6n) compared with the directed path. Those counts and a backtrack have positive probability at every t>0 for like particles. All other paths give the same sign or equality. This proves strict ordering.

Finally the visible drop adds the same independent delay in law for both inputs. Its chance to finish in any positive time is positive because all three products start together. Conditioning on this delay proves the visible claim. At n=2 the two gap walks coincide.

The argument compares an extreme directed walk to any step sequence independent of both hop and check times at the same total hop rate with an independent uniform initial offset. It alone does not rank two partially biased walks. [Moreau and colleagues](https://arxiv.org/abs/cond-mat/0303273) also study survival and mobility in trapping models, with a different comparison involving a population of traps. No inference about physical particle species follows.
