# What does the one-reading result explain?

Experimental comparison · [Four experiments](ONE_VIEW.md) · [Linear stopping test](BALANCED_EXPERIMENTS.md) · [Verifier](observer_scope.py) · [Control](counter_budget.py)

**The result concerns access to hidden information under specified operations. Ordinary counting remains cheaper when each species can be read directly.** We take a weighted population as given. We have not shown that ordinary integers arise from such a population in nature.

## A matched control

At fixed W allow four independently delayed counters and no final pulse. If the sender can already read all four counts it can simply send i,a,2b,2c in the four streams. Stop at W steps. The table-based experiments take 3W visible steps and another W invisible ones. Their special feature is that they operate on prepared copies using the same weight sensor in every chamber. The direct encoder uses species access that the sensor lacks.

A completely unrestricted fresh sender can do better by indexing the inputs. For each W count the possible packets as in the [lower bound](ONE_VIEW_BOUNDS.md). Find the least T for which choose(T+3,3) holds at least that many messages. The [projection argument](FRESH_REFERENCE.md) proves optimality even at variable sizes. Assign an arbitrary distinct four-count split of T to each input. No linearity, table compatibility or efficient indexing is promised.

| W | Possible packets | Fresh minimum | Direct counting | Visible table drops |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 55 | 5 | 8 | 24 |
| 16 | 285 | 10 | 16 | 48 |
| 32 | 1,785 | 21 | 32 | 96 |
| 64 | 12,529 | 41 | 64 | 192 |

## What has been asked elsewhere?

* [Minimum Initial Marking Estimation in Labeled Petri Nets](https://skoge.folk.ntnu.no/prost/proceedings/acc09/data/papers/0732.pdf#page=1) asks what starting counts can be inferred from labels produced by transitions. Here the target is exact recovery on identical preparations, with only changes of one arithmetic weight visible. An unseen encounter is an important part of the model.
* [The computational power of discrete chemical reaction networks with bounded executions](https://arxiv.org/abs/2405.08649) separates termination and output conventions in finite reaction systems. Our decoder is external. In particular it uses exact arithmetic on several counters. The reaction network alone has not been shown to announce the whole answer.
* [Stiemke’s alternative](https://kcborder.caltech.edu/Notes/Alternative.pdf#page=7) explains why a positive stopping relation appears for the linear interface. The two concrete tables still have to supply the measurements.

These connections motivate the controls. They do not establish priority. A useful next test would constrain the observer itself to use only the same particle rules and ask whether it can produce an irreversible completion signal without a separate counter or comparator.
