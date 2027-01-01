# How many detector settings recover an observable after photon loss?

**At half transmission, three binary settings match the best possible joint measurement. Two cost exponentially more copies.** At 10% transmission the minimum rises to four. Four suffice at every fixed transmission strictly between zero and one.

A source sends identical copies of an unknown oscillator state with at most N photons. Each passes through known vacuum loss. You choose one bounded observable in advance and want its mean **before** the loss. On each received copy, a binary detector returns a click or no click. You keep the setting label and the bit.

## How clean must the detector bit be?

At half transmission a known symmetric bit error p adds a cost of order p·9ᴺ to the ideal copy bound. Three settings attain the resulting order. Even selecting a new binary effect after each answer cannot evade this term. [Derivation and limits](science/extension.md) · [Finite check](verification/check_extension.py)

## What changes when a setting is added?

At 50% transmission and fixed small additive error, the worst-case copy counts have these orders as the cutoff grows. Write $`D=7/2+\sqrt{6}\approx5.94949`$.

| Readout | Copies up to constant factors | What sets the cost |
|---|---|---|
| One fixed setting | $`9^N`$ | The whole range must fit one probability |
| Two settings | $`6^N`$ | Opposite signs can have separate rare clicks |
| Three settings | $`D^N/\sqrt{N+1}`$ | A third measurement handles smaller contributions |
| Joint measurement of all copies | $`D^N/\sqrt{N+1}`$ | Loss hides coherences between photon numbers |
| Joint measurement, number-diagonal targets only | $`5^N`$ | Parity is already a hardest diagonal observable |

The gain from two to three is easy to miss at small cutoffs. The exponential bases differ by less than one percent. The lower bounds allow bias, nonlinear estimation and adaptive selection from the fixed list. The construction uses independent setting choices.

## The three-setting experiment

1. Compute the [inverse observable](science/inversion.md) from the known loss and target matrix. Its mean on received light equals the desired source mean.
2. Use one balanced binary measurement for the entries with smaller photon indices. Group the remaining entries into a difference of two positive operators. The [explicit split](science/settings.md) keeps the click probability low where the scores are large.
3. Choose one of the three settings uniformly. Record its signed score, including zeros, and average. The setting label tells you how to interpret the bit.

This is an ideal measurement result. Its cost counts received copies and distinct two-outcome measurements. It assumes arbitrary control after loss and gives no pulse-duration or hardware-precision bound. The minimum setting count at other transmissions is only partially resolved.

## Read and reproduce

- Start with the [worked example](learning/TUTORIAL.md), [learning map](learning/MILESTONES.md) or [textbook bridge](learning/BRIDGE.md).
- For the proof, open the [scientific guide](science/README.md), [model and theorem](science/model.md), [collective limit](science/collective.md) or [adaptive lower bound](science/converse.md).
- The [literature comparison](references/RELATED_WORK.md) and [bibliography](references/references.bib) separate known inversion methods from the copy limits here. [Machine-readable guide](llms.txt)

With Python 3, NumPy and SciPy, run

```bash
python3 -B verification/check.py
python3 -B verification/three.py
python3 -B verification/four.py
```

The [verification guide](verification/README.md) explains the finite channel tests, negative controls and large-cutoff calculations.

## One noisy bit after several received copies

At half transmission, collecting up to L copies before each noisy binary report divides the detector penalty by L until the ideal collective limit is reached.

[Derivation and scope](science/grouped-reports.md) · [Worked example](learning/TUTORIAL.md#grouped-reports) · [Finite check](verification/check_grouped_reports.py)

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
