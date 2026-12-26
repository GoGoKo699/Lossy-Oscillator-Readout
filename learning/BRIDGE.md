# From a quantum measurement to a noisy estimate

[Learning map](MILESTONES.md) · [Worked example](TUTORIAL.md) · [Model](../science/model.md)

The starting point is John Watrous, [*The Theory of Quantum Information*](https://cs.uwaterloo.ca/~watrous/TQI/) (Cambridge University Press, 2018). The oscillator has a strict photon cutoff, so the finite-dimensional theory applies exactly. Vacuum loss can only move a number state down the ladder.

## Read a click as an effect

Start with [Chapter 2, §§2.1–2.3](https://cs.uwaterloo.ca/~watrous/TQI/TQI.2.pdf). A state ρ passes through a channel to give the received state σ. A binary measurement consists of two positive operators E and I − E. Its click probability is the trace of Eσ.

Suppose a click earns a score u and a nonclick earns v. The mean score is the expectation in σ of the operator

```math
Y=uE+v(I-E).
```

For the second moment replace u and v by their squares **before** combining the effects. With a random setting, average each moment over the choice of setting. Keep the label so the same detector bit can receive different scores.

The adjoint of the loss channel takes a received observable back to the source. To reproduce the expectation of A for every source state, choose the mean score operator B so its image under this adjoint equals A. The [inverse calculation](../science/inversion.md) determines B. The [construction](../science/settings.md) shows how to realize that mean with few settings and how to bound the second moment.

## Turn an estimate into a discrimination test

Read [Chapter 3, §§3.1.1 and 3.2](https://cs.uwaterloo.ca/~watrous/TQI/TQI.3.pdf). Use Watrous's fidelity convention, the trace norm of the product of the positive square roots. This is the **root fidelity** F here. For two pure states it equals the absolute inner product.

Consider two source expectations more than 2ε apart. An estimate accurate within ε identifies which side of their midpoint the source lies on. With equal prior probabilities the Holevo–Helstrom theorem therefore requires trace distance at least 1/3 to achieve success 2/3. For n independent received copies, multiplicativity of fidelity and Theorem 3.33 give

```math
\frac12\left\|\sigma_+^{\otimes n}-\sigma_-^{\otimes n}\right\|_1
\le \sqrt{1-F(\sigma_+,\sigma_-)^{2n}}.
```

If the one-copy fidelity is 1 − δ, the right side is at most the square root of 2nδ. Thus n must be at least 1/(18δ). This reasoning permits any joint measurement on the received copies.

## Where the optical argument enters

The [collective bound](../science/collective.md) builds actual input mixtures whose expectations differ while the received states agree except for a tiny coherence and its conjugate. Their fidelity sets a universal lower bound. The [restricted measurement proof](../science/converse.md) uses a different obstacle. Even when a joint measurement could distinguish two states, the available binary settings might produce nearly identical records. That distinction explains why the two lower bounds answer different questions.
