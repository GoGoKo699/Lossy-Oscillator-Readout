# When do binary measurements match collective readout?

A source produces independent copies of the same unknown oscillator state. Each copy passes through a calibrated attenuator. The detector must estimate one observable of the **source**. A fixed two-outcome measurement can encode its expectation in a click probability. The issue is how many copies this encoding costs when the detector must compensate for lost photons.

## Experiment

The state $`\rho`$ is supported on number levels 0 through $`N`$, inclusive. Let $`0\lt\eta\lt1`$ be the fixed power transmissivity and $`q=1-\eta`$. A vacuum environment is traced out permanently. In the number basis the loss map has Kraus operators

```math
K_l|i\rangle=\sqrt{\binom{i}{l} q^l\eta^{i-l}}\,|i-l\rangle,\qquad
\Lambda(X)=\sum_{l=0}^N K_l X K_l^\dagger .
```

Terms with $`l\gt i`$ vanish. Binomial normalization gives trace preservation. Each received state is $`\sigma=\Lambda(\rho)`$. The experimenter gets no earlier control, extra preparations, retained reference or loss record. A phase reference and ideal post-loss control are allowed. All copies, including nonclicks, count.

One Hermitian matrix $`A`$ with operator norm at most one is known before the experiment. The target is $`\mathrm{Tr}(\rho A)`$. For every such matrix the protocol must work for every allowed state, with additive error at most $`0\lt\epsilon\le 1/10`$ and success probability at least two thirds. The measurement can depend on the matrix. No single data set has to serve every matrix.

- **Collective** permits a joint POVM on all received copies.
- **K settings** fixes a list of at most K binary POVMs before data collection. Each effect $`0\le E_j\le I`$ defines a click with probability $`\mathrm{Tr}(\sigma E_j)`$. Draw or select one label per copy, keep the label and bit, and discard the copy. The choice may depend on the preceding record. Only classical information connects shots. The list is a deterministic function of the problem parameters and target. Randomness may select labels from this list. Drawing a new list at random, even once for the whole experiment, is outside the model.
- **Diagonal** restricts the targets to number-diagonal contractions and allows collective readout.

The estimators may use classical randomness, bias and nonlinear processing. A binary effect is an ideal measurement primitive. For instance the two amplitudes $`\sqrt{I-E}`$ and $`\sqrt E`$ coupled to orthogonal qubit flags define an isometry. A unitary extension and flag measurement implement it. The setting count prices distinct effects. The physical synthesis of such a unitary, calibration precision and classical computation have separate costs.

## Theorem

Write $`n_K`$ for the smallest worst-case copy budget in the binary model. Use $`n_{\mathrm{all}}`$ and $`n_{\mathrm{diag}}`$ for the other two budgets. Define

```math
r=\frac{1+q}{\eta},\quad a=\frac{1+3q}{\eta},\quad
b=r(1+2q),\quad D=\frac{(q+\sqrt{1+q})^2}{\eta}.
```

As $`N`$ grows at fixed transmission, each entry below gives the order of $`\epsilon^2 n`$ up to positive constants depending only on transmission, uniformly over the stated accuracy range.

| Access | Order | Where to find the argument |
|---|---|---|
| One setting | $`r^{2N}`$ | [Binary measurements](settings.md) and [parity converse](converse.md) |
| Two settings | $`b^N`$ | [Binary measurements](settings.md) and [parity converse](converse.md) |
| Four settings or collective readout | $`D^N/\sqrt{N+1}`$ | [Weighted bound and hard pair](collective.md) and [four settings](settings.md) |
| Diagonal targets, collective | $`a^N`$ | [Number statistics](inversion.md) |

The strict order is $`a\lt D\lt b\lt r^2`$. Indeed, with $`s=\sqrt{1+q}`$,

```math
\eta(D-a)=q(q+2s-2),\qquad
\eta(b-D)=q(s-1)^2,\qquad
r-(1+2q)=2q^2/\eta .
```

**Three settings depend on transmission.** At $`\eta=1/2`$, [three settings](settings.md) attain the collective order, making three the minimum. Whenever

```math
\frac{1+q}{1+2q}\gt\frac{\log b}{2\log r},
```

[three settings still cost](converse.md) order $`b^N/\epsilon^2`$. This includes $`\eta=1/10`$, where the two sides are about 0.67857 and 0.67484, so four are necessary. These sufficient tests do not locate every transition. The results concern orders of copy cost. They do not identify exact finite budgets or the best leading constants.

## How the bounds fit together

Inverting loss gives a signed observable. Scaling its entire range into a single click probability makes the most extreme levels determine precision. Separating the signs permits rare clicks with large scores. Finer choices of the effects preserve the second moment even for off-diagonal matrix elements. A pair of physical states shows precisely how much statistical difficulty remains when every joint measurement is allowed.

At half transmission the hardest coherent observable couples many pairs of levels with a common gap. Loss cancels nearly all these contributions. Number parity is already hard for a restricted detector, yet it misses the worst collective cost by an exponential factor. See the [reading guide](README.md) and [comparisons](../references/RELATED_WORK.md).
