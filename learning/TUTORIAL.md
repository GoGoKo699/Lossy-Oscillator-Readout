# What did the detector miss?

[Learning map](MILESTONES.md) · [Measurement bridge](BRIDGE.md) · [Model and theorem](../science/model.md)

A source emits two photons. Each has a one-half chance of reaching the detector. A perfect photon counter sees zero, one or two photons with probabilities 1/4, 1/2 and 1/4. Half its reports have odd parity, even though the source always has even parity.

Imagine that the source is now unknown. It can emit any state supported on zero through two photons. How can we use the counts to estimate its mean parity before loss?

## Find three scores

For a count of zero, report 1. This has to work on vacuum. A source emitting one photon gives zero or one with equal probability. For its mean score to be −1, a count of one must earn −3. The two-photon case fixes the last score.

```math
\frac14(1)+\frac12(-3)+\frac14 x=1
\quad\Longrightarrow\quad x=9.
```

This argument works for superpositions too. The counter reads populations, loss maps populations to populations, and parity depends only on those populations. The scores reproduce the right mean on every number state, so they work for every source in this space.

For the two-photon source the mean squared score is 25. Its variance is 24. Large corrections can erase the bias and still leave a noisy answer.

## Trade a counter for a bit

A binary detector can randomly click with a probability that depends on the received number k. Below, each row gives a complete setting. The entries are click probabilities conditional on k. The experimenter sees only the chosen label and the bit.

| Setting | k = 0 | k = 1 | k = 2 | Click score | No click |
|---|---:|---:|---:|---:|---:|
| Centered | 5/9 | 1/3 | 1 | 9 | −9 |
| Plus | 1/9 | 0 | 1 | 18 | 0 |
| Minus | 0 | 1/3 | 0 | −18 | 0 |

**One setting.** Repeat the centered row. At k = 1 the mean score is 9 times 1/3 minus 9 times 2/3, giving −3. The other columns give 1 and 9. Every squared score is 81.

**Two settings.** Choose plus or minus with equal probability each time. At k = 1 only the minus setting clicks, with probability 1/3 when chosen. The unconditional mean is again −3. For the two-photon source the click probabilities conditional on the labels are 5/18 and 1/6. The mean and second moment, in that order, are

```math
9(5/18-1/6)=1,\qquad
162(5/18+1/6)=72.
```

Each click now contributes twice the magnitude. The average squared score falls because most shots contribute zero. To see how this affects precision, divide the variance by the number of independent shots. For the two-photon source the variance of the average drops from 80/n to 71/n, where n is the number of shots. These numbers compare specific protocols on a specific input. Proving the best possible performance over all sources takes a [separate argument](../science/converse.md).

## Try discarding the labels

With the plus and minus labels hidden, the click probabilities for sources emitting exactly zero, one and two photons are 1/18, 2/18 and 4/18. Compare two sources.

- The first always emits one photon. Its parity is −1.
- The second emits vacuum two thirds of the time and two photons the rest of the time. Its parity is +1.

Both give a click probability of 1/9. No number of independent, unlabeled bits from this mixture of settings will distinguish them. The label tells the estimator which sign to use.

## What happens to a coherence?

Keep the same two-photon cutoff. Change the target to the operator exchanging levels zero and one, with zero action on level two. Its expectation is twice the real part of the source coherence between zero and one. Photon counts alone lose this information.

Even a direct measurement of that coherence on the received light mixes two contributions. Write ρ for the source and σ for the receiver. Applying the [loss map](../science/model.md) gives

```math
\sigma_{10}=\rho_{10}/\sqrt{2}+\rho_{21}/2,
\qquad
\sigma_{21}=\rho_{21}/(2\sqrt{2}).
```

The unwanted term comes from losing one photon on each side of the matrix element connecting two and one. Form the combination

```math
\sqrt{2}\,\sigma_{10}-2\sigma_{21}=\rho_{10}.
```

This is the first nontrivial cancellation in the [inverse observable](../science/inversion.md). At higher cutoffs many coherences can feed the same entry. The [collective lower bound](../science/collective.md) uses this mechanism to hide a large difference of source expectations in a single tiny received coherence.

## From this example to the theorem

The general [three-setting detector](../science/settings.md) at half transmission uses a centered setting for one part of the inverse and a pair of signed click settings for the rest. Its effects depend on the target matrix. The rows of the parity table illustrate the scoring rules. The general detector uses different effects to handle off-diagonal entries.

Try classifying three matrix entries at cutoff 20. First isolate any entry touching a level above 19. Among the rest, use the centered setting for a mean index at most 16.2.

- Entry (18, 14) has mean index 16, so it goes to the centered setting.
- Entry (18, 17) has mean index 17.5, so it goes to the signed pair.
- Entry (20, 2) also goes to the signed pair. Level 20 puts it in the extreme group before the mean index is tested.

The [numerical checks](../verification/README.md) include a useful experiment. Predict what happens if a nonclick on the centered setting receives zero. The cancellation between positive and negative scores fails, even for vacuum.

The [theorem](../science/model.md) compares worst-case copy counts as the cutoff grows. Three settings match the collective order at half transmission. At one-tenth transmission four are necessary. In either case the setting count stays small while the number of required copies grows exponentially.

<a name="grouped-reports"></a>

## One noisy bit after several received copies

If a single effect clicks with probability at most 10⁻⁴, which block size lets a detector send the OR of all clean clicks without severe saturation? Compare 1,000 and 100,000.

**Solution.** At 1,000 the derivative with respect to click probability is at least 900. At 100,000 near the top of the range it drops to about 4.54. The protocol caps block size before saturation and inverts the OR probability rather than dividing its value by the number of copies.

[Full argument](../science/grouped-reports.md) · [Check the calculation](../verification/check_grouped_reports.py)
