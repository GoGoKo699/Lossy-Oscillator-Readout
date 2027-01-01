# One noisy bit after several received copies

Keep the [half-transmission experiment](extension.md) with cutoff N ≥ 1, fixed small additive error and confidence 2/3. Change the electronics interface. A joint binary effect may act on up to L independent received systems before the single reported bit is complemented with known independent probability p in [0,1/4]. Each block starts fresh. Only the report and classical setting information pass between blocks. Count all signal copies, not the number of reports. Put

```math
D=7/2+\sqrt6,\qquad F=D^N/\sqrt{N+1},\qquad T=3^N .
```

The optimal worst-target copy count, uniformly in L ≥ 1 and p, is

```math
\Theta\left(F+pT^2/L\right).
```

Independent effects with a clean OR before the noisy interface suffice. Noise acting independently on every detector before that OR would be a different experiment.

## Preserve the rare events

In the [three-setting construction](settings.md#three-settings-at-half-transmission) each of the first two effects contributes a signed constant times T times its click probability to the mean. Its probability t is at most C F/T², uniformly in state and target, by the bound on the nonnegative second moments. The remaining effect has squared scores O(F), so one copy per report and the usual affine correction suffice there in O(F) copies.

For either rare effect take k the smaller of L and the integer part of T²/(4CF), with minimum one. Except when k = 1 we have kt ≤ 1/4. Use the valid block effect I minus the tensor power of the no-click effect. The clean probability y is one minus the kth power of the nonclick probability. Correct the mean reported frequency by subtracting p and dividing by 1−2p. For m blocks this estimates y with variance at most C₁(p+kt)/m. Clip to [0,1/4] when k > 1 and to [0,1] when k = 1. The inverse has derivative at most 2/k there. Thus the mean squared error on the desired term is bounded by

```math
C_2T^2(p+kt)/(mk^2).
```

Use enough independent blocks for each signed term to give bounded small error by Chebyshev or Markov on the squared error. Rounding up costs at most k extra copies. Since T²/F = O(F), the total is O(F+pT²/L), including saturation at the cap. Combining the three estimates by addition and a union bound completes the upper bound.

## Why joint block measurements cannot improve the order

The [collective obstruction](collective.md) still costs order F. For p positive use the parity alternatives in the [single-report proof](extension.md#a-pair-that-defeats-every-effect). Their one-copy received trace distance is O(1/T). A hybrid telescoping the two tensor powers bounds any k-copy probability difference by C₃k/T. After the flip both probabilities lie in [p,1−p]. The conditional binary relative entropy is at most C₄k²/(pT²), bounded by C₄Lk/(pT²). The chain rule therefore charges at most C₄L/(pT²) per copy even under classical feedback. The alternatives have opposite parity, so the required constant testing advantage forces constant relative entropy. Combining lower bounds finishes the proof.

## Check the example

Run `python3 verification/check_grouped_reports.py` from the repository root using Python 3.10 or later. The test enumerates signed input polynomials, applies thinning directly and checks the uniform derivative of the block OR inverse below its saturation cap. The final line is `OK`. The finite test illustrates the argument. The general guarantee follows from the proof.

[Overview](../README.md) · [Worked example](../learning/TUTORIAL.md#grouped-reports) · [Code](../verification/check_grouped_reports.py)
