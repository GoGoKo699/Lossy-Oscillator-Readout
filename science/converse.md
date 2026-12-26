# Why feedback cannot rescue a small list

[Theorem](model.md) · [Measurement constructions](settings.md)

We may restrict the source to number mixtures and the target to parity. The detector can still use any binary effects, choose adaptively among the fixed labels, and process the entire record nonlinearly. The key step converts the existence of **any** successful estimator into a necessary approximate linear relation. We never assume the estimator is unbiased or linear.

## Step 1. Turn estimation into a finite linear constraint

Let $`p`$ denote an input probability vector. Write $`h_i=(-1)^i`$, $`P_{ik}=P_i(k)`$ for the thinning matrix and $`f_j(k)`$ for the diagonal entries of effect $`j`$. Its click probabilities on number inputs are $`g_j=Pf_j`$. On a mixture the click probability is $`g_j\cdot p`$. Off-diagonal entries cannot change it.

For at most three labels, relabel the two outcomes if needed so $`g_j(0)\le 1/2`$. Put $`M_j=\max_i g_j(i)`$ and discard identically zero settings, which provide no information. Use as baseline $`p_0`$ the equal mixture of vacuum and one maximizer per remaining label, with repetitions allowed. There are at most four terms.

Choose a small numerical constant $`\kappa`$, for example $`1/200`$. Suppose the protocol uses at most n copies. Consider every real vector $`z`$ with

```math
\sum_i z_i=0,\qquad \|z\|_1\le1,\qquad
|g_j\cdot z|\le \kappa\sqrt{M_j/n}\quad\text{for every }j .
```

The two distributions $`p_\pm=(1-\|z\|_1/2)p_0+z_\pm`$, with positive and negative parts of $`z`$, share at least half the baseline. Both click probabilities for setting j are at least $`M_j/8`$, and both no-click probabilities at least $`1/16`$. The Bernoulli relative entropy per shot is at most the squared probability difference divided by the second Bernoulli variance, hence at most $`128\kappa^2/n`$.

Conditioned on a common history, the rule for selecting the next label is identical under the two sources. The chain rule bounds transcript relative entropy by $`128\kappa^2`$, even with randomized selection or early stopping. Stopped records can be padded with dummy data. Pinsker's bound gives total variation below one third. Therefore $`|h\cdot z|\le 2\epsilon`$, or the estimator would distinguish these distributions with success at least two thirds.

The resulting finite linear program yields coefficients $`\beta,\alpha_j`$ satisfying

```math
\left\|h-\beta\mathbf{1}-\sum_j\alpha_jg_j\right\|_\infty
+\frac{\kappa}{\sqrt n}\sum_j|\alpha_j|\sqrt{M_j}
\le2\epsilon .\qquad (1)
```

Indeed maximize $`h\cdot z`$ over the displayed constraints. A free multiplier for zero mass gives $`\beta`$. The two nonnegative multipliers for each two-sided bound have difference $`\alpha_j`$ and minimum sum $`|\alpha_j|`$. The support function of the unit one-norm ball gives the infinity norm in (1). Feasibility and boundedness give equality by finite linear programming duality.

## Step 2. Two opposite signs require two large coefficients

Set $`T=\sum_j|\alpha_j|\sqrt{M_j}`$, so $`n\epsilon^2\ge \kappa^2 T^2/4`$. The inverse thinning map at output count k has row absolute sum $`r^k`$ and sends parity to $`(-r)^k`$, by the [inverse formula](inversion.md). Applying it to the residual in (1) gives

```math
\left|\beta+\sum_j\alpha_j f_j(k)-(-r)^k\right|
\le 2\epsilon r^k .\qquad (2)
```

The vacuum constraint gives $`|\beta|\le 2+\sum_j|\alpha_j|M_j\le2+T`$. If $`|\beta|\ge r^{N-1}/4`$, this already forces $`T^2`$ of order at least $`r^{2N}`$ for large N.

Otherwise evaluate (2) at N and at $`N-1`$. The sums without the offset have opposite signs and magnitude at least $`r^{N-1}/2`$. Since the effects have diagonal entries between zero and one, this requires two distinct coefficients, one of each sign, each of magnitude at least $`r^{N-1}/6`$. One label is impossible in this case. This proves the one-setting lower bound.

For two labels both coefficients are now large. Take absolute values in (2) and average with the received law $`P_N`$. As $`q+\eta r=1+2q`$,

```math
(1-2\epsilon)(1+2q)^N
\le |\beta|+\sum_j|\alpha_j|g_j(N)
\le 2+2\sum_j|\alpha_j|M_j .
```

It follows that $`T^2\ge\sum_j|\alpha_j|^2 M_j\ge c_\eta r^N(1+2q)^N`$ for large N. This proves the two-setting rate, including the large-offset case.

## Step 3. When a third label still fails

Suppose $`p_*=(1+q)/(1+2q)`$ exceeds $`\log b/(2\log r)`$. We show that even three labels require order $`b^N/\epsilon^2`$ copies. We can assume $`T\le b^{N/2}`$, since otherwise the claimed bound follows immediately. For large N the offset is then small compared with $`r^{N-1}`$. The two large coefficients from Step 2 are present.

Choose a sign opposite to that of the remaining coefficient. If it vanishes, choose either sign. For counts k of the chosen parity in the window $`|k-Np_*|\le\sqrt N`$, the third term cannot help to reach the required signed value. Also $`r^k`$ dominates $`2+T`$ by the strict hypothesis. Consequently (2) requires

```math
\sum_{j\text{ among the two large labels}} |\alpha_j| f_j(k)
\ge \tfrac12 r^k .
```

Multiplication by $`P_N(k)`$ gives a constant fraction of the earlier lower bound after summation. Indeed $`P_N(k) r^k/(1+2q)^N`$ is exactly the binomial law with parameter $`p_*`$. Either parity in this window carries mass bounded below by a positive constant, by the [local binomial estimate](collective.md). The two large coefficients alone therefore contribute at least $`c_\eta(1+2q)^N`$ to the weighted absolute sum. The previous bound on $`T^2`$ follows unchanged.

At 10% transmission this proves that four settings are necessary. At half transmission the strict hypothesis fails. The [three-setting construction](settings.md) shows why a proof discarding the third label without checking the offset on this window would give a false conclusion.
