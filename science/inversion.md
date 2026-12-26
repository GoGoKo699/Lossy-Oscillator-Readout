# The inverse observable and the cost of number statistics

[Model and notation](model.md) · [Coherent targets](collective.md)

## A triangular inverse

For the received light, measure a Hermitian matrix $`B`$ that solves $`\Lambda^\dagger(B)=A`$. The adjoint uses the trace pairing. The diagonal of the triangular linear system is nonzero for positive transmission, so the solution is unique. Explicitly,

```math
B_{ij}=\eta^{-(i+j)/2}
\sum_{l=0}^{\min(i,j)}(-q)^l
\sqrt{\binom{i}{l}\binom{j}{l}}\, A_{i-l,j-l}.
```

Indeed the forward adjoint at indices $`i,j`$ sums $`B_{i-h,j-h}`$ with coefficient

```math
q^h\eta^{(i+j)/2-h}
\sqrt{\binom{i}{h}\binom{j}{h}} .
```

After substitution, collect total shift $`t=h+l`$. The powers of transmission cancel. The remaining multiplier of $`A_{i-t,j-t}`$ is

```math
q^t\sqrt{\binom{i}{t}\binom{j}{t}}
\sum_{h=0}^t\binom{t}{h}(-1)^{t-h}.
```

Only $`t=0`$ survives. This also inverts the forward channel by duality. No inverse channel is physically applied.

## Two ways of bounding the scores

Replacing the signs in the inverse by plus signs defines a sum of positive maps. In detail let

```math
T_l|i\rangle=\eta^{-i/2}\sqrt{q^l\binom{i}{l}}\,|i-l\rangle .
```

Then $`B`$ is the alternating sum of $`T_l^\dagger A T_l`$. Since $`-I\le A\le I`$,

```math
-R\le B\le R,\qquad R=\sum_l T_l^\dagger T_l
=\mathrm{diag}(r^i)_{i=0}^N .
```

In particular $`R^{-1/2}BR^{-1/2}`$ is a contraction, so $`|B_{ij}|\le r^{(i+j)/2}`$. The norm bound $`\|B\|\le r^N`$ controls the largest score. Its square can substantially overestimate the second moment on actual received states.

For a diagonal target the detector can count photons and score $`B_{kk}`$ on count $`k`$. Given source number $`i`$ the count law is

```math
P_i(k)=\binom{i}{k}\eta^k q^{i-k}.
```

Output populations depend only on source populations. The worst second moment is bounded by

```math
\max_{0\le i\le N}\sum_k P_i(k)r^{2k}
=(q+\eta r^2)^N=a^N .
```

Parity, with input values $`(-1)^i`$, attains this second moment at input $`N`$ since its inverse scores are $`(-r)^k`$. For any unbiased score of second moment at most $`V`$, averaging $`\lceil3V/\epsilon^2\rceil`$ independent trials suffices by Chebyshev's inequality. This rule will also be used for the other constructions.

## Why biased estimation cannot improve the diagonal order

An unstable estimator alone cannot prove a lower bound. We construct two diagonal inputs whose received distributions are close. Identify signed vectors with their probability generating polynomials. Loss substitutes $`q+\eta z`$ for $`z`$. Put

```math
v(z)=a^{-N}(2q/\eta-rz)^N,\qquad
s=v(1)=(-1)^N a^{-N}.
```

The coefficients have absolute sum one, $`v(-1)=1`$, and after loss the signed vector becomes $`P_N(k)(-r)^k/a^N`$. Subtract $`s`$ times the point mass at $`N`$ to give a zero-mass vector $`x`$. It satisfies

```math
\langle \mathrm{parity},x\rangle=1-a^{-N},\qquad
\sum_k\frac{(\Lambda x)_k^2}{P_N(k)}
=a^{-N}-a^{-2N}.
```

Use the probability vector $`p=(|v|+\delta_N)/2`$, with coefficientwise absolute values. Take $`p_\pm=p\pm 2\epsilon x`$. Since $`|x|\le 2p`$ these are probabilities with each at least $`0.6p`$. Their target gap exceeds $`2\epsilon`$ for large N. The received denominator $`\Lambda p_-`$ dominates $`0.3P_N`$. Thus the chi-squared divergence of the received laws is at most $`16\epsilon^2 a^{-N}/0.3`$.

The relative entropy is at most this divergence, adds across copies and controls total variation by Pinsker's inequality. Successful estimation would distinguish the two laws with total variation at least one third by thresholding between their means. Hence at least order $`a^N/\epsilon^2`$ copies are necessary. The two states commute in the same number basis, so every collective POVM is a classical postprocessing of the full count string on this pair. This proves the claimed diagonal order.
