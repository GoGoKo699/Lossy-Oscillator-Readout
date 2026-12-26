# The collective limit comes from coherences

[Experiment](model.md) · [Inverse observable](inversion.md) · [Binary implementation](settings.md)

The largest inverse score and the largest probability of seeing it occur in different parts of the number ladder. To keep them together, weight each squared matrix element by its received population. The same binomial identity then identifies a pair of hard physical sources.

## A weighted row estimate

Put $`S=\Lambda(I)`$, diagonal with $`S_k=\sum_{i=k}^N P_i(k)`$. Since $`0\le\rho\le I`$, every received state satisfies $`\sigma\le S`$. Let $`B`$ be the inverse observable of a Hermitian contraction. Uniformly in row $`m`$,

```math
\sum_{k=0}^N S_k |B_{mk}|^2
\le C_\eta\,\eta^{N-m}\frac{D^N}{\sqrt{N+1}}.\qquad (1)
```

Here and below $`C_\eta`$ denotes a finite positive constant that may change from line to line. Summing over rows gives the same order for $`\mathrm{Tr}(\sigma B^2)`$ because the right sides form a geometric progression. Measuring $`B`$ separately on each copy and averaging therefore suffices even for sources with arbitrary coherences.

### Factor the coefficients

Define $`y=q/(q+\sqrt{1+q})`$. Write $`\pi_l`$ for the mass at $`l`$ of a binomial with parameters $`N,y`$, and $`\gamma_{il}(k)`$ for the probability that

```math
l+\mathrm{Bin}\left(i-l,\frac{1}{1+q}\right)=k .
```

In the following sums only $`l\le \min(i,m,k)`$ and $`k\le i`$ contribute. Multiply the inverse formula for row $`m`$ by $`\sqrt{P_i(k)}`$. The magnitude of the coefficient multiplying $`A_{m-l,k-l}`$ is

```math
D^{N/2}\eta^{(N-m)/2}(1+q)^{(i-N)/2}
\pi_l\,\sqrt{\gamma_{il}(k)}
\frac{\sqrt{\binom{m}{l}\binom{i}{l}}}{\binom{N}{l}} .\qquad (2)
```

To check it, combine $`\binom{i}{k}\binom{k}{l}=\binom{i}{l}\binom{i-l}{k-l}`$. The result before normalization is

```math
\eta^{-m/2} q^l \sqrt{\binom{m}{l}\binom{i}{l}}\,
(1+q)^{(i-l)/2}\sqrt{\gamma_{il}(k)}.
```

Setting $`m=i=N`$ gives exactly $`D^{N/2}\pi_l\sqrt{\gamma_{Nl}(k)}`$. The factorization requires the amplitude weights of the off-diagonal channel.

### Sum without a dimension factor

The last ratio in (2) is at most one. Apply Jensen's inequality to the squared sum over $`l`$ with weights $`\pi_l`$, using zero for missing terms. For fixed $`i,l`$ the sum over $`k`$ is bounded by

```math
\sum_k\gamma_{il}(k)|A_{m-l,k-l}|^2
\le \max_k\gamma_{il}(k)
\le \frac{C_\eta}{\sqrt{i-l+1}} .
```

The first inequality uses the squared norm of a single row of $`A`$. The second follows from Stirling's bounds at the binomial mode, including a constant for zero trials. For clarity, at fixed probability $`p`$ in the open unit interval, consecutive mass ratios place the mode within one of $`np`$. Stirling's formula gives mass of order $`1/\sqrt{n+1}`$ there and throughout any fixed multiple of $`\sqrt n`$ around the mean. In the latter window the relative entropy exponent is bounded by Taylor expansion at $`p`$.

Summing the resulting bounds over input number $`i`$ costs a constant because

```math
\sum_{i=l}^N \frac{(1+q)^{i-N}}{\sqrt{i-l+1}}
\le \frac{1}{\sqrt{N-l+1}}
\sum_{j=0}^\infty (1+q)^{-j}\sqrt{j+1}.
```

Finally, Cauchy–Schwarz bounds the average of $`1/\sqrt{N-l+1}`$ by the square root of

```math
\sum_l\frac{\pi_l}{N-l+1}
=\frac{1-y^{N+1}}{(N+1)(1-y)}.
```

Combining these estimates proves (1). Bounding the entries of $`A`$ separately by one would lose the square-root improvement.

## A source pair attaining the obstruction

Choose $`k`$ nearest to $`Nx`$ where

```math
x=y+\frac{1-y}{1+q}.
```

For large N this is strictly below N. Define

```math
w_l=\eta^{-(N+k)/2}q^l\sqrt{\binom Nl\binom kl},
\qquad Z=\sum_{l=0}^k w_l.
```

By (2), $`\sqrt{P_N(k)}Z=D^{N/2}\sum_l\pi_l\sqrt{\gamma_{Nl}(k)}`$. The window $`|l-Ny|\le\sqrt N`$ has probability bounded away from zero by Chebyshev's inequality. Throughout it, $`N-l`$ is of order N and $`k`$ is within a constant times $`\sqrt N`$ of the conditional mean. The local estimate above gives

```math
P_N(k)Z^2\ge c_\eta D^N/\sqrt{N+1}.\qquad (3)
```

To turn this large coefficient into **physical inputs**, set $`t=4\epsilon`$. On either source use $`|N\rangle`$ with probability $`1-t`$. Otherwise draw $`l`$ with weights $`w_l/Z`$ and prepare

```math
|v_l^\pm\rangle=
\frac{|N-l\rangle\pm(-1)^l|k-l\rangle}{\sqrt{2}}.
```

Denote these mixtures by $`\rho_\pm`$. Let $`J=\sum_{l=0}^k(-1)^l|N-l\rangle\langle k-l|`$. This signed shift has norm one, so $`A=(J+J^\dagger)/2`$ is allowed. Its expectation gap is $`t`$. Even if some pairs share a level, each directed edge occurs only once.

The difference of the mixtures is $`t/Z`$ times the inverse image of $`|N\rangle\langle k|`$ plus its adjoint. This follows by applying the trace dual of the inverse in [the previous proof](inversion.md) to the matrix unit. Thus after loss the only differing entries are the two conjugate entries at $`N,k`$. In that two-dimensional block the outputs have common diagonal of total mass $`h\ge(1-t)P_N(k)`$ and off-diagonals $`\pm t/(2Z)`$. Outside the block both outputs are identical and diagonal.

## Even a collective test needs this many copies

Use root fidelity $`F(X,Y)=\|\sqrt X\sqrt Y\|_1`$. For two positive two-dimensional blocks its square is $`\mathrm{Tr}(XY)+2\sqrt{\det X\det Y}`$ by summing the two singular values. Fidelity adds over common direct sums, giving

```math
F(\sigma_+,\sigma_-)
=1-h+\sqrt{h^2-t^2/Z^2}
\ge 1-\frac{t^2}{hZ^2}.
```

An estimator meeting the guarantee distinguishes these states by thresholding at the midpoint. On n copies, trace distance must be at least one third. By multiplicativity of root fidelity and the Fuchs–van de Graaf bound, that distance is at most

```math
\sqrt{1-F^{2n}}\le \sqrt{2n(1-F)} .
```

Using (3) and $`1-t\ge0.6`$ proves the collective lower bound of order $`D^N/(\epsilon^2\sqrt{N+1})`$. The pair differs at many source coherences whose attenuated contributions cancel. A single vacuum-to-N coherence would only pay the attenuation of that one matrix element.
