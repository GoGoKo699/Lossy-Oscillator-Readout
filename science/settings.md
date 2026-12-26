# Building binary measurements with small second moments

[Model](model.md) · [Weighted estimate](collective.md) · [Lower bounds](converse.md)

Every construction below uses the [inverse observable](inversion.md) $`B`$. All settings and probabilities are fixed by the target, cutoff and transmission. Every trial uses one received copy. The inference is the average of the scores, with nonclicks counted. No joint measurement or feedback is needed.

## Two elementary implementations

For any Hermitian $`L`$ with norm at most $`V`$, use the effect $`\tfrac12(I+L/V)`$. Score a click by $`V`$ and a nonclick by $`-V`$. This has mean $`\mathrm{Tr}(\sigma L)`$ and second moment $`V^2`$. For $`L=B`$ take $`V=r^N`$. This attains the one-setting bound.

Alternatively suppose $`-G\le H\le G`$ and $`\|G\|\le U`$. The operators

```math
E_\pm=\frac{G\pm H}{2U}
```

are effects since $`0\le G\pm H\le 2G`$. Select a sign uniformly and give its click the signed score $`\pm2U`$. Nonclicks score zero. The mean is $`\mathrm{Tr}(\sigma H)`$ and second moment $`2U\,\mathrm{Tr}(\sigma G)`$. The freedom to choose a positive upper bound $`G`$ now matters. For $`H=B`$ use $`G=R=\mathrm{diag}(r^m)`$ and $`U=r^N`$. The largest mean of $`R`$ is $`(q+\eta r)^N=(1+2q)^N`$. This achieves the two-setting cost with second moment at most $`2b^N`$.

When adding two estimators, choose one at random and divide its score by the selection probability. This adds their means and multiplies each contribution to the second moment by the reciprocal selection probability.

## Three settings at half transmission

Here $`r=3`$ and $`D=7/2+\sqrt6`$. A single cut based on the row index would mishandle coherences crossing the cut. We isolate the extreme indices first, then split the remaining entries by the **mean of their two indices**.

### Separate the extreme indices

Let $`E`$ project onto levels $`i\gt 0.95N`$, and put $`T=3^N`$. Define

```math
W=(I-E/2)BE,\quad H=W+W^\dagger,\quad
F=T^{-1}WW^\dagger+TE .
```

Then $`H=B-(I-E)B(I-E)`$. The factor one half prevents double counting inside the corner. Completing the square gives

```math
F\pm H=(T^{-1/2}W\pm T^{1/2}E)
(T^{-1/2}W\pm T^{1/2}E)^\dagger .
```

Thus $`-F\le H\le F`$, and $`\|F\|\le 2T`$ since $`\|W\|\le T`$. Crucially the large diagonal term is paid only when the received state reaches an extreme level.

### Separate smaller scores from intermediate ones

On the remaining square $`i,j\le0.95N`$, let $`L`$ keep entries of $`B`$ with $`i+j\le1.62N`$ and let $`M`$ keep the others. All other entries of these matrices vanish. The entry bound $`|B_{ij}|\le3^{(i+j)/2}`$ gives

```math
\|L\|\le V=\frac{3^{0.81N}}{1-3^{-1/2}} .
```

Indeed in each row the absolute values are bounded by a geometric sequence ending at most at $`3^{0.81N}`$. For a Hermitian matrix the maximum absolute row sum bounds its norm.

On this same square use a diagonal matrix $`J`$ with entries $`3^i\exp(0.35(i-0.81N))`$ and zero outside. Each entry of $`J^{-1/2}MJ^{-1/2}`$ on the support of $`J`$ is bounded in magnitude by

```math
\exp[-0.175(i+j-1.62N)]
```

where it is nonzero. Summing in each row gives $`C=(1-e^{-0.175})^{-1}`$ as a norm bound. Therefore $`-CJ\le M\le CJ`$. Also $`\|J\|\le T`$ since $`0.95\log3+0.35(0.95-0.81)\lt\log3`$.

### Run the detector

Set $`G=F+CJ`$ and $`U=(2+C)T`$. The score rule uses three equally likely settings.

| Effect | Click | No click |
|---|---:|---:|
| $`(G+H+M)/(2U)`$ | $`3U`$ | 0 |
| $`(G-H-M)/(2U)`$ | $`-3U`$ | 0 |
| $`(I+L/V)/2`$ | $`3V`$ | $`-3V`$ |

The mean is $`\mathrm{Tr}(\sigma B)`$. The second moment equals

```math
3U\,\mathrm{Tr}(\sigma G)+3V^2 .
```

For $`WW^\dagger`$, use $`\sigma\le S=\Lambda(I)`$. Since the left multiplier of $`B`$ in $`W`$ is diagonal with entries at most one, and the right projection just deletes columns,

```math
\mathrm{Tr}(\sigma WW^\dagger)
\le\sum_{i,j} S_i |B_{ij}|^2
\le C_\eta D^N/\sqrt{N+1}.
```

The last step uses Hermiticity and [the weighted row bound](collective.md). The factor $`T^{-1}`$ in $`F`$ cancels the cost proportional to $`T`$.

The three remaining contributions are exponentially smaller. For $`J`$, omit the cutoff and use the binomial generating function at $`3e^{0.35}`$. For $`E`$, the largest tail is attained by N incident photons. Exponential Markov applied with parameter $`\log19`$ bounds it by $`\exp(-NI)`$, where $`I=0.95\log1.9+0.05\log0.1`$. Up to constants the bases are

| Term | Base | Value |
|---|---|---:|
| $`V^2`$ | $`3^{1.62}`$ | 5.92839 |
| $`T\,\mathrm{Tr}(\sigma J)`$ | $`3e^{-0.35(0.81)}(1+3e^{0.35})/2`$ | 5.93914 |
| $`T^2\,\mathrm{Tr}(\sigma E)`$ | $`9e^{-I}`$ | 5.48816 |

All are strictly below $`D\approx5.94949`$. These comparisons can be checked with rational bounds. For instance use $`\log z=2\sum_{j\ge0}v^{2j+1}/(2j+1)`$ with $`v=(z-1)/(z+1)`$, bounding the omitted terms by a geometric tail after 100 terms for the logarithms of 3, 1.9 and 0.1. The exponential series through degree 24 on arguments of absolute value at most two has error below $`8\cdot2^{25}/25!`$. Rounding the bases outward to 5.929, 5.940 and 5.489 suffices.

The complete second moment is therefore of order at most $`D^N/\sqrt{N+1}`$. By the [two-setting converse](converse.md), the minimum here is exactly three.

## Four settings for every fixed transmission

We use two sign pairs, one for low indices and one to handle all remaining entries, including those that cross the boundary.

Choose a positive $`\delta\lt1`$ with

```math
\frac{\log(b/D)}{\log r}\lt\delta
\lt\frac{\log(D/a)}{2\log r}.
```

Such a choice exists. Indeed $`\eta(b-a)=2q^2`$ and $`\eta(b-D)=q(\sqrt{1+q}-1)^2\lt q^2/4`$. Thus $`D\gt (2b+a)/3\ge (b^2a)^{1/3}`$. The lower endpoint is below one since $`D\gt1+2q`$.

Let $`u=\lfloor(1-\delta)N\rfloor`$ and compress $`B,R`$ to indices through u, extending both by zero. Apply the two-sign scheme there with scale $`r^u`$. Its second moment is at most

```math
2r^u(1+2q)^N\le 2(b/r^\delta)^N .
```

This is exponentially below the required bound.

### One pair for the remaining entries

For each $`m\gt u`$ let $`v_m`$ be column m of $`B`$ keeping indices below m and half the diagonal, zero above m. Write $`e_m`$ for the m-th basis vector. The part still to measure is

```math
H=\sum_{m\gt u}(v_me_m^\dagger+e_mv_m^\dagger).
```

Choose $`\max(\eta,r^{-2})\lt c\lt1`$, put $`T=r^N`$ and $`t_m=T c^{N-m}`$. Use

```math
G=\sum_{m\gt u}\left(t_m e_m e_m^\dagger+t_m^{-1}v_m v_m^\dagger\right).
```

Completing each square proves $`-G\le H\le G`$. The compression through m has norm at most $`r^m`$ by the order bounds with $`R`$. Hence $`\|v_m\|\le r^m`$. The diagonal sum has norm at most $`T`$. The other sum has norm at most $`T\sum_{j\ge0}(r^{-2}/c)^j`$. This gives a valid two-sign scale $`U=T(1+(1-r^{-2}/c)^{-1})`$.

For the diagonal part of $`T\,\mathrm{Tr}(\sigma G)`$, use $`T t_m\le r^{2\delta N} r^{2m}`$ since $`N-m\le\delta N`$. Its contribution is at most $`(a r^{2\delta})^N`$, exponentially smaller than $`D^N`$ by choice of $`\delta`$. For the other part, (1) in [the collective proof](collective.md) gives

```math
\sum_{m\gt u}\frac{T}{t_m}v_m^\dagger\sigma v_m
\le C_\eta\frac{D^N}{\sqrt{N+1}}
\sum_{m\gt u}(\eta/c)^{N-m}.
```

The sum is bounded. Choose the low or high pair with equal probability and double its score. Four settings now match the unrestricted order.

### A reproducible baseline with more settings

One can also partition all indices as evenly as possible into g consecutive groups with $`a r^{2/g}\lt D`$. Use the last construction separately for each group, replacing N in $`T,t_m`$ by its top index, leaving the channel and (1) unchanged. Each span is at most $`N/g`$. The same bounds apply, with the extra factor $`\eta^{N-\mathrm{top}}`$ in the weighted sum at most one. Randomizing uniformly among the groups costs only a fixed factor. At half transmission, 13 groups give 26 settings. The [checks](../verification/README.md) keep this simple construction for comparison with the three-setting scheme.
