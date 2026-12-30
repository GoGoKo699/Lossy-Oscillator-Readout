# How clean must the detector bit be?

Keep the [bounded target and photon cutoff](model.md) at half transmission. After every binary measurement independently complement its answer with known probability p between zero and 1/4. The setting is recorded faithfully. Each trial measures just one received copy, with no quantum memory linking copies. Allow feedback and infinitely many possible effects. For a fixed small additive tolerance (say 1/10) and success probability 2/3 the worst-target minimax cost is

```math
\Theta\!\left(\frac{D^N}{\sqrt{N+1}}+p\,9^N\right),
\qquad D=7/2+\sqrt6 .
```

Here N is positive. A bounded overhead requires and suffices that p be at most a constant times (D/9)ᴺ divided by √(N+1). A fixed positive error restores the base nine of a single ideal setting. A collective sensor followed by one noisy answer would have a different interface.

## Pay for false clicks

Use the [three-setting construction](settings.md). With the sampled setting fixed, let a and b be its ideal scores for a click and a nonclick. For noisy bit Y use

```math
b+(a-b)\frac{Y-p}{1-2p}.
```

Conditionally on the clean bit this has the original score as its mean and variance (a−b)²p(1−p)/(1−2p)². All scores have magnitude at most a constant times 3ᴺ. Total variance therefore adds at most a constant times p·9ᴺ to the established second-moment bound. Independent trials and Chebyshev give the claim.

## A pair that defeats every effect

Represent diagonal laws by their generating polynomials. Half thinning substitutes (1+z)/2 for z. The signed input H(z) = (2z−1)ᴺ−1 has zero total and coefficient absolute sum twice m, where m is (3ᴺ−1)/2 for even N and (3ᴺ+1)/2 for odd N. Normalize the two Jordan parts separately by m to obtain two actual input laws. Parity expectations differ by |H(−1)|/m = 2. Thinning leaves only (zᴺ−1)/m in their difference. Any effect, including nondiagonal ones, changes click probability by at most 1/m. Independent flips put both reported probabilities inside [p,1−p]. For p positive the Bernoulli relative entropy is at most their squared difference divided by p(1−p), by the chi-square bound.

At a common past the policy chooses the same distribution of effects under either input, so the chain rule adds at most this cost per trial even for adaptive choices. Estimation distinguishes the two inputs by thresholding, hence requires total variation at least 1/3 and relative entropy at least 2/9 by Pinsker. This gives the second term. The [ideal collective obstruction](collective.md#even-a-collective-test-needs-this-many-copies) remains valid because the receiver can simulate the flips. Taking the maximum proves the sum up to constants, also at p = 0.

The [background on inverse readout](../references/RELATED_WORK.md) concerns the loss map. Here the extra obstruction comes from the lower probability floor imposed on every reported outcome.

[Project overview](../README.md) · [Reproduction](../verification/check_extension.py)
