# What survives when photons are lost?

A binary readout gives only one click probability if its setting stays fixed. Reprogramming it lets different contributions carry different scores. How much reprogramming does it take to extract as much information as a joint measurement?

## Proof route

1. [Model and theorem](model.md) fixes the order of choices. The observable is supplied first. The source remains unknown. Only noisy copies reach the detector.
2. [Inverse and number statistics](inversion.md) derives the signed observable that undoes attenuation in expectation. Parity determines the worst diagonal order.
3. [Collective limit](collective.md) proves a weighted second-moment bound and builds two physical sources that remain difficult to distinguish up to the matching copy scale. The inverse square root of the cutoff comes from a conditional binomial peak.
4. [Binary settings](settings.md) gives click probabilities and scores. At half transmission, the low entries use a centered measurement and two other settings share the high and intermediate entries. A different split works for all fixed transmissions with four settings.
5. [Converse with feedback](converse.md) uses number mixtures. Approximate inversion forces two large coefficients of opposite sign or an expensive offset. When loss is strong enough, even a third coefficient cannot help both signs.

## Why the hard target changes

On diagonal targets the count contains all relevant information for number mixtures. At half transmission the most difficult diagonal recovery has base 5. The worst unrestricted target has base about 5.94949. It reads the relative sign on many pairs of number states. Their lost-photon contributions cancel everywhere except in one pair of received matrix elements.

For two binary settings the cost rises to base 6. **Parity alone** forces this extra cost. A target that is easier with a full detector can therefore expose the limitation of a restricted one.

The rates assume ideal control, a hard cutoff and fixed known loss. The four-setting upper bound and the one- and two-setting obstructions hold across the entire open interval of transmissions. A general criterion for when three settings suffice remains open. See the [verification guide](../verification/README.md) and [literature comparison](../references/RELATED_WORK.md).

## [How clean must the detector bit be?](extension.md)

Known independent flips of probability p ≤ 1/4 add order p·9ᴺ to the half-loss copy bound even with unrestricted adaptive choices of binary effects.

## [One noisy bit after several received copies](grouped-reports.md)

At half transmission, collecting up to L copies before each noisy binary report divides the detector penalty by L until the ideal collective limit is reached.
