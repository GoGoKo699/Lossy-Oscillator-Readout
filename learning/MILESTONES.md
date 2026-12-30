# Thirty milestones for lossy oscillator readout

[Source bridge](BRIDGE.md) · [Worked example](TUTORIAL.md) · [Theorem](../science/model.md)

The first twelve questions connect a single photon to a statistical decision. The remaining eighteen follow two lines of argument, the cost imposed by the channel and the extra cost imposed by a short list of settings. Each entry names the earlier ideas it uses and points to a place to check the reasoning.

## Background and preliminaries

### M01 · Which states can the source emit?

Start with the [experiment](../science/model.md). Count N + 1 levels, including vacuum, and explain why a bound on mean energy alone would allow states outside this space.

### M02 · What does a number distribution leave out?

From M01, compare the two signs in an equal superposition of two different number states. Explain why their populations agree while their off-diagonal entries differ. See [Watrous §2.1](https://cs.uwaterloo.ca/~watrous/TQI/TQI.2.pdf).

### M03 · Where does a lost photon go?

Use M01–M02 to read the [loss operators](../science/model.md). Explain why both indices of a matrix unit shift by the same lost number when the environment is traced out.

### M04 · What counts reach the detector?

Specialize M03 to i input photons. Derive the binomial law with i trials and success probability η, including the chance of detecting nothing. Check the [number statistics](../science/inversion.md).

### M05 · Which expectation is requested?

Use M02–M04 to distinguish an observable of the source from the same observable measured on the transmitted state. Explain why supplying A in advance permits a different measurement for each task. See the [model](../science/model.md).

### M06 · How can a detector bit carry a real number?

Following M05, choose a click effect and assign a score to each outcome. Compute the mean and second moment separately using the [measurement bridge](BRIDGE.md).

### M07 · What changes when a setting is recorded?

From M06, compare pooling all clicks with storing a pair consisting of the setting and bit. Explain how a label can select the sign of a score. See [binary measurements](../science/settings.md).

### M08 · How does error determine the number of shots?

Use M06 to bound the variance of an average of independent scores. Apply Chebyshev's inequality at error ε and success probability 2/3. Identify the role of a uniform second-moment bound in the [averaging rule](../science/inversion.md).

### M09 · Why can a good estimate distinguish two sources?

Use M05 and M08 to place a decision threshold between target values separated by more than 2ε. Relate the error guarantee to equal-prior discrimination in the [bridge](BRIDGE.md).

### M10 · How close can the received states be?

After M09, use root fidelity and its behavior under tensor products to limit the success of a joint test. Check the factor of two in the exponent against [Watrous §3.2, Theorem 3.33](https://cs.uwaterloo.ca/~watrous/TQI/TQI.3.pdf).

### M11 · How does feedback enter the comparison of two sources?

Combine M07 and M09. Condition on a shared record of earlier outcomes and explain why the same selection rule applies under either hypothesis. Locate the conditional click laws in the [converse](../science/converse.md).

### M12 · What makes a comparison fair?

Combine M05 and M07–M11 to state the [minimax problem](../science/model.md). Identify who chooses A, who chooses the state, which resources persist across shots and which guarantee must hold uniformly.

## Narrative and innovation

### M13 · Can the detector reproduce the source mean?

Use M03 and M05 to derive the adjoint equation for B. Follow the [inverse](../science/inversion.md) to see why alternating terms remove the effects of different numbers of lost photons.

### M14 · How large can the correction be?

From M13, bound each signed term by its positive counterpart on the identity. Interpret the resulting diagonal matrix R as a simultaneous bound on both signs of B. See [inversion](../science/inversion.md).

### M15 · Why does parity amplify noise?

Combine M04 and M13. Calculate the alternating score for each received count and its second moment for a number-state source. Identify the base a in [number statistics](../science/inversion.md).

### M16 · Could biased estimation beat this diagonal rate?

Use M09 and M15 to interpret the signed perturbation of the number distribution. Check how common positive mass makes both alternatives physical and bounds their statistical distance. See the [diagonal lower bound](../science/inversion.md).

### M17 · Which large entries of B matter?

Combine M04, M08 and M14. Weight the squared entries by the total probability of reaching their number levels across the input basis. Explain why a trace bound covers coherent inputs in the [collective proof](../science/collective.md).

### M18 · Where does the square-root factor come from?

From M17, identify the two binomial laws in the inverse coefficients. Explain how a largest conditional probability of order one over the square root of N enters the [weighted bound](../science/collective.md).

### M19 · How can many coherences leave only one?

Use M02, M03 and M13 to follow the alternating phases of the [hard pair](../science/collective.md). Check that the states are mixtures of physical superpositions and their output difference has just one pair of conjugate entries.

### M20 · Why choose this particular number gap?

Use M18–M19 to place the surviving count near the center of the conditional binomial law for typical indices in the inverse sum. Relate that choice to the inverse weight sum in the [collective lower bound](../science/collective.md).

### M21 · Why can no joint measurement do better?

Combine M10 and M19–M20. Bound the fidelity defect using the population in the surviving two-level block. Compare with M16–M18 to explain the strict separation of D and a in the [theorem](../science/model.md).

### M22 · What does one fixed setting pay for?

Apply M06 and M14. Rescale B to a valid effect and explain why every shot pays for the largest possible magnitude. Check the [one-setting construction](../science/settings.md).

### M23 · What can a second label save?

Use M07 and M14 to split the signed signal between two positive effects. Derive the contribution of rare clicks to the second moment and identify b in the [two-setting construction](../science/settings.md).

### M24 · How can a lower bound cover nonlinear estimates?

Combine M11–M12 and M15. Follow the [testing and duality argument](../science/converse.md) from indistinguishable input perturbations to an approximate representation of parity by the click laws.

### M25 · Why does the parity argument need both signs?

Use M13 and M24 to compare the corrected scores at counts N and N − 1. Explain how an offset or two large coefficients force the costs in M22–M23. See the [restricted converse](../science/converse.md).

### M26 · How do four settings handle every fixed transmission?

Use M17, M21 and M23. Explain why the lower square of B can use one pair of effects and why the other pair must also include its cross terms with higher levels. See the [four-setting proof](../science/settings.md).

### M27 · How can three settings suffice at half transmission?

After M22–M23 and M26, separate the low, middle and high contributions. Identify which one uses both bit values and how the other two share a signed pair of settings. See [three settings](../science/settings.md).

### M28 · What prevents a three-setting solution at strong loss?

Combine M24–M25 with the [tilted binomial argument](../science/converse.md). Explain why an extra coefficient can help only one sign when the relevant tail lies beyond the offset scale. Test the condition at η = 1/10.

### M29 · What could falsify a proposed implementation?

Using M13, M19 and M27, predict what changes if the inverse signs are dropped or a nonclick receives the wrong score. Compare these predictions with the [numerical checks](../verification/README.md) and identify the asymptotic claims that still require proof.

### M30 · How many settings are enough?

Bring M21 and M25–M29 together. Use matching bounds to explain the minimum of three at half transmission and four at one tenth. Explain why the stated tests leave some efficiencies unclassified and why equal asymptotic order leaves finite budgets and hardware costs open. Return to the [theorem](../science/model.md).

## Apply the final milestone

Invert half thinning on a point mass at level two minus vacuum. Separate the positive and negative inputs and find an effect attaining their output variation distance.

[Compare with the derivation](../science/extension.md) · [Reproduce a finite case](../verification/check_extension.py)
