# What is inherited and what is established here

[Scientific account](../science/README.md) · [Bibliography](references.bib)

## From direct readout to reconstruction

[Krisnanda et al.](https://arxiv.org/html/2503.10436v2) map oscillator expectations to an ancillary qubit in circuit QED. Their supplemental Sections II and VII.2 discuss measurement design and the effects of loss. This motivates a binary measurement primitive. Here the attenuation occurs before every allowed operation. Our effects are ideal mathematical designs. Implementing them with a specified Hamiltonian and bandwidth requires separate work.

[Su et al.](https://arxiv.org/abs/2008.06670) mitigate loss in Gaussian boson sampling probabilities. [Taylor et al.](https://arxiv.org/abs/2403.05252) derive a signed inverse of photon loss and analyze cancellation with physical operations such as noiseless amplification and photon subtraction. We use the finite matrix form of that inverse in the Heisenberg picture. The new question concerns the optimal worst-case copy budget when the source is unknown and one may act only on received states.

[Banaszek](https://arxiv.org/pdf/quant-ph/9801059) treats the instability of loss-corrected parity in Section III, including the alternating weight in Eq. (20). Our [diagonal comparison](../science/inversion.md) additionally gives a two-source bound for any estimator at a hard cutoff. The [off-diagonal example](../science/collective.md) shows why parity alone underestimates the unrestricted worst case.

## Statistical resources

- [Zhao et al.](https://arxiv.org/pdf/2203.04862) optimize the absolute coefficient sum in a signed decomposition of a retrieving map, including a reduction to two channels. Their Eqs. (28)–(30) concern the cost of that decomposition. Here a label specifies a binary effect, and the chance of the rare outcome enters the second moment. Equal score ranges can have exponentially different costs.
- [Tsubouchi, Sagawa and Yoshioka](https://arxiv.org/pdf/2208.09385) give an inverse-observable variance bound for unbiased estimation in Supplemental Eqs. (S12)–(S13). Their reasoning explains the direct spectral measurement of the corrected observable. We evaluate the worst weighted variance scale for this loss model and use actual state pairs to cover biased estimation at fixed confidence.
- [Takagi, Tajima and Gu](https://arxiv.org/abs/2208.09178) give general information-theoretic lower bounds for mitigation. We use the same testing principle. The specific input mixtures here isolate a single received coherence, and a separate finite linear program treats adaptive binary settings.
- [Fawzi, Oufkir and Salzmann](https://doi.org/10.1103/qd1c-1fk9) study fidelity estimation from specified binary measurement families, including displaced parity for continuous variables. Our target may be any Hermitian contraction. We optimize the effects themselves and count how many different ones are available after fixed attenuation.

The statistical tools include finite linear programming duality, binomial concentration, the chain rule for relative entropy, Pinsker's inequality and standard state discrimination. [Watrous](https://cs.uwaterloo.ca/~watrous/TQI/) supplies the measurement and fidelity background. The [bridge](../learning/BRIDGE.md) fixes conventions.

## Related oscillator questions

[Photon-Loss-Certification](https://github.com/GoGoKo699/Photon-Loss-Certification/tree/37e26c5b3702ca73c660e5d501d7baf77a66c4de) studies parity and Wigner negativity under moment and calibration promises. A hard maximum number, a fixed bounded target and a limit on detector settings change both alternatives and resources. [Fock-Coherence-Readout](https://github.com/GoGoKo699/Fock-Coherence-Readout/tree/2a9233d6b54c66d15f213d4914124a40458828d1) prices control time for the sign of a specified superposition during loss. Here arbitrary operations are allowed after attenuation and the resource is the number of independent outputs.

The results here combine a sharp cutoff-dependent copy law with a setting-count separation. The inverse channel, parity correction, ancilla readout and two-point testing principle are established ingredients. The comparison is scoped to these operational models.
