# Reproducing the readout checks

Run these commands from the repository root with Python 3, NumPy and SciPy. The checks use double precision and the HiGHS linear programming solver included in SciPy.

```bash
python3 -B verification/check.py
python3 -B verification/three.py
python3 -B verification/four.py
```

Run only the small matrices or the large-cutoff calculation with either command below.

```bash
python3 -B verification/check.py --section finite
python3 -B verification/check.py --section saddle
```

All three scripts exit with an error if a comparison fails. The [baseline checks](check.py) print two PASS lines and fifteen numerical rows. The [three-setting checks](three.py) print the exponential bases and two more PASS lines. The [four-setting checks](four.py) print four comparisons and one PASS line. The fixed seeds for the complex Hermitian test matrices are 4729, 9017 and 1138, respectively.

## Small matrices

The finite suite covers cutoffs 3, 6 and 9 at transmissions 0.35, 0.50 and 0.80, plus cutoff 14 at transmission 0.50. At each point it uses three observables, a complex Hermitian contraction, parity and the signed shift chosen for the difficult pair. The dimensions include both endpoints of the Fock interval.

| Test | What to check |
|---|---|
| Inversion | Construct the forward channel from beam-splitter Kraus operators. Apply its adjoint to the proposed inverse observable and compare with the original target. |
| Negative control | Replace every alternating sign in the inverse by a plus sign. On a one-photon input this gives twice the loss probability for the vacuum projector, whose correct expectation is zero. |
| Hard pair | Build the two positive source mixtures explicitly. Verify their expectation gap of 0.4 and the cancellation of all but one conjugate pair of received entries. Compare root fidelity from a full matrix calculation with the two-level formula. |
| Diagonal targets | Check both moments of the parity statistic and the chi-square bound for the two diagonal alternatives. Solve a linear program for the smallest maximum absolute statistic at uniform bias 0.04. |
| Weighted rows | Sum the received populations over all input number states. Compare every weighted squared row norm against the finite binomial envelope from Jensen's inequality and the largest atom of each conditional distribution. |
| Binary settings | Check the effect eigenvalues, reconstruct the mean from the assigned scores, and compare second moments with the analytic bounds for two settings and the grouped construction. |

The baseline grouped construction divides the index interval into consecutive blocks as evenly as possible. Half transmission gives 13 blocks and 26 labeled settings when at least 13 levels are present. At cutoff 14, two blocks contain two levels each. The code counts a zero score on every nonclick and includes the probability of selecting each block and sign.

## Three settings at half transmission

The second script tests the sharper schedule at cutoffs 3, 10, 20 and 21 with the same three types of observables. Cutoff 20 puts level 19 exactly on the 95% boundary. Integer comparisons assign that level to the lower square. The test splits this square again at mean index 81% of the cutoff and checks the two positive majorants, the low block norm, all three binary effects and the estimator moments.

The low, middle and high remainder bases are approximately 5.928385, 5.939139 and 5.488158. They must all lie below the collective base 5.949490, itself below the two-setting base 6. The separate normalization inequality is also checked. The script computes the mean from the click and nonclick scores and applies the physical adjoint. The operator norm of the residual must be below 2e-6. This allows for roundoff when subtracting large signed scores.

Two controls isolate different mistakes. Moving the mean-index split from 81% to 82% spoils the low-block exponent bound. Discarding the third setting's nonclick score biases even the vacuum expectation. The numerical comparisons test the construction. Minimality of three settings also uses the analytical lower bound for every two-setting protocol.

## Four settings across transmissions

The [four-setting test](four.py) builds both sign pairs and checks the combined mean and worst second moment with the beam-splitter channel. It tests eight finite matrices, checks the split interval at 97 efficiencies and prints the sufficient strong-loss condition at four points. The control deletes the coherences crossing the split and must fail to reconstruct the input observable. The finite matrices cover cutoffs 4 and 7, with cutoff 5 replacing 7 at transmission 0.10 to limit cancellation error. The analytical interval proof covers every fixed transmission strictly between zero and one.

## Large cutoffs

The final column is the squared inverse weight sum times the probability of receiving the chosen photon count from the top Fock state, rescaled by the predicted exponential and square-root factors. The script computes this number twice, once with log binomial coefficients and once with normalized binomial probabilities. The two evaluations must agree to relative tolerance 2e-9.

| Transmission | Cutoff | Chosen count | Rescaled value |
|---:|---:|---:|---:|
| 0.30 | 8192 | 5997 | 0.895363 |
| 0.50 | 8192 | 6253 | 0.936380 |
| 0.80 | 8192 | 7037 | 1.146005 |

The rows test the predicted scale of a particular witness. They do not compute the optimal risk. The linear program concerns a biased single-copy statistic. The converse for arbitrary estimators with adaptive settings and the asymptotic bounds require the analytical arguments in the [scientific account](../README.md).

## [How clean must the detector bit be?](../science/extension.md)

Run `python3 verification/check_extension.py` from the repository root with Python 3.11 and the standard library. Successful execution ends without an assertion failure. The finite examples exercise the calculation under the assumptions on the linked page. The general conclusion uses the proof there.

## One noisy bit after several received copies

[Proof](../science/grouped-reports.md)

Run `python3 verification/check_grouped_reports.py` from the repository root using Python 3.10 or later. The test enumerates signed input polynomials, applies thinning directly and checks the uniform derivative of the block OR inverse below its saturation cap. The final line is `OK`. The finite test illustrates the argument. The general guarantee follows from the proof.
