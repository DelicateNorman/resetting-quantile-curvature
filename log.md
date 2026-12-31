# Development and verification

29 December 2026 in California, 30 December 2026 UTC. [Selected actions](actions.jsonl) use modification times of local source snapshots, working drafts and computations converted to UTC. The record is partial.

## Scope

We checked Evans and Majumdar [1] for the backward equation, mean and long-time pole, Belan [2] for the small-rate variation of a quantile, Biroli et al. [3] for independent and common resets, and Vatash et al. [4] for the rank means and their optimal rates. The last paper motivated our work on how rate optimization depends on the required number of arrivals. We searched Physics Commons and GitHub for resetting, quantiles and the recent study. The unknown-distance optimization problem uses different data and a different objective. We found no source settling the present convexity question.

## Development

* A numerical comparison using convolutions of survival functions suggested testing the time derivative of the rate sensitivity of log survival divided by time. The normalization matters near the maximum of the decay exponent. The resulting sign test is restricted to the rate interval where that exponent increases.
* The jump across the negative real cut and the pole were checked by direct complex substitution. As the rate approaches zero the pole approaches the endpoint of the cut. Subtracting a simple kernel leaves a smooth remainder bounded by inequalities affine in the spectral integration variable squared and the pole parameter. We verified the repeated-node formulas at zero, the Gaussian second and fourth moments and the cutoff for the large-argument estimate separately.
* Above the maximum of the exponent we used a weighted renewal estimate. For powers of the signed kernel, the lower bound needs the sum over possible positions of a negative factor. Including that multiplicity gives the squared denominator on page 14, sufficient for strict increase.
* The ratio of beta densities and the one change of sign give the optimal-rate ordering even if minimizers are nonunique. At zero rate some rank means diverge, so dominance by integration needs separate treatment of infinite values. We checked that the convergence back to a quantile uses ranks away from both ends.

## Verification

The finite interval tests passed with python-flint at 90 bits. An early trial upper bound of 3.1 on the derivative of the rate function failed near the upper parameter edge. We used the valid upper bound 3.3 throughout the proof. A second run at 170 bits changed the subdivision criterion and switched to direct evaluation above 2.3 in place of 2.9. It passed with 2562 and 2154 leaves. Six separate negative controls failed as required. They tightened the lower and upper remainder intercepts to −0.100 and −0.108 individually, changed the corresponding derivative bounds to 0.054 and 0.050 individually, doubled the first term on the right of (12), or lowered the scalar bound on the second tail sum to 0.257.

The separate high-precision diagnostic compares Talbot inversion with a complex quotient on the cut at sixteen points. All discrepancies were below $10^{-27}$ in relative value. For $Q=Q_r$ the derivatives are $\partial_r Q=Q*Q-tQ$ and $\partial_r^2 Q=2Q*Q*Q-2t(Q*Q)+t^2Q$ by the renewal transform. The script inverts these terms and the required time derivatives to calculate the curvature at fixed fraction by implicit differentiation. Direct integration of the weighted absolute and negative derivatives through index eight also passed. Runs at 42 and 65 decimal digits agreed to all printed digits. Two clean copies reproduced the output with warnings treated as errors.

These diagnostics give no sign certificate for arbitrary quantile curvature. The interval checks prove the auxiliary bounds used in the comparisons of survival curves. No claim of uniqueness of the general rank optimizer is made unconditionally.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, independent checks, computation and writing.
