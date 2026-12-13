# Writing notes — Step 03: first-stage (LCM) uncertainty in the spatial tests (R1.2)

Source: Final results/03_uncertainty/results (run 13 Dec 2026; 500 Krinsky–Robb draws from FC4 vcov; Rubin's rules; D2 rule for GAM F tests).

## Why
Posterior class probabilities are estimates, not data. Step 01 treated them as known → p-values too optimistic (R1.2). Here: 500 parameter draws → recomputed posteriors → tests repeated → pooled.

## Results
- Raw Moran (ILR, k8), point → pooled p: Pragmatists .036 → .086; Environmentalists .017 → .059; SQ .22 → .20; small .06 → .11. LCM uncertainty = 53–58% of total variance for the two main classes. Pooled I ≈ point I (0.045 vs 0.043; 0.049 vs 0.050).
- Moran beyond travel time: all pooled p ≥ .30 (unchanged: nothing beyond distance).
- GAM s(x,y) beyond tt: Pragmatists p < .05 in 76% of draws but pooled p_D2 .51; small class 90% of draws, pooled .10; Env and SQ never. → east–west plane descriptive only.
- WTP 95% KR intervals: all signs as before; C3 MR includes 0 (−2.4 to 5.4); C4 carbon includes 0 (−30.3 to 8.2); C3 carbon just excludes 0 (−9.0 to −0.1).
- Class shares 95%: C1 .33–.57; C2 .17–.39; C3 .14–.24; C4 .04–.16.
- Mean SD of respondent probabilities across draws: .13, .12, .06, .06.

## Message
Raw clustering of the two main classes: moderate, significant at 10% after uncertainty. Nothing beyond travel time. Conclusions robust in direction; uncertainty widens intervals, does not change the story.

## Paper sentence
"To propagate first-stage uncertainty, we drew 500 parameter vectors from the asymptotic distribution of the LCM estimates (Krinsky & Robb, 1986), recomputed posterior class probabilities for each draw, repeated the spatial tests, and pooled results using Rubin's rules (Rubin, 1987; Li et al., 1991)."
