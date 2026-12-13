# Writing notes — Step 01: spatial analysis of FC4 class membership (H2)

Source: Final results/01_classmemb/results (run 13 Dec 2026; 999 permutations/simulations). Matches Latent GOLD posteriors (max diff 2.86e-06). N = 366 respondents, 144 ZIPs, main weights k = 8 (27% of neighbour links within same ZIP).

## Key message for H2
- Raw clustering exists (description): Pragmatists and Environmentalists clearly clustered (Moran p ≤ .004 probability; ILR p .02–.04), robust to k = 4/8/16; Environmentalists also at ZIP level (p .006). Status quo classes weak (p .05–.22).
- Beyond travel time (test): no Moran test significant for any class, weights or ZIP level (all p ≥ .16).
- Simulation null from fitted LCM: observed clustering not larger than the model itself generates (p_model .37–.76).
- GAM s(tt) vs s(tt)+s(x,y): only a smooth east–west plane (edf ≈ 2) for Pragmatists (ILR p .005) and the small class (ILR p .002); not robust in quasibinomial (p .16, .08). Environmentalists and Status quo: nothing (p .25–.65).
- Sentence: "Spatial clustering of preference classes is explained by distance to the coast (and attitudes) — not local hotspots beyond distance."

## Reviewer hooks
- R1.1/R2 circularity: raw = description; beyond-tt + model-based null = test.
- R1.3/R2 compositional: ILR main, quasibinomial robustness, eps 1e-6 vs 1e-3 same conclusions.
- R2 ZIP concerns: k4/k8/k16 + ZIP-level analysis, same conclusions.
- R2 diagnostics: one pre-defined nested F test (ML).

## Caveats to mention
- Small class quasibinomial GAM overfits (edf 33, dev. expl. 34%) — report ILR as main.
- Concurvity s(x,y) with s(tt) = 0.36 (moderate).
- k4 weights not forced connected (20 sub-graphs); main weights connected at k = 8.
