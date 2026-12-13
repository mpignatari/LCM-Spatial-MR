# Writing notes — Step 02: assumption checks of the spatial GAMs (FC4)

Source: Final results/02_assumptions/results (run 13 Dec 2026). Outcome: ILR balance per class, raw and beyond travel time.

## Isotropy (Gustavo; thin plate assumes direction-independent dependence)
- Directional semivariograms (N-S, NE-SW, E-W, NW-SE; ±22.5°): at lags < 60 km, directional semivariance = 0.91–1.07 of omnidirectional; max/min ratio 1.09–1.16 across classes → no meaningful anisotropy where most neighbour pairs are.
- Divergence only at > 90 km in E-W direction (few pairs, 179–470) = coast-inland gradient already captured by travel time / the linear E-W trend in step 01.
- Anisotropic tensor te(x,y) never beats isotropic thin plate: ΔAIC = +1.5 to +2.0 in all 8 fits → isotropic thin plate adequate.
- Formal Maity–Sherman test (spTest) not run: spTest and its dependency geoR are archived and not installable for R 4.6. Directional variograms + te vs tp comparison answer the question.

## GAM diagnostics (R2)
- Basis dimension: k-index 0.96–1.04, all p ≥ .14 → k sufficient (edf ≈ 1–2 anyway).
- Residual Moran's I of all GAMs (s(x,y), s(tt), s(tt)+s(x,y)): all p ≥ .17 → no leftover spatial dependence.
- Residuals of Gaussian GAMs on ILR are non-normal/bimodal (posteriors near 0/1 → ILR piles up at the extremes). F-test p-values approximate → rely also on distribution-free evidence (permutation Moran, simulation null) and quasibinomial robustness; conclusions agree.
- Concurvity: travel time is almost fully a function of location (pairwise 0.998), location only partly explained by travel time (0.36, step 01). This is the circularity itself; it makes the beyond-tt s(x,y) test conservative (low power) — state it.
