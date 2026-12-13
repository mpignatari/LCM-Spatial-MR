# Writing notes — Step 04: final maps of FC4 class membership (R1.2, R1.3, R1.9, R2)

Source: Final results/04_maps/results (run 13 Dec 2026; 500 draws).

## Method
- Map model: fractional multinomial logit (Mullahy 2015) of the 4 posterior probabilities on location (east, north per 100 km), robust (sandwich) SE. Probabilities sum to 1 by construction, no renormalisation.
- Why not GAM maps: per-class quasibinomial GAMs overfit the small class (edf 33; 96% "hotspots"), surfaces summed 0.82–1.88 (renormalisation = what reviewers criticised); ILR back-transform = geometric centre → Pragmatists ~98% everywhere. mgcv multinom ignores fractional weights. Plane justified: GAMs choose edf ≈ 2; quadratic terms do not improve fit (ΔlogL 2.9 for 9 parameters).
- Uncertainty: 500 KR draws of LCM (step 03) × one draw of map-model coefficients each → SD per grid cell (LCM + map model). Fading = SD; dominant map fading = share of draws agreeing.
- Grey mask: > 50 km from any respondent (997 of 2,657 cells, mostly eastern Oregon). 10 km grid.

## Results
- Map-model gradients (ref. Pragmatists): Environmentalists west (−1.04, z −5.6) and north (+0.76, z 6.3); Status quo west (−0.81, z −2.9) and north (+0.38, z 2.5); small class no gradient (z −0.6, −1.7).
- Dominant class (unmasked cells): Pragmatists 87.5%, Environmentalists 12.2% (north/central coast), SQ 0.3%, small class 0.
- Certainty: median agreement 98%; ≥ 80% agreement in 83% of cells; uncertain band = coast–Willamette transition and south coast.
- Median SD of mapped probabilities: .08, .07, .05, .05; highest at the edges of the data (southern/eastern clusters).

## Caveat for text
Location gradient ≠ effect beyond travel time: east-west largely is distance to coast; tests beyond travel time (steps 01, 03) remain null.

## Figures
- Main text: map_dominant_FC4 (Fig.), map_classprob_FC4 (Fig.).
- Appendix: map_classprob_sd_FC4.
