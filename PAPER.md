# A re-check of the Gaia DR4 microlensing catalogue for dark heavy lenses, with rules fixed in advance: a reproduction, a null result on primordial-black-hole signatures, and an exploratory refit of one candidate

**Ethan James**

*Version 0.1.2, 4 December 2026 (first released 3 December 2026). Not peer reviewed. Machine-assisted: see "How this was made".*

*Archived at doi:10.5281/zenodo.24809466 (all versions). Code and results: https://github.com/ethanrjames3-afk/gaia-dr4-microlensing-check*

*Changed since 0.1.0: Section 2 now compares with the consortium's published table of 192 lens masses (0.1.1); Section 5 now tests eight candidate explanations for the control event's low Einstein radius, none of which accounts for it (0.1.2).*

## Summary

Gaia Data Release 4 lists 1,360 microlensing events with, for the first time, an astrometric Einstein radius and a microlensing parallax per event; together they give the lens mass. The Gaia consortium (DPAC) has already published masses for 192 events and named 11 black-hole-mass lens candidates (Wyrzykowski et al. 2026). We repeated the catalogue-level search under rules written down before we opened the table's mass-related columns (but after reading DPAC's paper; see Section 1), and asked whether anything in it points to primordial black holes.

- **It does not.** Under our rules no event reaches a black-hole or neutron-star tier, and the eight events away from the Galactic plane, where lenses in a dark halo would be easiest to see, show no heavy dark-lens signature. We derive no limit on the primordial-black-hole fraction of dark matter, because that needs Gaia's detection efficiency.
- **Most of this is a reproduction.** Our reading of the table matches DPAC's counts.
- **The archive values need care.** Stated errors on the Einstein radius under-state the scatter, and most microlensing-parallax errors are stored as zero.
- **Fourteen dark-lens candidates proposed from Gaia DR3 light curves (Kruszyńska et al. 2024) are not confirmed by the DR4 astrometry**, though the test has little power. We did not find this comparison elsewhere.
- **An exploratory refit of DPAC's strongest candidate, GaiaDR4-ULENS-0826, from the epoch data** reproduces its Einstein radius with three separately written codes (4.6 ± 0.5 mas). It remains a dark-lens *candidate*: a lens below 1.4 solar masses is not supported in any variant we ran, but a lens of 3 solar masses is not excluded under harsher error or blending assumptions, and the same method recovers only two thirds of the known Einstein radius of a control event for reasons we could not identify.

Nothing here is a detection or a confirmation of a black hole, primordial or otherwise.

## 1. Data and rules

Data: `gaiadr4.vari_microlensing` (1,360 rows), alert names, positions, and DataLink epoch astrometry and photometry for six sources, all from the ESA Gaia archive on 3 December 2026.

The lens mass is M = θ_E / (κ π_E) with κ = 8.144 mas per solar mass. In the catalogue π_E comes from a light-curve fit with parallax and no blended light ("level 2"), and θ_E from a linear fit to the along-scan astrometry with the light-curve parameters held fixed ("level 3").

Rules were fixed in `results/gaia_ml/prereg_frozen_2026-12-04T0000Z.json` (SHA-256 in `prereg.sha256`; `prereg.json` is the same file with the later `changes` log) after downloading the table but before opening its mass-related columns. The rules were not deposited anywhere public, so the timestamp is our own. They were **not blind to DPAC's results**: before freezing we had a summary of DPAC's paper, including its candidate table with the 11 black-hole-mass values, parallax errors printed as ±0.0000, and second-hand reports that the control event Gaia19bld reads low in the catalogue. The rule that treats zero errors as missing was written with that knowledge. The frozen file lists what was known. They set: validity cuts (failed fits and zero errors), a rescaling of θ_E significance by the table's own scatter, a blending gate (the level-1 blend factor must be consistent with no blend, since levels 2–3 assume none), physical-consistency cuts, mass tiers that use a lower limit when π_E is not measured, exclusion of events DPAC flags as problematic, the list of earlier candidates to test with their published predictions, controls, and the wording. The file's `changes` list records one later addition (Section 5), made after the catalogue results were read and therefore exploratory.

## 2. Catalogue pass (a reproduction)

Our counts match DPAC's: 1,276 valid astrometric fits, 84 failed fits stored as zeros, 298 negative Einstein radii.

**Reliability of the archive values.**

![Einstein radius significance](figures/fig1_thetaE_significance.png)

- 380 events have a positive θ_E at three or more stated sigmas, but 105 have a *negative* (unphysical) θ_E at the same level; at five sigmas the counts are 245 and 74. The robust width of θ_E/σ over the table is 2.7. Real signals widen that distribution, so 2.7 over-states the error inflation, but the stated errors clearly cannot be used at face value. A wrong parallax direction also flips the sign of θ_E, so the negative values are unreliable fits rather than pure noise.
- Both π_E component errors are stored as exactly zero for 864 events, one for 306, neither for 190. ESA's known-issues page already notes zero "paczynski errors" in this table.

**Outcome.** With θ_E required at three rescaled sigmas and the other gates applied, 11 events pass, none of them into a black-hole or neutron-star tier. This is a narrow statement: 1,170 of the 1,360 rows have a zero π_E error and so could not enter any tier under the rules. Four of those pass every other gate with a point-estimate mass above 1.4 solar masses (`results/gaia_ml/heavy_but_piE_error_missing.csv`): #0094, #0203 (Gaia18ajt) and #0652, whose astrometric fits are poor (χ²/dof 12–24) and whose point masses (6–39 solar masses) carry no usable uncertainty, and #0826, refitted in Section 5.

**DPAC's 11 black-hole-mass candidates, as archived.** Eight have both π_E errors stored as zero and two more have one; seven have θ_E below three stated sigmas; three fail our blending gate. Two (#0826, #0866) show θ_E above three rescaled sigmas. DPAC itself calls these classifications highly tentative.

**DPAC's published table of 192 masses** (ancillary file of arXiv:2612.04044; read after our first release, so this comparison is outside the rules fixed in advance; `results/gaia_ml/partA_dpac_mass_table_summary.json`).

- It reproduces: all 192 rows match the archive, the Einstein radii are the archive's level-3 values, and DPAC's median masses equal our point estimates θ_E/(κ π_E) (median ratio 1.000).
- 65 of the 192 have a π_E uncertainty of zero in DPAC's own table (both archive components zero), so their quoted mass errors reflect θ_E alone and the selection cut π_E/σ > 1 is passed trivially. The table's ReadMe notes that some formal parallax uncertainties are zero in the input fit. A further 79 have one component at zero; 48 have neither.
- 99 of the 192 have θ_E below three stated sigmas (55 below two); 21 reach three rescaled sigmas. 44 fail our blending gate.
- By class: of the 11 black-hole-mass candidates, eight have zero π_E uncertainty in DPAC's table, seven have θ_E below three stated sigmas, and three are blended; of the 17 neutron-star-mass candidates, nine have zero π_E uncertainty and five have θ_E below three stated sigmas.
- Requiring θ_E at three rescaled sigmas, our blend and fit gates, both archive π_E errors non-zero and π_E at three of DPAC's sigmas leaves four of the 192: #0018 (Gaia19bld, 0.91 against a published 1.13 solar masses), #0055 (0.14), #0088 (1.2) and #0116 (0.73). None is in the black-hole or neutron-star class.

## 3. Primordial-black-hole-specific checks

Compact objects making up a dark halo would lens stars in the Magellanic Clouds and at high Galactic latitude, where stellar lenses are rare. Of 1,360 events, 1,028 lie at |b| < 5°, 323 at 5–20°, and eight elsewhere: two towards the LMC (Gaia18cta, Gaia19eie; DPAC judges both consistent with self-lensing) and six at |b| of 22–37°. None has a usable astrometric signal; the two with large catalogue θ_E fail the fit gates, one being a DPAC-flagged problem event.

About 45 percent of the table (605 events) was selected from the literature rather than found by Gaia's own pipeline, so the sky distribution reflects where other surveys look. This is one reason we quote no rate or dark-matter-fraction limit.

## 4. Test of the Gaia DR3 dark-lens candidates

Kruszyńska et al. (2024) estimated lens masses for 14 Gaia DR3 events from light curves and Galactic priors and tabulated a predicted Einstein radius for each solution. We took, per event, the lowest and highest 1σ edge over all their solutions and compared it with the DR4 astrometric value (errors rescaled by 2.7).

| DR3-ULENS | DR4 no. | Published mass range (M☉) | Predicted θ_E (mas) | DR4 θ_E ± stated error (mas) | Rescaled error | Verdict under the frozen rule |
|---|---|---|---|---|---|---|
| 025 | 0109 | 0.2–2.7 | 1.06–8.28 | 0.63 ± 0.17 | 0.47 | consistent |
| 035 | 0155 | 0.3–1.3 | 0.97–3.97 | −1.62 ± 0.35 | 0.94 | below prediction (see text) |
| 069 | 0282 | 1.5–7.1 | 1.01–3.95 | 3.38 ± 0.25 | 0.68 | no usable fit (χ²/dof 33) |
| 073 | 0298 | 4.3–11.9 | 1.37–3.11 | 0.17 ± 0.27 | 0.75 | consistent |
| 088 | 0361 | 2.7–7.6 | 1.38–3.53 | 0.82 ± 0.28 | 0.77 | consistent |
| 089 | 0368 | 0.2–2.7 | 0.26–5.09 | 0.88 ± 0.31 | 0.84 | consistent |
| 097 | 0385 | 0.3–4.6 | 0.37–1.82 | 1.72 ± 0.23 | 0.62 | consistent |
| 118 | 0485 | 0.1–0.9 | 0.76–6.37 | 1.68 ± 0.37 | 1.02 | consistent |
| 142 | 0613 | 0.3–6.7 | 0.38–10.06 | −1.85 ± 0.50 | 1.36 | consistent |
| 155 | 0660 | 1.1–2.9 | 1.08–2.24 | 0.53 ± 0.72 | 1.97 | consistent |
| 270 | 1099 | 0.1–1.9 | 0.16–4.06 | 0.47 ± 0.91 | 2.49 | consistent |
| 343 | 1316 | 1.1–5.2 | 0.70–3.35 | −2.54 ± 2.40 | 6.55 | consistent |
| 353 | 1343 | 2.0–9.8 | 1.88–7.78 | 0.90 ± 1.78 | 4.84 | consistent |
| 363 | – | 0.2–2.1 | 0.53–5.34 | – | – | not in the DR4 table |

"Consistent" here is weak: with rescaled errors the two-sigma intervals are wide. No event shows an astrometric signal at three rescaled sigmas with a usable fit, so none is confirmed. For the two leading black-hole-mass candidates (073 and 088) the DR4 values sit below the predicted ranges but within the errors; Section 5 refits them. The "below prediction" verdict for 035 is an artefact: 22 of its transits are flagged as blended or multi-peaked, and without them θ_E is −0.2 ± 0.4 mas.

## 5. Exploratory refits from epoch data

The frozen rule selected only the control and ULENS-035 for refitting. After reading the catalogue results we added ULENS-073, ULENS-088 and DPAC's #0826 and #0866; these four are exploratory. A worker fit, a separately written check, and (for #0826 and the control) a third analysis by a reviewer who was not told the earlier conclusions all used the same Gaia measurements.

| Event | Catalogue θ_E | Refit 1 | Refit 2 | Refit 3 | Reading |
|---|---|---|---|---|---|
| Gaia19bld (control; published 0.755–0.765) | 0.52 ± 0.06 | 0.49 ± 0.09 | 0.51 ± 0.06 | 0.49 ± 0.06 | recovered at two thirds of the published value |
| #0826 | 4.71 ± 0.36 | 4.53 ± 0.46 | 4.64 ± 0.38 | 4.62 ± 0.35 | clear signal |
| #0866 | 4.15 ± 0.40 | 4.2 ± 2.4 | 3.81 ± 0.42 | – | inconclusive: one three-day visit carries the signal |
| ULENS-073 | 0.17 ± 0.27 | 0.47 ± 0.43 | 0.50 ± 0.28 | – | not confirmed (95% upper limit 1.18 mas; predicted 1.37–3.11) |
| ULENS-088 | 0.82 ± 0.28 | 0.85 ± 0.45 | 1.01 ± 0.29 | – | no clear signal; upper limit overlaps the prediction |
| ULENS-035 | −1.62 ± 0.35 | −1.65 ± 3.3 (−0.15 without flagged transits) | −0.20 ± 0.38 | – | crowding artefact |

**The control does not validate cleanly.** Gaia19bld's Einstein radius is known from finite-source effects and interferometry (Rybicki et al. 2022; value as quoted by DPAC). All three codes and the catalogue give 0.49–0.52 mas. The shortfall does not change when transits near the peak are dropped, when the published parallax is used, or when the trajectory is refitted; the published blend fraction is consistent with no blended light, and in the Gaia photometry a blend large enough to close the gap is ruled out (reaching 0.76 mas needs about half the light to be blended, at a cost in χ² of several thousand). We could not identify the cause, and cannot say whether it would scale other events' values or add a fixed offset. A shortfall of this size would lift the ULENS-073 upper limit above its predicted range, so that event is "not confirmed", not "contradicted".

**Why is the control low? Tests added after release 0.1.1** (outside the rules fixed in advance; `results/gaia_ml/control/`). None of the explanations we could test with public data accounts for the shortfall.

| Candidate explanation | Test | Result |
|---|---|---|
| Noise, or errors shared by stars in the same scans | The control's lensing template fitted to 24 comparison stars of similar brightness and colour within 0.06 degrees | Placebo values scatter by 0.075 mas around +0.03 mas, matching the formal error (0.078). The control's 0.50 mas is a real signal and sits 3.6 placebo sigmas below 0.765 |
| Shared calibration errors at the dates that matter | The comparison stars' mean along-scan residual per transit subtracted from the control | Fit improves (chi-squared 130 to 98) but the Einstein radius stays 0.47 ± 0.07 mas |
| A faint neighbour pulling the light centre as the target brightened | Sky-fixed term proportional to 1 - 1/A added | Not significant; 0.50-0.52 mas |
| Brightness-dependent along-scan offset | Term proportional to the brightening, one coefficient per field of view; the same term fitted to the 24 comparison stars; refitted after subtracting their common mode | Formally significant but not established as a brightness effect: -0.062 ± 0.014 and +0.038 ± 0.015 mas per magnitude in the two fields (chi-squared 130 to 90; no comparison star improves by more than 4.4). The comparison stars, which did not brighten, show a weaker pattern of the same signs on the same dates, and after their common mode is subtracted the coefficients are -0.053 ± 0.016 and +0.024 ± 0.017 (chi-squared 98 to 78). The term absorbs much of the excess scatter near the peak; the Einstein radius stays at 0.50-0.52 ± 0.07 mas either way |
| Proper motion absorbing part of the signal | Proper motion fixed to the Gaia DR3 value, measured before the event | 0.49-0.50 mas |
| Wrong trajectory shape from Gaia-only photometry | A 0.765 mas signal with the published geometry projected onto our fit | 98-99 percent would be recovered |
| Errors too small while the star was bright | Extra noise on brightened transits, or on all | 0.48-0.49 mas; still 3.4-3.7 sigma low |
| An instrument effect in one field of view | Separate Einstein radius per field of view | 0.65 ± 0.09 and 0.36 ± 0.08 mas, but comparison stars show per-field differences of the same size (0.19 mas scatter), so the split is not significant |

Two things stand out. First, the control lies at the very end of the DR4 time span: 86 of its 95 transits precede the peak, the 9 that follow carry about half of the information on the Einstein radius, and coverage stops 1.6 timescales after the peak. Second, #0826 is a different case: 40 transits before the peak and 54 after, a brightening of at most 0.6 mag, the same Einstein radius in both fields of view (4.4 and 4.7 mas), and 4.5-4.8 mas in every time window including one restricted to baseline brightness. The control is therefore a weak guide to #0826, but its shortfall remains unexplained. The comparison stars did not brighten, so neither the placebo nor the common-mode test probes errors tied to the brightness range the control passed through (up to 2.4 mag brighter than baseline, on 8 transits by more than 0.5 mag); the list above is what public data let us test, not an exhaustive one. The two other events with an outside estimate also read low in the catalogue (Gaia16aye, a binary lens, at 0.58 of its published value; GaiaDR3-ULENS-001 at 0.81 of an earlier model-dependent estimate). Simulations of the DPAC fit (Pucek et al. 2026) find a systematic underestimate of the Einstein radius when blended light is present, and scatter skewed towards low values even without it; three events are too few to say whether the same is happening here.

**GaiaDR4-ULENS-0826 (source 4511290951726598656).**

![Light curve](figures/fig2_0826_lightcurve.png)
![Astrometric residuals](figures/fig3_0826_astrometry.png)

(The control's astrometric residuals are in `figures/fig4_control_astrometry.png`.)

- *Astrometric signal.* θ_E = 4.6 ± 0.5 mas. It survives placebo tests with the event time moved (largest placebo Δχ² 10 against 183 at the true time), leave-one-visit-out (4.5–4.9 mas), splits by scan direction, exclusion of flagged measurements, extra acceleration and scan-angle terms, and an astrometry-only fit that independently lands on the light curve's timescale and direction.
- *Parallax.* |π_E| ≈ 0.11 from Gaia G-band photometry (0.09–0.18 at Δχ² < 4 with errors matched to the scatter). A fit without parallax is worse by Δχ² of 41–69 depending on the error floor, but about five post-peak points carry much of this: without two visits it falls to 12, and with errors three times larger to 8.
- *Solution branch.* The negative-u0 branch is preferred by the astrometry by Δχ² of about 80–100. The positive branch, which gives about 2–3 solar masses, returns only if a faint unrelated star (3–18 percent of the light) sits a few tens of milliarcseconds away; the photometry does not ask for such a blend but cannot exclude it.
- *Mass.* The table gives mass ranges from joint light-curve and astrometry profiles by two of the three codes.

| Analysis | Astrometric errors | Photometric errors | Blend allowed | Mass range (M☉) | Δχ² at 1.4 M☉ | Δχ² at 3 M☉ |
|---|---|---|---|---|---|---|
| second code (coarse grid, Δχ² ≤ 4) | stated | matched to scatter | on the source, fs 0.3–1 | 4.5–8.6 (best 5.4) | – | about 31 |
| second code (coarse grid, Δχ² ≤ 4) | stated | ×3 | on the source, fs 0.3–1 | 4.0–20.6 | – | – |
| third code (95%) | stated | stated | none | 4.1–6.8 (best 5.4) | 86 | 21 |
| third code (95%) | stated | ×3 | none | 3.3–15.9 | 54 | 6.4 |
| third code (95%) | 0.64 mas jitter | ×3 | none | 3.0–15.9 | 22 | 3.8 |
| third code (95%) | stated | stated | offset blend ≤ 50 mas | 3.4–9.3 | 50 | 7.0 |
| third code (95%) | stated | ×3 | offset blend ≤ 50 mas | 2.3–40 | 22 | 0.7 |
| third code (95%) | 0.64 mas jitter | ×3 | offset blend ≤ 200 mas | 2.0–40 | 9.7 | 0.3 |

  The offset-blend rows come from one analysis only and rest on an assumed along-scan image width of about 100 mas that was not verified; the second code has no offset-blend model and its intervals come from a coarse grid of parallax values.
  DPAC's published value is 5.8 (+11.2/−2.7) solar masses. Our tighter upper bound in the first row comes from using photometric errors matched to the observed scatter, where DPAC's are about three times larger; the ×3 rows are the like-for-like comparison. None of these rows allows for the control's shortfall.
- *Darkness.* The lens parallax implies a distance of about 1.2 kpc (1.1–1.5). Unextincted main-sequence stars of 1, 3 and 5 solar masses there would have G ≈ 15.1, 10.8 and 9.5 against a baseline of 18.5; hiding them would need 6–12 magnitudes of extinction, while the source's colour allows at most about 2. Our lookup of Gaia's extinction map on this sightline returned two inconsistent values (1.57 and 0.20 mag at two resolution levels), so we treat the map value as not resolved and rely on the colour bound. A main-sequence lens above roughly 0.7 solar masses would be visible.
- *Other checks.* The brightening is the same in BP and RP within errors (colour change 0.03 ± 0.04 mag). SIMBAD lists only the Gaia source at this position. The lens's transverse speed relative to disk rotation is about 100 km/s, which is high for a disk object but not halo-like; this number is outside the frozen rules.

**Reading.** #0826 is a dark-lens candidate. The data are consistent with a lens of about five solar masses and do not support one below 1.4 solar masses in any variant tested, but "above three solar masses" is not established.

## 6. What was not done

- No Gaia detection efficiency, hence no rate, optical depth or dark-matter-fraction limit.
- Only six events were refitted from epoch data; the statements about DPAC's other candidates rest on the archive values and DPAC's published mass table, not on refits.
- Not tested for #0826: a binary source (orbital motion can mimic parallax), finite-source effects, a luminous-lens model, ground-based photometry of the 2016 peak, and high-resolution imaging, which could now separate lens and source (about 0.1–0.2 arcsec apart) and settle the blend question.
- The cause of the control's shortfall (eight candidate explanations tested and excluded; see Section 5).
- Known issue in the shipped outputs: the first refit's "blend" mass interval for #0826 (`results/gaia_ml/epoch/mass_own.json`) used an unphysical blend fraction of 1.4 and should be ignored; its placebo p-values are conservative but uninformative because the real signal leaks into the shifted-time placebos.
- The novelty statements rest on searches of arXiv, GitHub and Zenodo on 3 December 2026 and may already be out of date.

## 7. What is and is not new

Already done by others: lens masses and candidate lists from this table (DPAC); a full-table re-screen (Paliwal 2026, Zenodo); epoch-data fits of other named events and the low control value (github.com/munimtechnologies/dark-lens-dr4); the zero-error columns (ESA known-issues page).

Not found elsewhere in our searches: the comparison of DR4 Einstein radii with the Kruszyńska et al. (2024) candidates; an independent refit and stress test of #0826; the count of significantly negative Einstein radii.

## How this was made

The analysis was planned, coded and written with an AI assistant (Anthropic's Claude) directing AI worker agents, at the request of and under the direction of the author, who is not a professional astronomer and who takes responsibility for this release. Safeguards used: rules frozen before the data values were read; separately written code for every headline number; a review by an agent that was not told the conclusions; and controls. No human expert has checked this work. Treat every number as provisional until someone independent reproduces it; the code and the frozen rules are in this repository for that purpose.

## Acknowledgements

This work presents results from the European Space Agency (ESA) space mission Gaia. Gaia data are being processed by the Gaia Data Processing and Analysis Consortium (DPAC). Funding for the DPAC is provided by national institutions, in particular the institutions participating in the Gaia MultiLateral Agreement (MLA). The Gaia mission website is https://www.cosmos.esa.int/gaia. The Gaia archive website is https://archives.esac.esa.int/gaia.

We used the SIMBAD database (CDS, Strasbourg) for one position cross-match.

## References

- Wyrzykowski, Ł., et al. 2026, "Gaia Data Release 4. Microlensing events from all over the sky with photometry, astrometry, and lens masses", arXiv:2612.04044.
- Gaia DR4 documentation, chapter 15.11 (Microlensing), and the DR4 known-issues page, ESA.
- Kruszyńska, K., et al. 2024, "Dark lens candidates from Gaia Data Release 3", A&A 692, A28, arXiv:2401.13759.
- Rybicki, K. A., et al. 2022, "Single-lens mass measurement in the high-magnification microlensing event Gaia19bld located in the Galactic disc", arXiv:2112.01613.
- Pucek, A. J., et al. 2026, arXiv:2611.40017 (simulations of the DPAC two-step fit).
- Paliwal, A. 2026, Zenodo, doi:10.5281/zenodo.24771867.
