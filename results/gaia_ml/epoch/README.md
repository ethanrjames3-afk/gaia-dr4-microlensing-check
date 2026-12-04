# Gaia DR4 microlensing: independent refit of the Einstein radius from epoch data

This covers six events: Gaia19bld (control), DPAC #0826, DPAC #0866, ULENS-073, ULENS-088 and ULENS-035. Rules and wording follow `results/gaia_ml/prereg.json`. The verification list is set in its `verification` rule. Four of the events were added after the catalogue pass had been read, so they are **exploratory**.

## How to rerun (from the project folder)

```
python -I scripts/gaia_ml/epoch/download_all.py        # polite fetch, skips files already present, aborts on first non-200
python -I scripts/gaia_ml/epoch/refit_photometry.py    # a few minutes, run in the background -> photometry.json, *_lightcurve.png, profile_*.npy
python -I scripts/gaia_ml/epoch/refit_astrometry.py    # ~10 s -> astrometry.json, *_astrometry.png, *_placebo.png
python -I scripts/gaia_ml/epoch/sensitivity_level2.py  # theta_E vs the fixed level-2 parameters
python -I scripts/gaia_ml/epoch/check_ephemeris.py     # analytic ephemeris vs archive parallax factors
python -I scripts/gaia_ml/epoch/diag_035.py            # ULENS-035 blend-flag diagnostic
python -I scripts/gaia_ml/epoch/geo_branches.py        # u0 branches in the geocentric parametrisation (DPAC's degeneracy)
python -I scripts/gaia_ml/epoch/mass_own.py            # masses from our own theta_E and pi_E (joint grid marginalisation)
python -I scripts/gaia_ml/epoch/upper_limits.py        # 95% upper limits for 073 and 088
python -I scripts/gaia_ml/epoch/make_summary.py        # -> summary.json
```

The code is in `mlcore.py` (ephemeris, trajectory, model), `fits.py` (fitters) and `loaders.py` (DataLink CSV parsing and per-transit normal points). `selftest_sim.py` is an injection-recovery test on simulated data. `check_recipes.py`, `check_conventions_astrometry.py` and `check_conventions_photometry.py` reproduce the recipe search and the convention tests quoted below.

## Data access (25 archive requests, all logged in `data/gaia_ml/epoch/raw/requests.log`)

- **DataLink `links` listing:** never answered. It gave read timeouts, connection errors and one HTTP 500.
- **Product names:** taken from the DR4 data model in `data/dr4/datamodel/dm.txt`.
- **`EPOCH_ASTROMETRY`:** obtained with `DATA_STRUCTURE=DATAMODEL_STANDARD` and `FORMAT=csv`. `INDIVIDUAL` is deprecated. There is one row per transit, with per-CCD arrays.
- **`EPOCH_PHOTOMETRY`:** `DATAMODEL_STANDARD` returned HTTP 500, a server-side Java `IllegalStateException`, for both csv and votable_plain. `DATAMODEL_GAIA` csv works. The error bodies are kept as `*.err500.txt`.

## Method, frozen on the control and the six catalogue reproductions before any placebo or jackknife

**Normal points (astrometry):**
- Per-CCD along-scan (AL) centroids are kept when `ccd_proc_flags` is 0 or 8192, the value is finite and the error is positive.
- Within each transit there is a single-pass 3-sigma clip about the median, with sigma = 1.4826 x MAD.
- A transit needs at least 5 CCDs. The CCDs are combined by inverse-variance mean.
- Time = mean `obs_time_tcb` + `obs_time_bary_corr` (ns), giving BJD(TCB) - 2455197.5.
- psi = mean `scan_pos_angle`. The per-transit `parallax_factor_al/ac` come from the archive.
- Transits without parallax factors are dropped: 12 of 109 for the control. This also drops the two transits at the control's peak.

**Model:**
- Doc eq. 15.22, with the heliocentric trajectory u = -(tau phihat + u0 phiperp + pi_E P).
- P is rebuilt from the archive parallax factors as P_N = cos psi pAL + sin psi pAC and P_E = sin psi pAL - cos psi pAC. This is algebraically identical to DPAC eqs 15.19-15.21.
- I checked that the archive pAL/pAC equal my analytic -(observer position) projection to 0.004 rms. That fixes the sign conventions: a star is displaced toward the Sun, and u is source minus lens.
- t_ref = J2017.5. It affects only the position offsets.

**Catalogue choice (i):** level-2 parameters as stored, with the stored signed u0. The other branch is "u0 mirrored, other parameters held", because the catalogue does not publish the other branch's own level-2 fit.

**Own choice (ii):** our PSPL plus heliocentric-parallax G-band fits.
- Errors: sigma = 1.0857 / flux_over_error, plus a floor added in quadrature so that the best blend fit has chi2/dof = 1.
- Observer at 1.01 x Earth, using an analytic Sun ephemeris (Astronomical Almanac, precessed to J2000).
- pi_E errors come from a profile over a (piN, piE) grid with tmax, u0, tE, m0 (and fs) re-optimised. Two grids: a local grid of +-5 formal sigma (21x21) and a wide grid of +-0.6.

**Defended error:** formal error x the largest of:
- sqrt(chi2/dof);
- the std of theta/sigma from the signal-subtracted placebo;
- the visit-jackknife error / formal error. A visit is a run of transits with gaps under 2 days.

**Placebos:** 400 tmax values over the data span, with |t - tmax| > 2 tE and u0, tE, pi_E kept. They are run (a) on the data and (b) after subtracting the fitted deflection. A third set (c) uses the other five events' shapes at 80 random epochs each. p = (k+1)/(n+1), so the floor is 0.0025. Shifted templates overlap, so the number of independent trials is only about (span - 4 tE)/tE, roughly 10-30.

## What was verified

- **Control reproduction, choice (i):**
  - theta_E = 0.489 +/- 0.062 against the catalogue's 0.521 +/- 0.061 (pull -0.52).
  - chi2/dof 1.85 against 1.80; parallax 0.082 against 0.085; proper motion (-7.424, 0.068) against (-7.427, 0.063).
  - The formal errors of the 5 standard parameters match to 0.1-0.8%.
- **The other five, choice (i):** theta pulls are -0.50 (#0826), +0.08 (#0866), +1.11 (073), +0.10 (088) and -0.08 (035). The transit counts differ from the catalogue's implied N by +2, 0, -1, +1, +3 and 0.
  - No clipping recipe I tried (iterative or not, MAD factor, clip 2.5 or 3, min 5 or 6 CCDs, flags) matches N for all six.
  - Selecting AGIS-used CCDs matches the control's N and proper motion exactly, but fails badly for 035, which drops to N=52.
  - For 088 my chi2/dof is 2.69 against the catalogue's 1.52. One transit at t = 2863.6 has 3 of its 9 CCDs offset by +7 mas, and DPAC evidently dropped it. theta is unaffected (0.82 without it).
- **Catalogue level-2 parameters are heliocentric:** evaluated in the heliocentric model they fit our light curves, while the geocentric reading with t0_parallax fails by a large chi2. t0_parallax is stored as JD - 2450000, not in the DR4 time scale.
- **Own level-2 fit of the control** (no blend, u0 < 0) gives:

  | | tmax | u0 | tE | piN | piE |
  |---|---|---|---|---|---|
  | Own fit | 3488.58 | -0.0450 | 102.8 d | -0.029 | -0.065 |
  | Catalogue | 3488.28 | -0.0438 | 102.7 | -0.031 | -0.062 |

  No blending is needed: fs = 1.02 +/- 0.04, Delta chi2 = 0.25.
- **The u0 degeneracy must be explored in the geocentric parametrisation** (`geo_branches.py`). The heliocentric u0 > 0 fit for the control sits on the u0 = 0 bound, so it does not represent the other branch.
  - With q(t) in place of P, the two geocentric branches of the control fit equally well (Delta chi2 = 0.06 photometric, 0.11 rescaled astrometric) and give theta = 0.481 and 0.480.
  - So for the control, the u0 sign is not determined and does not matter. This probably explains the stored u0 < 0 with flag_negative = False.
  - For #0866 the geocentric fits did not reach the heliocentric chi2 (109 against 92), so that event's geocentric branch numbers are unreliable.
- **Ephemeris approximations are negligible:** Earth (factor 1.00) against 1.01 x Earth, and analytic P against archive P, change theta_E by less than 0.003 mas and the photometric pi_E by less than 0.003.

## What is not verified or is fragile

- **Gaia19bld:** theta_E = 0.48-0.49 +/- 0.09 is 3 sigma below the interferometric 0.765 +/- 0.004. This is consistent with dilution by a luminous lens, which is expected because the lens is a star of about 1 Msun. A dark-lens interpretation of the other events inherits this caveat: blended or lens light lowers theta_E.
- **theta_E depends on the direction of the pi_E vector,** because the deflection direction does. Flipping pi_E flips the sign of theta, and Monte Carlo over the catalogue level-2 errors gives std 3.1 mas for #0826. Our own fits pin pi_E for the control and for #0826, but not for 073, 088 or 035.
- **#0866:** one 3-day dense visit (22 transits at t = 3247-3250) carries the signal. Without it theta drops from 4.18 to 1.90 +/- 0.51.
  - The level-3 residuals show a cos 2psi term of 0.63 +/- 0.12 mas.
  - Our photometry prefers u0 > 0 by Delta chi2 = 2.9, with pi_E = 0.30. Under that branch theta = -2.4. The astrometry prefers u0 < 0 by 11 (raw, 3.4 rescaled). Combined, the branches differ by only 0.4.
  - Verdict: inconclusive.
- **ULENS-035:**
  - 17 transits are flagged `blended` by the archive and 5 `multipeak`. All 17 blended transits have scan angles of 135-145 deg or 314-333 deg, i.e. scans along one sky axis, and they carry residuals of 1-3 mas.
  - Excluding the flagged transits gives theta = -0.15 +/- 0.37 formal (+/- 0.87 rescaled).
  - The catalogue's negative value with chi2/dof 26 is driven by those crowded transits. One clean transit at t = 1883.4, near the peak, moves theta by 3 mas through that correlation.
  - Photometrically, pi_E is unconstrained and our tmax is 10 d earlier than the catalogue's.
  - Verdict: not recovered.
- **ULENS-073 and ULENS-088:** our photometry does not constrain pi_E. For 073 the Delta chi2 at zero parallax is 0.6, and the profile region touches the grid edge. The catalogue's exactly-zero pi_E errors are not supported, so the masses are not meaningful.
- **ULENS-088:** a blend fit with fs about 0.24 is weakly preferred (Delta chi2 = 5.6 for one extra parameter). It is driven partly by a +0.03 mag cluster at t = 2863-2867, the same epoch as the bimodal astrometric transit.
- **Masses** (`mass_own.json`) are reported only where our photometry measures pi_E (Delta chi2 at pi_E = 0 above 9) and P(theta <= 0) < 0.01. That leaves the control and #0826.
  - theta and pi_E are varied jointly on the profile grid, with tmax, u0 and tE held at their best values.
  - For 073, 088 and 035 pi_E is not measured, so the mass is unbounded above; only the theta_E upper limit is meaningful. #0866 is excluded because P(theta <= 0) = 0.2.
  - Blend-model theta is not corrected for dilution. For #0826 fs is unconstrained (1.40 +/- 0.95).
- **Photometric chi2/dof is about 1 by construction,** because of the error floor. The catalogue level-2 chi2/dof (0.14 for the control, from G+BP+RP with inflated errors) was not reproduced: G-only with the DPAC inflation gives 0.05. fs hits the 1.5 bound for #0826 (+ branch) and 073.
- **The placebo p-values have a floor of 0.0025** and only about 10-30 effective independent trials. For 073 and 088 the tmax-shift p disagrees with the other-shapes p (0.012 against 0.23, and 0.002 against 0.055). Do not read the shift p as evidence of a signal.

See `summary.json` for every number. The wording is "candidate", "consistent with", "not recovered" or "inconclusive". Nothing here is a detection or a confirmation.
