# Gaia DR4 microlensing: a re-check for dark heavy lenses with rules fixed in advance

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24809466.svg)](https://doi.org/10.5281/zenodo.24809466)

**Status: draft, not peer reviewed, machine-assisted, not checked by a human expert.** Read `PAPER.md` first.

Archived on Zenodo: the DOI [10.5281/zenodo.24809466](https://doi.org/10.5281/zenodo.24809466) always points to the latest version (the first release, 0.1.0, is [10.5281/zenodo.24809467](https://doi.org/10.5281/zenodo.24809467)). Later commits in this repository may differ from the archived versions.

**Changes in 0.1.2:** eight candidate explanations for the control event's low Einstein radius were tested against the raw epoch astrometry, including a placebo test on 24 comparison stars in the same scans. None accounts for the shortfall, which stays unexplained; a term that follows the brightening with a different coefficient in each of Gaia's two fields of view is formally significant, is partly shared with the comparison stars and so is not established as a brightness effect, and does not move the Einstein radius (`PAPER.md`, Section 5; `results/gaia_ml/control/`).

**Changes in 0.1.1:** comparison with the consortium's published table of 192 lens masses, which had not been read for 0.1.0 (`PAPER.md`, Section 2).

What this is: an independent re-check of the Gaia DR4 microlensing catalogue (`gaiadr4.vari_microlensing`, 1,360 events) for dark, heavy lenses, asking whether anything in it points to primordial black holes. It is **mostly a reproduction** of the Gaia consortium's own paper (arXiv:2612.04044) **plus a null result**. Nothing here is a detection or a confirmation of a black hole.

Main points (details and caveats in `PAPER.md`):

1. Under rules fixed in advance, no event reaches a black-hole or neutron-star mass tier, and the few events away from the Galactic plane show no heavy dark-lens signature. No limit on the primordial-black-hole fraction of dark matter is derived.
2. The archive's Einstein-radius errors under-state the scatter (105 events have an unphysical negative value at three or more stated sigmas, against 380 positive), and most microlensing-parallax errors are stored as zero.
   The consortium's own table of 192 masses confirms this: 65 rows have a zero parallax uncertainty, 99 have an Einstein radius below three stated sigmas, and only four pass a strict set of cuts, none of them in the black-hole or neutron-star class (added after the first release).
3. Fourteen dark-lens candidates proposed from Gaia DR3 light curves are not confirmed by the DR4 astrometry (a low-power test).
4. Exploratory: the consortium's strongest candidate, GaiaDR4-ULENS-0826, keeps its astrometric signal in three separately written refits (Einstein radius 4.6 ± 0.5 mas). It stays a dark-lens *candidate*: below 1.4 solar masses is not supported, above 3 solar masses is not established, and a control event is recovered at only two thirds of its known value.

## Layout

| Path | Contents |
|---|---|
| `PAPER.md`, `figures/` | the write-up and its figures |
| `results/gaia_ml/prereg_frozen_2026-12-04T0000Z.json`, `prereg.json`, `prereg.sha256` | the rules as frozen, the same file with the log of later changes, and both checksums (the rules were not deposited publicly and were not blind to the consortium's paper; see `PAPER.md` Section 1) |
| `results/gaia_ml/` | catalogue pass, parts A-C, `final_summary.json`; `epoch/` (first refit), `lead/` (second, separately written check), `redteam/` (third analysis by a reviewer not told the conclusions) |
| `results/gaia_ml/control/` | tests of why the control event reads low (added in 0.1.2, outside the rules fixed in advance); code in `scripts/gaia_ml/lead/lead_control_*.py` |
| `scripts/gaia_ml/` | all code, same sub-folders |
| `data/gaia_ml/lit/k24_table4.csv` | published predictions transcribed from Kruszynska et al. 2024, Table 4 (cite that paper) |
| `LICENSE`, `LICENSES.md`, `CITATION.cff`, `.zenodo.json` | licences, citation and archive metadata |

Gaia data files are not included. Download them with the scripts below.

## Reproduce

Checked on 3 December 2026 from a clean copy: the catalogue download, the planted-case test, the catalogue pass and the earlier-candidates step reproduce the shipped results exactly. The epoch-data steps were run in the working folder, not re-run from a clean copy.

Python 3.12 with numpy, scipy, pandas, matplotlib and requests. Run from the repository root.

```
python -I scripts/gaia_ml/fetch_catalogue.py            # three small tables from the ESA Gaia archive
python -I scripts/gaia_ml/synth_test.py                 # planted-case test of the catalogue pass (no real data)
python -I scripts/gaia_ml/catalog_pass.py results/gaia_ml/prereg.json data/gaia_ml/raw/vari_microlensing_dr4.csv results/gaia_ml data/gaia_ml/raw/ml_alert_names.csv
python -I scripts/gaia_ml/part_bc.py                    # earlier candidates and off-plane events
python -I scripts/gaia_ml/compare_dpac_table.py         # needs the consortium's mass table from arXiv:2612.04044 (see the script header)
python -I scripts/gaia_ml/epoch/download_all.py         # epoch astrometry and photometry for six sources (polite, one request at a time)
python -I scripts/gaia_ml/lead/lead_epoch_check.py      # Einstein radii from epoch astrometry, second code
python -I scripts/gaia_ml/lead/lead_phot_check.py 18 826
python -I scripts/gaia_ml/lead/lead_joint.py 826 base   # joint mass profile; see --help for the validation variants
python -I scripts/gaia_ml/lead/lead_control_tests.py 18 # control tests: blend, brightness term, fixed proper motion, projection, jitter
python -I scripts/gaia_ml/lead/lead_control_tests.py 826 # the same tests on #0826
python -I scripts/gaia_ml/lead/lead_control_where.py    # where in time the control's information sits
python -I scripts/gaia_ml/lead/fetch_comparison.py 24   # epoch astrometry for 24 comparison stars (one request at a time)
python -I scripts/gaia_ml/lead/lead_control_placebo.py  # placebo and common-mode tests
python -I scripts/gaia_ml/lead/lead_control_splits.py   # field-of-view and scan-direction splits
python -I scripts/gaia_ml/lead/lead_control_fov_placebo.py
python -I scripts/gaia_ml/lead/lead_control_fovmag.py   # brightness term per field of view
python -I scripts/gaia_ml/lead/lead_control_fovmag_placebo.py   # the same term in the comparison stars, and after common-mode subtraction
```

The control tests were run in the working folder, where the epoch files sit under `data/gaia_ml/epoch/raw/` and `data/gaia_ml/control_comp/`; they were not re-run from a clean copy.

`results/gaia_ml/epoch/README.md` lists the first refit's steps; `scripts/gaia_ml/redteam/` holds the third analysis.

Known rough edges: the archive's DataLink listing timed out on the day, `EPOCH_PHOTOMETRY` only worked with `DATAMODEL_GAIA` in csv, and `scan_pos_angle` is in degrees.

## How this was made

Planned, coded and written with an AI assistant (Anthropic's Claude) directing AI worker agents, under the direction of the author (Ethan James), who is not a professional astronomer and who takes responsibility for this release. Rules were frozen before the data values were read; every headline number was computed by separately written code; one analysis was done by an agent that was not told the conclusions. No human expert has checked it. Corrections are welcome: please open an issue.

## Acknowledgement

This work presents results from the European Space Agency (ESA) space mission Gaia. Gaia data are being processed by the Gaia Data Processing and Analysis Consortium (DPAC). Funding for the DPAC is provided by national institutions, in particular the institutions participating in the Gaia MultiLateral Agreement (MLA). The Gaia mission website is https://www.cosmos.esa.int/gaia. The Gaia archive website is https://archives.esac.esa.int/gaia.
