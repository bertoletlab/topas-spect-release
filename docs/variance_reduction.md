# Variance reduction

A collimated SPECT camera detects only about 1 in 5000 emitted photons, so brute-force Monte Carlo is
slow, both for characterizing the collimator-detector response (CDR) and for imaging patient phantoms.
This package gives you two ways to speed it up, and they suit different needs.

| Strategy | Bias | Speed | Use |
|----------|------|-------|-----|
| **Forced detection** (`TsForcedDetectionProjection`) | models the collimator and crystal, so it omits what it does not model | very fast | fast projections, patient sims |
| **Native OpenTOPAS VR** (`Vr/…`) | unbiased, preserves the answer | faster | speeding up full-MC while keeping absolute accuracy |

## Forced detection: fast projections

Forced detection replaces the physical collimator and crystal with a thin **forced-detection surface**
and the `ForcedDetectionProjection` scorer, so no photon is transported through either. Everything
upstream of the surface stays ordinary transport: attenuation and scatter in the object are simulated
explicitly, and photons arrive with their true energy and direction. Each forward gamma crossing the
surface is then projected onto a weighted detector pixel. See
[`examples/vr/forced_detection.txt`](https://github.com/bertoletlab/topas-spect-release/blob/main/examples/vr/forced_detection.txt).

### What the analytic model does

**Geometric acceptance** comes from the aperture autocorrelation of Metz, Atkins and Beck (1980),
evaluated at each photon's angle of incidence. The open-area fraction of the collimator face is
computed in closed form from `HoleShape` and `HoleLattice`, so hexagonal holes on a hexagonal lattice,
round holes on a hexagonal lattice and round holes on a square lattice each get their own expression.
Declaring `HoleFraction` yourself overrides it, and the scorer aborts if your value disagrees with the
one it traces through the geometry.

**Septal penetration** is traced, not approximated. For each angle of incidence the scorer walks a ray
through the hole array in depth, accumulates the lead thickness crossed, and averages the transmission
over entry position within one aperture and over azimuth. The result is tabulated once per geometry
and interpolated at run time, so the cost is a few seconds at startup rather than per photon.

**The septal attenuation coefficient is applied at each photon's own energy.** Leaving `SeptalMuPerMM`
unset is the normal case: the scorer then uses a NIST XCOM tabulation for `SeptalMaterial` (default
`G4_Pb`), with the K edge resolved. This matters for any source with more than one line, since a
single scalar pinned at one line misrepresents the others. Supply `SeptalMuEnergies` and
`SeptalMuValues` for a material the built-in tables do not cover.

**The crystal** is an energy-dependent photopeak detection probability plus a Gaussian energy
resolution, with `EnergyWindowLow/High` applied to the drawn energy (or `ListMode` to record every
photon for post-hoc windowing).

### What it does not model

Intrinsic spatial resolution, depth-of-interaction spread, mispositioning by scatter inside the
crystal, backscatter from structures behind it, and scatter in the collimator itself. The practical
consequence is that agreement with full transport degrades as the share of the signal arriving through
the septa grows, which you can measure for your own geometry by running transport twice, once with
real septa and once with the septa given an artificial density so they absorb completely. The
companion paper reports that behavior across fourteen configurations; `docs/validation.md` points at
it rather than repeating it.

### Parameters and gotchas

`HoleDiameter`, `SeptalThickness`, `CollimatorLength`, `HoleShape`, `HoleLattice` describe the
collimator; `PixelSizeX/Y` and `NPixelsX/Y` the detector; `PenetrationModel` selects the penetration
treatment and defaults to `RayTrace`; `MinTransmissionFraction` floors the transmission a ray may
carry and defaults to `1e-6`, which keeps the wide-angle penetration tail while bounding the table.

!!! danger "Parallel-hole collimators only"
    `TsForcedDetectionProjection` has no focal-length concept: its geometric acceptance and septal
    path assume every hole axis is parallel to the surface normal. Paired with a converging,
    diverging or fan-beam collimator it would silently model parallel holes. Since v1.1.1 it refuses:
    initialization fails with a `G4Exception` (`SPECT_FD_NonParallelCollimator`) if the scorer is given
    a nonzero `FocalLengthX` or `FocalLengthY` (the names `TsParallelHoleCollimator` uses, so copying
    the collimator's parameters brings them along), or if the deck itself defines a
    `TsParallelHoleCollimator` with a nonzero focal length. Use full transport (`TsEDepSpectrum` behind
    the physical collimator) for converging or diverging collimators.

!!! warning "Crystal efficiency default is for 9.5 mm NaI"
    The photopeak detection probability defaults to a 14-point table for 9.5 mm NaI (113-1000 keV, see
    `docs/validation.md` section 1). For any other crystal, set `CrystalEfficiencyEnergies` and
    `CrystalEfficiencyValues`. Outside the table range the end values are held constant, with a
    warning above the last point.

!!! warning "The scoring surface is the collimator MID-PLANE"
    `TsForcedDetectionProjection` measures source distance to the mid-plane of the collimator it
    models, not to its entrance face. Place the surface at `CollimatorLength/2 + crystal/2` behind
    where the face would be, as `examples/vr/forced_detection.txt` does, or the fast path and a
    matching full-transport deck will sit at different distances from their own collimator faces.

Sum the `Weight` column per pixel to form the projection, and note that the recorded entries are not
independent samples: a weighted estimator's precision follows the effective sample size,
`(sum w)^2 / sum(w^2)`, not the number of rows.

## Native OpenTOPAS variance reduction

OpenTOPAS ships its own biasing techniques, turned on with `b:Vr/UseVarianceReduction = "True"` and
defined as `s:Vr/<name>/Type = "<type>"`. A complete, runnable example is
[`examples/vr/native_vr.txt`](https://github.com/bertoletlab/topas-spect-release/blob/main/examples/vr/native_vr.txt),
which also shows the validation workflow below.

- **Directional splitting** (`UniformSplitting` with `UseDirectionalSplitting`) splits secondaries in a
  region and aims them at a target point (`TransX/Y/Z`) within a radius (`RMax`), applied through
  Geant4's `setSecBiasing` and `setDirectionalSplitting`.
- **Forced interaction** (`ForcedInteraction`) forces gammas to interact in a region
  (`ForcedDistances`, `processesNamed`, `CorrectByWeight`).
- **Particle splitting** (`GeometricalParticleSplit`) splits tracks entering a component, with an
  optional Russian-roulette ROI (`SplitNumber`, `RussianRoulette/ROIRadius`, `RussianRoulette/ROITrans`).
- Also available: `ImportanceSampling`, `WeightWindow`, `CrossSectionEnhancement`, `RangeRejection`.

!!! danger "Validate every biased run, and sum weights"
    Native VR changes particle **weights**. Always run the biased setup against a short unbiased
    baseline (`Vr/UseVarianceReduction = "False"`) and confirm the scored quantity agrees within
    statistics, and only score with a weight-aware scorer. OpenTOPAS's `EnergyDeposit` applies the weight,
    and this package's `EDepSpectrum` writes a **`Weight`** column, so histogram `Edep` weighted by
    `Weight` (sum weights per bin), not raw row counts. Without VR every weight is 1, so summing
    weights equals counting rows. Verified: with bremsstrahlung split ×10, `EDepSpectrum` records the
    split photons at weight 0.1.

Geant4 directional splitting biases secondary photon *production* (for example bremsstrahlung); it does
not split the Compton-scattered gamma that continues as the primary track. On its own it therefore
gives little gain for the core SPECT problem, getting scattered and primary gammas through a collimator
to a small detector (run `native_vr.txt` with VR on and off: the deposited energy is essentially
identical). For SPECT the effective variance reduction is **forced detection** above. Reach for native
VR when a technique matches your problem (for example importance sampling through thick shielding), and
always validate it.

## Variance reduction for multi-view acquisitions

Forced detection extends to a full tomographic study: build one deck per view with the
`ForcedDetectionProjection` surface held fixed and the phantom rotated about its long axis to the view
angle, applying each view's activity decay. Rotating the phantom rather than the detector sidesteps two
OpenTOPAS 4.2.p2 quirks: the forced-detection scorer's transform is wrong for a component inside a
`Group`, and the surface then needs only one static `RotX=90` instead of a compound rotation. Each view
projects in seconds.

Forced detection replaces only the collimator and crystal transport, not the photon transport through
the patient. At high history counts, where the phantom's self-attenuation dominates the run time, the
wall-clock is therefore close to full-MC. Its real gain is detection efficiency: every forward photon
contributes its weighted collimator transmission instead of surviving a roughly 1-in-5000 lottery,
which yields clean projection statistics from far fewer histories. That gain is largest for
high-resolution collimators such as LEHR and for count-starved views (low activity, late decay). Judge
the gain at matched statistical precision rather than at matched histories, and remember that the
startup cost of tabulating transmission makes very short runs understate it.

### One transport for the whole orbit: `ForcedDetectionOrbit`

One deck per view transports the patient once per view, and the patient is where the time goes.
`TsForcedDetectionOrbit` scores every view from a single transport. It keeps one virtual scoring
plane per view and never kills the photon. Each view is scored at the photon's **first** crossing of
that view's plane, with `ForcedDetectionProjection`'s collimator model, pixel mapping and output
columns. The view is then closed for the rest of that photon's track.

**Why it is unbiased.** The planes are virtual, so nothing in the transport sees them. Up to its first
crossing of plane *k*, a photon's history is therefore distributed here as it is in a single-view
deck for view *k*, where that photon would be killed at the crossing. The single-view estimator is a
function of the photon's state at that crossing, and this scorer evaluates that function on that
state. Each view therefore keeps its own deck's expectation and variance at an equal number of
histories. Later crossings of plane *k* are ignored, because the
single-view deck would already have killed that photon. `tests/test_orbit_equivalence.py` checks this
row by row. With photon-only transport and a shared seed, every event starts from one random state in
both runs, and the orbit's rows for each view reproduce that view's single-view deck row for row
(per-pixel sums agree to 1e-16).

**What changes is the correlation between views.** Views now share histories, so their Monte Carlo
errors are positively correlated. Estimate per-view uncertainty from independent runs (different
`Ts/Seed`), not from the rows of one run. If a study needs statistically independent views, it
needs independent transports.

**Geometry.** The scorer builds no geometry per view. Attach it to one parallel-world `TsCylinder`
around the rotation axis that contains every plane. The scorer tests each step inside the shell
against all planes analytically and aborts (`SPECT_FDO_Shell`) if the shell misses part of any plane.
Adjacent views' planes intersect, so they could not share a single parallel world as boxes anyway.

| Parameter | Meaning |
|---|---|
| `dv:Sc/<name>/ViewAngles` | one angle per view; the detector sits along (-sin b, -cos b, 0) from the z axis |
| `dv:Sc/<name>/ViewRadii` | one rotation-axis to collimator-**front-face** distance per view (non-circular orbits are just a list) |
| `d:Sc/<name>/ViewAxialCenter` | z of the plate centers (default 0) |
| `d:Sc/<name>/SurfaceHLX`, `SurfaceHLY` | plate half extents (default: the detector's) |
| `d:Sc/<name>/SurfaceHLZ` | plate half thickness; photons are scored on its front face (default 0.05 mm, as a single-view `TsBox`) |

Pixel column `ix` runs along (cos b, -sin b, 0) and row `iy` along +z, and `DetectorID` is the view
index. This is the PyTomography convention, with b = 0 putting the detector at -y. A runnable deck is
[`examples/vr/forced_detection_orbit.txt`](https://github.com/bertoletlab/topas-spect-release/blob/main/examples/vr/forced_detection_orbit.txt).

### Keeping list-mode output small

Both forced-detection scorers accept two controls that shrink list-mode output without biasing it.
Both are off by default.

- `d:Sc/<name>/ScoreEnergyMin` / `ScoreEnergyMax`: photons whose **true** energy lies outside the
  range are never recorded. Set the range wide enough that post-hoc energy blurring cannot carry a
  photon into a window from outside it (window edges ± 3 σ of the resolution).
- `u:Sc/<name>/RouletteTransmissionFraction` = f: a photon whose transmission T is below
  f × `HoleFraction` is kept with probability T / (f × `HoleFraction`) and recorded at
  f × `HoleFraction`. The expected weight is unchanged. What goes is the long list of
  near-zero-weight penetration-tail rows that `MinTransmissionFraction = 1e-6` otherwise keeps.

## Which to use

- For SPECT, use **forced detection**: CDR characterization, fast projections, multi-view acquisitions, and
  large patient sweeps. Check its absolute scale against full transport in a geometry like yours, since
  how much of the signal crosses septa sets how well it holds. This is the recommended path.
- Reach for **native OpenTOPAS VR** only when a specific technique fits your problem (for example importance
  sampling through thick shielding, or particle splitting into a hard-to-reach region), and always
  validate the biased run against an unbiased baseline while summing weights.
