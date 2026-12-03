#!/usr/bin/env python3
"""Predict per-detector motion for a ring SPECT system from a patient contour, and write the OpenTOPAS
motion parameter file.

The body contour comes from either a real CT/PET DICOM series or an analytic ellipse. For each detector
the tool computes the radius at which it docks against the body (contour distance + clearance), then
builds a time-feature motion deck: HOME (uniform circle) -> APPROACH (each detector drives radially in
to its own docked radius, following the contour) -> ACQUIRE (gantry rotates while detectors sweep) ->
RETRACT home. This mirrors StarGuide's optical-scout body-contouring: each of the 12 columns is driven
to its own radius, so the "ring" is an irregular shape hugging the patient.

With --acquire the deck also carries activity and scoring: a volumetric 99mTc background in the body
plus two hot lesions, and one StarGuideProjection scorer per column, so the same motion records a
projection per detector instead of only showing the geometry. The scorers accumulate over the whole
timeline; to score the ACQUIRE phase alone, run with --napproach 0.

Examples:
  make_ring_motion.py --system starguide --ellipse 150 100 --out sg_motion.txt
  make_ring_motion.py --system starguide --ellipse 150 100 --acquire --out sg_acquire.txt
  make_ring_motion.py --system ring --ndet 16 --dicom /path/to/CT --hu-threshold -300 --out ring_motion.txt
"""
import argparse, math, os

# (label, tangential half-width mm, axial half-length mm, CZT half-thickness mm)
# Crystals use the CZT material defined in every deck (Cd0.9Zn0.1Te, 5.78 g/cm3, as systems/starguide.txt).
# StarGuide columns hold 16 x 112 pixels on the 2.46 mm collimator pitch, so the crystal spans
# 39.36 x 275.52 mm and the scorer pixels come out at exactly 2.46 mm.
SYSTEMS = {
    "starguide": dict(ndet=12, hlx=19.68, hly=137.76, hlz=3.625, mat="CZT", color="60 90 230"),
    "ring":      dict(ndet=16, hlx=25.0,  hly=120.0, hlz=4.0,   mat="CZT", color="60 90 230"),
}

HERE = os.path.dirname(os.path.abspath(__file__))
PRESETS = {"starguide": os.path.join(HERE, "..", "systems", "starguide.txt")}


def read_collimator_preset(path):
    """Hole diameter, septal thickness and length (mm), plus HoleShape/Lattice when the preset sets
    them, from a systems/*.txt preset."""
    import re
    txt = open(path).read()
    def g(k):
        m = re.search(rf"d:Ge/Collim/{k}\s*=\s*([0-9.]+)\s*mm", txt)
        if not m:
            raise SystemExit(f"{path}: no Ge/Collim/{k}")
        return float(m.group(1))
    col = dict(hole=g("HoleDiameter"), septum=g("SeptalThickness"), length=g("CollimatorLength"))
    for k in ("HoleShape", "Lattice"):
        m = re.search(rf's:Ge/Collim/{k}\s*=\s*"([^"]+)"', txt)
        if m:
            col[k] = m.group(1)
    return col


def column_children(i, sysd, col, side, back, gap=0.25):
    """Collimator, CZT crystal and tungsten housing inside the moving column group Det{i}.

    The group origin is the collimator face; +z points away from the patient (the group's RotY
    turns +z outward). The housing is open at the front: its air cavity runs flush with the face, so
    photons reach the crystal only through the holes, the septa or the housing walls. Without the
    housing the 7.25 mm CZT sides face the patient directly, which in a 177Lu IEC test admitted about
    100 times the collimated photopeak rate (topas-spect lessons, 2026-11-19).
    """
    pitch = col["hole"] + col["septum"]
    nhx = max(1, int(round(2 * sysd["hlx"] / pitch)))
    nhy = max(1, int(round(2 * sysd["hly"] / pitch)))
    L, thk = col["length"], 2 * sysd["hlz"]
    cx = max(nhx * pitch / 2, sysd["hlx"]) + 0.01
    cy = max(nhy * pitch / 2, sysd["hly"]) + 0.01
    hz_cav = (L + gap + thk) / 2
    hz_sh = hz_cav + back / 2
    return [f's:Ge/Shield{i}/Type = "TsBox"', f's:Ge/Shield{i}/Parent = "Det{i}"', f's:Ge/Shield{i}/Material = "Tungsten"',
            f"d:Ge/Shield{i}/HLX = {cx + side:.3f} mm", f"d:Ge/Shield{i}/HLY = {cy + side:.3f} mm",
            f"d:Ge/Shield{i}/HLZ = {hz_sh:.3f} mm", f"d:Ge/Shield{i}/TransZ = {hz_sh:.3f} mm",
            f's:Ge/Shield{i}/Color = "grey"',
            f's:Ge/Cavity{i}/Type = "TsBox"', f's:Ge/Cavity{i}/Parent = "Shield{i}"', f's:Ge/Cavity{i}/Material = "G4_AIR"',
            f"d:Ge/Cavity{i}/HLX = {cx:.3f} mm", f"d:Ge/Cavity{i}/HLY = {cy:.3f} mm", f"d:Ge/Cavity{i}/HLZ = {hz_cav:.3f} mm",
            f"d:Ge/Cavity{i}/TransZ = {-hz_sh + hz_cav:.3f} mm", f'b:Ge/Cavity{i}/Invisible = "True"',
            f's:Ge/Collim{i}/Type = "TsParallelHoleCollimator"', f's:Ge/Collim{i}/Parent = "Cavity{i}"',
            f's:Ge/Collim{i}/Material = "Tungsten"', f"d:Ge/Collim{i}/HoleDiameter = {col['hole']} mm",
            f"d:Ge/Collim{i}/SeptalThickness = {col['septum']} mm", f"d:Ge/Collim{i}/CollimatorLength = {L} mm",
            *[f's:Ge/Collim{i}/{k} = "{col[k]}"' for k in ("HoleShape", "Lattice") if k in col],
            f's:Ge/Collim{i}/Hole/Material = "G4_AIR"', f"i:Ge/Collim{i}/NHolesX = {nhx}", f"i:Ge/Collim{i}/NHolesY = {nhy}",
            f"d:Ge/Collim{i}/TransZ = {-hz_cav + L / 2:.3f} mm",
            f's:Ge/Crystal{i}/Type = "TsBox"', f's:Ge/Crystal{i}/Parent = "Cavity{i}"', f's:Ge/Crystal{i}/Material = "{sysd["mat"]}"',
            f"d:Ge/Crystal{i}/HLX = {sysd['hlx']} mm", f"d:Ge/Crystal{i}/HLY = {sysd['hly']} mm", f"d:Ge/Crystal{i}/HLZ = {sysd['hlz']} mm",
            f"d:Ge/Crystal{i}/TransZ = {-hz_cav + L + gap + sysd['hlz']:.3f} mm", f's:Ge/Crystal{i}/Color = "tc_det"']


TUNGSTEN = ['sv:Ma/Tungsten/Components = 1 "Tungsten"', "uv:Ma/Tungsten/Fractions = 1 1.0",
            "d:Ma/Tungsten/Density = 19.3 g/cm3"]


def contour_from_ellipse(a, b):
    """Return R(theta_deg) for an ellipse with semi-axes a (x), b (z)."""
    def R(thdeg):
        th = math.radians(thdeg)
        return 1.0 / math.sqrt((math.sin(th)/a)**2 + (math.cos(th)/b)**2)
    return R

def body_mask(arr, threshold):
    """Clean patient-body mask from a slice: threshold, fill internal air (lungs), break thin
    connections to the table/straps, and keep only the largest connected component (drops the scanner
    table, detached arms, and noise). Returns the mask, or None if empty."""
    import numpy as np
    from scipy import ndimage
    m = arr > threshold
    if not m.any():
        return None
    m = ndimage.binary_closing(m, iterations=2)     # close small gaps in the body wall
    m = ndimage.binary_fill_holes(m)                # fill lungs / air pockets so the contour is the outer body
    m = ndimage.binary_opening(m, iterations=3)     # sever thin table bridges / straps, despeckle
    lbl, n = ndimage.label(m)
    if n == 0:
        return None
    sizes = ndimage.sum(np.ones_like(lbl), lbl, range(1, n + 1))
    m = lbl == (int(np.argmax(sizes)) + 1)          # largest component = torso (table + detached arms dropped)
    return ndimage.binary_fill_holes(m)


def contour_from_radii(radii):
    """Return R(theta_deg) interpolated from N measured contour radii at evenly spaced azimuths
    (0, 360/N, ...). Lets a PHI-safe upstream step (e.g. a de-identified on-server extraction) hand in
    just the geometry."""
    n = len(radii)
    def R(thdeg):
        x = (thdeg % 360.0) / (360.0 / n)
        i = int(math.floor(x)) % n
        f = x - math.floor(x)
        return radii[i] * (1 - f) + radii[(i + 1) % n] * f
    return R


def contour_from_dicom(dcmdir, threshold, axial_frac):
    """Radial body-contour profile R(theta) from a DICOM series: stack slices, build a cleaned body
    mask (table/arm removal) at the chosen axial level, cast rays from the mask centroid, return the
    distance to the boundary."""
    import pydicom, numpy as np, glob
    files = sorted(glob.glob(os.path.join(dcmdir, "*.dcm")))
    if not files:
        raise SystemExit(f"no .dcm files in {dcmdir}")
    slices = []
    for f in files:
        d = pydicom.dcmread(f)
        if not hasattr(d, "pixel_array"):
            continue
        z = float(getattr(d, "ImagePositionPatient", [0, 0, 0])[2]) if "ImagePositionPatient" in d else len(slices)
        arr = d.pixel_array.astype(float) * float(getattr(d, "RescaleSlope", 1)) + float(getattr(d, "RescaleIntercept", 0))
        px = [float(v) for v in getattr(d, "PixelSpacing", [1.0, 1.0])]
        slices.append((z, arr, px))
    slices.sort(key=lambda s: s[0])
    z, arr, (dy, dx) = slices[int(axial_frac * (len(slices) - 1))]
    mask = body_mask(arr, threshold)
    if mask is None:
        raise SystemExit("empty body mask - adjust --hu-threshold")
    ys, xs = np.where(mask)
    cy, cx = ys.mean(), xs.mean()
    def R(thdeg):
        th = math.radians(thdeg); ux, uz = math.sin(th), math.cos(th)   # ring plane = image (x, z=y-of-image)
        r = 0.0
        while True:
            ix, iy = int(round(cx + r/dx*ux)), int(round(cy + r/dy*uz))
            if iy < 0 or iy >= mask.shape[0] or ix < 0 or ix >= mask.shape[1] or not mask[iy, ix]:
                break
            r += min(dx, dy)
        return max(r, 1.0)
    return R

def collision_safe_radii(R, N, clearance, gantry, sweep, hlx):
    """Per-detector docked radius that clears the body throughout the motion. A detector at azimuth th
    sweeps through [th, th+gantry] as the ring rotates, and its panel spans +/- a tangential half-angle;
    dock it at the MAX contour over that whole range (+ clearance), not just the contour at its start
    azimuth, so it never enters the body while rotating/sweeping."""
    out = []
    for i in range(N):
        th0 = i * 360.0 / N
        rnom = R(th0) + clearance
        dpanel = math.degrees(hlx / max(rnom, 50.0))
        lo, hi = th0 - dpanel - sweep, th0 + gantry + dpanel + sweep
        out.append(clearance + max(R(lo + (hi - lo) * k / 24) for k in range(25)))
    return out


def acquire_block(N, sysd, a, scored="Det"):
    """Activity in the body and one projection scorer per detector.

    Lesion coordinates are in the body's own frame, which is rotated 90 degrees
    about x, so local z runs along the patient axis and local y along world z.
    """
    npx = max(1, int(round(2.0 * sysd["hlx"] / a.pixel)))
    npy = max(1, int(round(2.0 * sysd["hly"] / a.pixel)))
    px = 2.0 * sysd["hlx"] / npx
    py = 2.0 * sysd["hly"] / npy
    bkg = int(a.histories)
    les = max(1, int(0.05 * a.histories))

    L = ["", "# ---- activity: soft-tissue background plus two hot lesions ----",
         'd:Ph/Default/CutForGamma    = 0.05 mm', 'd:Ph/Default/CutForElectron = 0.05 mm',
         's:So/BodyBkg/Type = "Volumetric"', 's:So/BodyBkg/Component = "Body"',
         's:So/BodyBkg/VolumetricParticle = "gamma"', 'd:So/BodyBkg/VolumetricEnergy = 140.5 keV',
         's:So/BodyBkg/ActiveMaterial = "G4_TISSUE_SOFT_ICRP"',
         f'i:So/BodyBkg/NumberOfHistoriesInRun = {bkg}']
    for i, (lx, ly, lz, r) in enumerate([(50.0, 30.0, 0.0, 12.0), (-40.0, -25.0, 40.0, 8.0)]):
        n = f"Lesion{i}"
        L += [f's:Ge/{n}/Type = "TsSphere"', f's:Ge/{n}/Parent = "Body"',
              f's:Ge/{n}/Material = "G4_TISSUE_SOFT_ICRP"', f'd:Ge/{n}/RMax = {r} mm',
              f'd:Ge/{n}/TransX = {lx} mm', f'd:Ge/{n}/TransY = {ly} mm', f'd:Ge/{n}/TransZ = {lz} mm',
              f's:Ge/{n}/Color = "red"',
              f's:So/{n}Src/Type = "Volumetric"', f's:So/{n}Src/Component = "{n}"',
              f's:So/{n}Src/VolumetricParticle = "gamma"',
              f'd:So/{n}Src/VolumetricEnergy = 140.5 keV',
              f's:So/{n}Src/ActiveMaterial = "G4_TISSUE_SOFT_ICRP"',
              f'i:So/{n}Src/NumberOfHistoriesInRun = {les}']
    L += ["", f"# ---- scoring: one StarGuideProjection per column, {npx} x {npy} pixels of "
              f"{px:.3f} x {py:.3f} mm ----"]
    for i in range(N):
        s = f"Sc/Det{i}Proj"
        L += [f's:{s}/Quantity = "StarGuideProjection"', f's:{s}/Component = "{scored}{i}"',
              f'd:{s}/PixelSizeX = {px:.4f} mm', f'd:{s}/PixelSizeY = {py:.4f} mm',
              f'i:{s}/NPixelsX = {npx}', f'i:{s}/NPixelsY = {npy}',
              f'd:{s}/EnergyWindowLow  = 126.5 keV', f'd:{s}/EnergyWindowHigh = 154.6 keV',
              f'i:{s}/DetectorID = {i}', f's:{s}/OutputType = "ASCII"',
              f's:{s}/OutputFile = "ring_det{i}"',
              f's:{s}/IfOutputFileAlreadyExists = "Overwrite"',
              f'b:{s}/OutputToConsole = "False"']
    L += ['b:Ts/UseQt = "False"']
    return L


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--system", choices=list(SYSTEMS), default="starguide")
    p.add_argument("--ndet", type=int, help="override number of detectors (generic ring)")
    p.add_argument("--ellipse", nargs=2, type=float, metavar=("A", "B"), help="analytic contour semi-axes (mm)")
    p.add_argument("--radii", nargs="+", type=float, help="measured contour radii (mm) at evenly spaced azimuths")
    p.add_argument("--dicom", help="DICOM series directory (CT or PET)")
    p.add_argument("--hu-threshold", type=float, default=-300.0, help="body-mask threshold (HU for CT)")
    p.add_argument("--axial-frac", type=float, default=0.5, help="axial level of the ring (0=first slice, 1=last)")
    p.add_argument("--clearance", type=float, default=40.0, help="detector-face gap from the body surface (mm)")
    p.add_argument("--home", type=float, default=300.0, help="retracted (home) radius (mm)")
    p.add_argument("--sweep", type=float, default=15.0, help="per-detector sweep half-range (deg)")
    p.add_argument("--gantry", type=float, default=30.0, help="gantry rotation range (deg)")
    p.add_argument("--napproach", type=int, default=10)
    p.add_argument("--nacquire", type=int, default=16)
    p.add_argument("--out", default="ring_motion.txt")
    p.add_argument("--acquire", action="store_true",
                   help="also write activity and one projection scorer per detector")
    p.add_argument("--histories", type=float, default=2e5,
                   help="histories per time step for the body background with --acquire "
                        "(each lesion gets 5 percent of it); scale up for a publication-quality run")
    p.add_argument("--pixel", type=float, default=2.46,
                   help="detector pixel pitch (mm) with --acquire")
    p.add_argument("--threads", type=int, default=4, help="threads with --acquire")
    p.add_argument("--preset", help="systems/*.txt preset for the collimator (default: the system's own)")
    p.add_argument("--no-collimator", action="store_true",
                   help="bare CZT columns as before 2026-11-19 (geometry/motion display only; "
                        "photons then enter the crystal sides, so never score with it)")
    p.add_argument("--housing-side", type=float, default=4.0, help="tungsten housing side walls (mm)")
    p.add_argument("--housing-back", type=float, default=6.0, help="tungsten housing back plate (mm)")
    a = p.parse_args()

    sysd = dict(SYSTEMS[a.system]); N = a.ndet or sysd["ndet"]
    R = (contour_from_ellipse(*a.ellipse) if a.ellipse
         else contour_from_radii(a.radii) if a.radii
         else contour_from_dicom(a.dicom, a.hu_threshold, a.axial_frac) if a.dicom
         else p.error("give --ellipse A B, --radii ..., or --dicom DIR"))
    col = None
    if not a.no_collimator:
        preset = a.preset or PRESETS.get(a.system)
        if preset is None:
            raise SystemExit(f"--system {a.system} has no collimator preset: give --preset or --no-collimator")
        col = read_collimator_preset(preset)
    half_w = sysd["hlx"] + (a.housing_side if col else 0.0)
    Rc = collision_safe_radii(R, N, a.clearance, a.gantry, a.sweep, half_w)

    Na, Nac, Nr = a.napproach, a.nacquire, 8; Ntot = Na + Nac + Nr
    def state(k):
        if k < Na:                return k/(Na-1), 0.0, 0.0
        if k < Na+Nac:
            kk = k-Na; return 1.0, a.gantry*(kk+1)/Nac, a.sweep*math.sin(2*math.pi*kk/8)
        kk = k-(Na+Nac); f = 1-(kk+1)/Nr; return f, a.gantry*f, 0.0
    # One second per frame. OpenTOPAS Step time features read Times as the RIGHT edge of each step and
    # wrap at the last entry (TsDoubleFromTimeFeatureStep: upper_bound(t), t -= Times[last]), whereas the
    # sequence times sit at left edges k. Right edges 1..Ntot with TimelineEnd = Ntot keep frame k on
    # Values[k], including the last frame; left edges 0..Ntot-1 shifted frames and wrapped the last one.
    times = " ".join(str(k + 1) for k in range(Ntot))

    src = f"ellipse {a.ellipse}" if a.ellipse else "measured radii" if a.radii else f"DICOM {a.dicom}"
    L = [f"# {a.system} ring motion from {src}",
         f"# {N} detectors; per-detector docked radii (mm): " + ", ".join(f"{r:.0f}" for r in Rc),
         ("# HOME -> APPROACH (contour-hug) -> ACQUIRE (gantry+sweep) -> RETRACT. Activity and one "
          "projection scorer per column; the scorers accumulate over the whole timeline."
          if a.acquire else
          "# HOME -> APPROACH (contour-hug) -> ACQUIRE (gantry+sweep) -> RETRACT. No radiation; open in the Qt GUI, click run."),
         f"i:Ts/NumberOfThreads = {a.threads if a.acquire else 1}",
         f"i:Tf/NumberOfSequentialTimes = {Ntot}", "d:Tf/TimelineStart = 0. s", f"d:Tf/TimelineEnd = {Ntot}. s",
         "d:Ge/World/HLX = 420. mm", "d:Ge/World/HLY = 420. mm", "d:Ge/World/HLZ = 420. mm", 's:Ge/World/Material = "Vacuum"',
         'b:Ge/World/Invisible = "True"', 'sv:Ph/Default/Modules = 1 "g4em-penelope"',
         f'iv:Gr/Color/tc_det = 3 {sysd["color"]}', f'sv:Ma/CZT/Components = 3 "Cadmium" "Zinc" "Tellurium"',
         'uv:Ma/CZT/Fractions = 3 0.42995 0.02778 0.54227', 'd:Ma/CZT/Density = 5.78 g/cm3'] + (TUNGSTEN if col else []) + [
         # a body ellipse for context (approx bounding size)
         's:Ge/Body/Type = "G4EllipticalTube"', 's:Ge/Body/Parent = "World"', 's:Ge/Body/Material = "G4_TISSUE_SOFT_ICRP"',
         f'd:Ge/Body/HLX = {max(Rc)-a.clearance:.0f} mm', f'd:Ge/Body/HLY = 130. mm', f'd:Ge/Body/HLZ = {min(Rc)-a.clearance:.0f} mm',
         'd:Ge/Body/RotX = 90. deg', 's:Ge/Body/DrawingStyle = "WireFrame"', 's:Ge/Body/Color = "lightblue"',
         's:Ge/Gantry/Type = "Group"', 's:Ge/Gantry/Parent = "World"', 'd:Ge/Gantry/RotY = Tf/Gantry/Value deg',
         's:Tf/Gantry/Function = "Step"', f'dv:Tf/Gantry/Times = {Ntot} {times} s',
         f'dv:Tf/Gantry/Values = {Ntot} ' + " ".join(f"{state(k)[1]:.2f}" for k in range(Ntot)) + ' deg']
    for i in range(N):
        th = i*360.0/N; s = math.sin(math.radians(th)); c = math.cos(math.radians(th)); n = f"Det{i}"
        xs = " ".join(f"{(a.home+(Rc[i]-a.home)*state(k)[0])*s:.2f}" for k in range(Ntot))
        zs = " ".join(f"{(a.home+(Rc[i]-a.home)*state(k)[0])*c:.2f}" for k in range(Ntot))
        rs = " ".join(f"{-th+state(k)[2]:.2f}" for k in range(Ntot))
        if col:
            L += [f's:Ge/{n}/Type = "Group"', f's:Ge/{n}/Parent = "Gantry"']
        else:
            L += [f's:Ge/{n}/Type = "TsBox"', f's:Ge/{n}/Parent = "Gantry"', f's:Ge/{n}/Material = "{sysd["mat"]}"',
                  f'd:Ge/{n}/HLX = {sysd["hlx"]} mm', f'd:Ge/{n}/HLY = {sysd["hly"]} mm', f'd:Ge/{n}/HLZ = {sysd["hlz"]} mm',
                  f's:Ge/{n}/Color = "tc_det"']
        L += [
              f'd:Ge/{n}/TransX = Tf/{n}X/Value mm', f's:Tf/{n}X/Function = "Step"', f'dv:Tf/{n}X/Times = {Ntot} {times} s', f'dv:Tf/{n}X/Values = {Ntot} {xs} mm',
              f'd:Ge/{n}/TransZ = Tf/{n}Z/Value mm', f's:Tf/{n}Z/Function = "Step"', f'dv:Tf/{n}Z/Times = {Ntot} {times} s', f'dv:Tf/{n}Z/Values = {Ntot} {zs} mm',
              f'd:Ge/{n}/RotY = Tf/{n}R/Value deg', f's:Tf/{n}R/Function = "Step"', f'dv:Tf/{n}R/Times = {Ntot} {times} s', f'dv:Tf/{n}R/Values = {Ntot} {rs} deg']
        if col:
            L += column_children(i, sysd, col, a.housing_side, a.housing_back)
    if a.acquire:
        L += acquire_block(N, sysd, a, scored="Crystal" if col else "Det")
    else:
        L += ['s:Gr/View/Type = "OpenGL"', 'd:Gr/View/Theta = 62 deg', 'd:Gr/View/Phi = 26 deg',
              'u:Gr/View/Zoom = 1.1',
              'b:Ts/UseQt = "True"', 'b:Ts/PauseBeforeQuit = "True"']
    open(a.out, "w").write("\n".join(L) + "\n")
    print(f"{a.out}: {a.system}, {N} detectors, docked radii {min(Rc):.0f}-{max(Rc):.0f} mm "
          f"(contour {'ellipse' if a.ellipse else 'DICOM @axial-frac '+str(a.axial_frac)}), {Ntot} motion steps")

if __name__ == "__main__":
    main()
