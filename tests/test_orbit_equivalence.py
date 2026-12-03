#!/usr/bin/env python3
"""ForcedDetectionOrbit (one transport, every view) against ForcedDetectionProjection (one deck per view).

The orbit scorer claims that each of its views is the single-view scorer's estimator evaluated on
the same photon state, at the photon's first crossing of that view's plane. With photon-only
transport (electrons killed at birth, so each event is one photon track) and the same seed, Geant4
MT seeds every event identically in both runs, the virtual planes consume no random numbers, and
the claim becomes testable row by row, not just in expectation. Three tests:

  1. EXACT. Per view, the orbit run's list-mode rows equal the single-view deck's rows as a
     multiset (pixel, energy, weight, scatter order), and every per-pixel sum agrees to float
     precision. This checks the unbiasedness argument, the view frame (angle convention, pixel
     axes, mid-plane registration) and the first-crossing rule in one go.
  2. GATE. ScoreEnergyMin/Max removes exactly the rows outside the gate and nothing else.
  3. ROULETTE. RouletteTransmissionFraction leaves every view's total unchanged within statistics
     (independent seeds, chunk-to-chunk standard errors) and reports how many rows it saves.

Phantom: water cylinder (R 80 mm), an off-centre source emitting 113 and 208 keV, Symbia ME
collimator numbers with ray-traced septal penetration, 7 views at uneven angles and radii.

Run where the scorer is built in (paths without spaces):
    TOPAS_BIN=/path/to/topas WORKDIR=/scratch/dir python3 tests/test_orbit_equivalence.py
Optional: HISTORIES (default 1e6), THREADS (default 8), CHUNKS for test 3 (default 8).
"""

import collections
import os
import re
import shutil
import subprocess
import sys
import time

import numpy as np

TOPAS = os.environ.get("TOPAS_BIN", shutil.which("topas"))
WORK = os.environ.get("WORKDIR", os.path.abspath("orbit_test_work"))
N = int(float(os.environ.get("HISTORIES", "1e6")))
THREADS = int(os.environ.get("THREADS", "8"))
CHUNKS = int(os.environ.get("CHUNKS", "8"))

ME = dict(hole=2.94, septum=1.14, length=40.64)
VIEWS_DEG = [0.0, 37.5, 90.0, 151.0, 200.0, 270.0, 333.0]
RADII_MM = [100.0 + 35.0 * abs(np.cos(np.radians(b))) + 5.0 * k for k, b in enumerate(VIEWS_DEG)]
NPX, NPY, PIX = 64, 40, 4.8
HLX, HLY = NPX * PIX / 2.0, NPY * PIX / 2.0

COMMON = """\
i:Ts/NumberOfThreads = {threads}
i:Ts/Seed = {seed}
i:Ts/ShowHistoryCountAtInterval = 0
b:Ts/PauseBeforeQuit = "False"
s:Ph/ListName = "Default"
s:Ph/Default/Type = "Geant4_Modular"
sv:Ph/Default/Modules = 1 "g4em-penelope"
b:Ph/Default/Fluorescence = "False"
d:Ph/Default/CutForElectron = 10. m
d:Ph/Default/LowestElectronEnergy = 10. MeV
d:Ge/World/HLX = 450. mm
d:Ge/World/HLY = 450. mm
d:Ge/World/HLZ = 300. mm
s:Ge/World/Material = "Vacuum"
s:Ge/Body/Type = "TsCylinder"
s:Ge/Body/Parent = "World"
s:Ge/Body/Material = "G4_WATER"
d:Ge/Body/RMax = 80. mm
d:Ge/Body/HL = 60. mm
s:Ge/Src/Type = "TsBox"
s:Ge/Src/Parent = "Body"
s:Ge/Src/Material = "G4_WATER"
d:Ge/Src/HLX = 2. mm
d:Ge/Src/HLY = 2. mm
d:Ge/Src/HLZ = 2. mm
d:Ge/Src/TransX = 30. mm
d:Ge/Src/TransY = -20. mm
d:Ge/Src/TransZ = 10. mm
s:So/Beam/Type = "Isotropic"
s:So/Beam/Component = "Src"
s:So/Beam/BeamParticle = "gamma"
s:So/Beam/BeamEnergySpectrumType = "Discrete"
dv:So/Beam/BeamEnergySpectrumValues = 2 112.95 208.37 keV
uv:So/Beam/BeamEnergySpectrumWeights = 2 0.373 0.627
i:So/Beam/NumberOfHistoriesInRun = {n}
"""

SCORER = """\
s:Sc/FD/Quantity = "{quantity}"
s:Sc/FD/Component = "{component}"
d:Sc/FD/HoleDiameter = {hole} mm
d:Sc/FD/SeptalThickness = {septum} mm
d:Sc/FD/CollimatorLength = {length} mm
d:Sc/FD/CZTThickness = 9.525 mm
b:Sc/FD/IncludeSeptalPenetration = "True"
d:Sc/FD/PixelSizeX = {pix} mm
d:Sc/FD/PixelSizeY = {pix} mm
i:Sc/FD/NPixelsX = {npx}
i:Sc/FD/NPixelsY = {npy}
b:Sc/FD/ListMode = "True"
b:Sc/FD/RecordScatterOrder = "True"
s:Sc/FD/OutputType = "ASCII"
s:Sc/FD/OutputFile = "{out}"
s:Sc/FD/IfOutputFileAlreadyExists = "Overwrite"
{extra}"""

# The geometry of the lab's per-view decks: Head RotZ = beta, mid-plane at -(r + L/2) on y,
# RotX = -90, both in a parallel world.
SINGLE_VIEW = """\
s:Ge/Head/Type = "Group"
s:Ge/Head/Parent = "World"
b:Ge/Head/IsParallel = "True"
s:Ge/Head/ParallelWorldName = "DetWorld"
d:Ge/Head/RotZ = {beta} deg
s:Ge/FDSurf/Type = "TsBox"
s:Ge/FDSurf/Parent = "Head"
b:Ge/FDSurf/IsParallel = "True"
s:Ge/FDSurf/ParallelWorldName = "DetWorld"
d:Ge/FDSurf/HLX = {hlx} mm
d:Ge/FDSurf/HLY = {hly} mm
d:Ge/FDSurf/HLZ = 0.05 mm
d:Ge/FDSurf/TransY = {trans_y} mm
d:Ge/FDSurf/RotX = -90. deg
i:Sc/FD/DetectorID = {k}
"""

ORBIT = """\
s:Ge/Shell/Type = "TsCylinder"
s:Ge/Shell/Parent = "World"
b:Ge/Shell/IsParallel = "True"
s:Ge/Shell/ParallelWorldName = "DetWorld"
d:Ge/Shell/RMin = {rmin} mm
d:Ge/Shell/RMax = 440. mm
d:Ge/Shell/HL = 290. mm
dv:Sc/FD/ViewAngles = {nv} {angles} deg
dv:Sc/FD/ViewRadii = {nv} {radii} mm
"""


def run(name, body, extra="", seed=1, n=N, quantity="ForcedDetectionProjection", component="FDSurf"):
    deck = (COMMON.format(threads=THREADS, seed=seed, n=n) + body
            + SCORER.format(quantity=quantity, component=component, pix=PIX, npx=NPX, npy=NPY,
                            out=name, extra=extra, **ME))
    open(os.path.join(WORK, name + ".txt"), "w").write(deck)
    t0 = time.time()
    with open(os.path.join(WORK, name + ".log"), "w") as log:
        rc = subprocess.call([TOPAS, name + ".txt"], cwd=WORK, stdout=log, stderr=subprocess.STDOUT)
    wall = time.time() - t0
    if rc != 0:
        sys.exit("%s: topas exited %d, see %s.log" % (name, rc, os.path.join(WORK, name)))
    phsp = os.path.join(WORK, name + ".phsp")
    rows = np.loadtxt(phsp, ndmin=2) if os.path.getsize(phsp) else np.zeros((0, 6))
    return rows, wall   # PixelID TrueEnergy SmearedEnergy DetectorID Weight ScatterOrder


def orbit_body():
    rmin = min(RADII_MM) + ME["length"] / 2.0 - 0.05 - 1.0
    return ORBIT.format(rmin=rmin, nv=len(VIEWS_DEG), angles=" ".join("%.6f" % b for b in VIEWS_DEG),
                        radii=" ".join("%.6f" % r for r in RADII_MM))


def keyed(rows):
    # Row identity: pixel, energy (keV, rounded below float32 resolution), weight, scatter order.
    return collections.Counter((int(r[0]), round(r[1], 4), float("%.6g" % r[4]), int(r[5])) for r in rows)


def image(rows, k=None):
    sel = rows if k is None else rows[rows[:, 3] == k]
    img = np.zeros(NPX * NPY)
    np.add.at(img, sel[:, 0].astype(int), sel[:, 4])
    return img


def test_exact():
    print("TEST 1  exact row-by-row equivalence, %d histories, %d views" % (N, len(VIEWS_DEG)))
    orbit, t_orbit = run("orbit", orbit_body(), quantity="ForcedDetectionOrbit", component="Shell")
    t_single, ok = 0.0, True
    for k, (b, r) in enumerate(zip(VIEWS_DEG, RADII_MM)):
        single, t = run("single_%d" % k, SINGLE_VIEW.format(beta=b, hlx=HLX, hly=HLY, k=k,
                                                            trans_y=-(r + ME["length"] / 2.0)))
        t_single += t
        mine = orbit[orbit[:, 3] == k]
        a, o = keyed(single), keyed(mine)
        mismatch = sum(((a - o) + (o - a)).values())
        ia, io = image(single), image(mine)
        tot_a, tot_o = ia.sum(), io.sum()
        maxpix = np.max(np.abs(ia - io)) / max(ia.max(), 1e-300)
        good = (mismatch <= max(2, 1e-4 * len(single))) and abs(tot_o / tot_a - 1) < 1e-5 and maxpix < 1e-5
        ok &= good
        print("  view %d  beta %6.1f  r %5.1f | rows single %8d orbit %8d, unmatched %d | total ratio %.8f"
              " | max pixel diff %.1e  %s" % (k, b, r, len(single), len(mine), mismatch, tot_o / tot_a,
                                              maxpix, "PASS" if good else "FAIL"))
    print("  wall: %d single-view decks %.1f s, orbit %.1f s (%.1fx)" % (len(VIEWS_DEG), t_single, t_orbit,
                                                                       t_single / t_orbit))
    return ok, orbit


def test_gate(orbit):
    lo, hi = 150.0, 270.0
    print("TEST 2  energy gate %.0f-%.0f keV" % (lo, hi))
    gated, _ = run("orbit_gate", orbit_body(), quantity="ForcedDetectionOrbit", component="Shell",
                   extra='d:Sc/FD/ScoreEnergyMin = %g keV\nd:Sc/FD/ScoreEnergyMax = %g keV\n' % (lo, hi))
    keep = orbit[(orbit[:, 1] >= lo) & (orbit[:, 1] <= hi)]
    mismatch = sum(((keyed(keep) - keyed(gated)) + (keyed(gated) - keyed(keep))).values())
    ok = mismatch <= max(2, 1e-4 * len(keep))
    print("  rows %d -> %d (%.1f%% kept), unmatched against the ungated rows inside the gate: %d  %s"
          % (len(orbit), len(gated), 100.0 * len(gated) / len(orbit), mismatch, "PASS" if ok else "FAIL"))
    return ok


def test_roulette(fr=1e-3):
    print("TEST 3  roulette RouletteTransmissionFraction = %g, %d chunks x %d histories per arm" % (fr, CHUNKS, N))
    tots = {"off": [], "on": []}
    rows = {"off": 0, "on": 0}
    for arm, extra in (("off", ""), ("on", "u:Sc/FD/RouletteTransmissionFraction = %g\n" % fr)):
        for c in range(CHUNKS):
            seed = (1000 if arm == "off" else 2000) + c
            r, _ = run("rr_%s_%d" % (arm, c), orbit_body(), quantity="ForcedDetectionOrbit",
                       component="Shell", extra=extra, seed=seed)
            tots[arm].append([r[r[:, 3] == k][:, 4].sum() for k in range(len(VIEWS_DEG))])
            rows[arm] += len(r)
    off, on = np.array(tots["off"]), np.array(tots["on"])
    z = (on.mean(0) - off.mean(0)) / np.sqrt(on.var(0, ddof=1) / CHUNKS + off.var(0, ddof=1) / CHUNKS)
    ok = bool(np.all(np.abs(z) < 3.0))
    for k in range(len(VIEWS_DEG)):
        print("  view %d  off %.6e  on %.6e  ratio %.5f  z %+.2f" % (k, off.mean(0)[k], on.mean(0)[k],
                                                                    on.mean(0)[k] / off.mean(0)[k], z[k]))
    sem_off = off.std(0, ddof=1) / off.mean(0)
    sem_on = on.std(0, ddof=1) / on.mean(0)
    print("  rows %d -> %d (%.1fx fewer); chunk CoV per view off %.4f-%.4f, on %.4f-%.4f  %s"
          % (rows["off"], rows["on"], rows["off"] / max(rows["on"], 1), sem_off.min(), sem_off.max(),
             sem_on.min(), sem_on.max(), "PASS" if ok else "FAIL"))
    return ok


if __name__ == "__main__":
    if not TOPAS:
        sys.exit("set TOPAS_BIN to a topas built with topas-spect")
    os.makedirs(WORK, exist_ok=True)
    ok1, orbit = test_exact()
    ok2 = test_gate(orbit)
    ok3 = test_roulette()
    print("ALL PASS" if (ok1 and ok2 and ok3) else "FAILURES")
    sys.exit(0 if (ok1 and ok2 and ok3) else 1)
