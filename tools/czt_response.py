#!/usr/bin/env python3
"""Pixelated CZT energy response for EDepSpectrum events: depth-dependent charge induction plus
Gaussian energy resolution, applied in post-processing.

Transport (Geant4) deposits the full energy of an absorbed photon. A pixelated CZT detector reads a
smaller signal for interactions near the pixel anodes, because the holes created there drift toward
the cathode through the steep part of the pixel weighting potential and are trapped within a fraction
of a millimetre (the small-pixel effect plus hole trapping). Those events form the low-energy tail
below each photopeak, which moves photopeak counts into the lower scatter windows.

Model
  * Weighting potential phi(z) on the axis of one square pixel (side = pitch, gaps neglected) in a
    slab of thickness D, anode plane at z = 0, cathode at z = D, from a Fourier series over a
    periodic pixel lattice of `period` pitches; normalized to phi(0) = 1.
  * Charge induction efficiency of a carrier pair created at distance z0 from the anode (Hecht form
    with the weighting field):
        CIE(z0) = int_0^z0  exp(-(z0 - z)/lambda_e) (-dphi/dz) dz      (electrons, to the anode)
                + int_z0^D  exp(-(z - z0)/lambda_h) (-dphi/dz) dz      (holes, to the cathode)
    with lambda = mu * tau * (bias / D).
  * Measured energy E' = E * CIE(z0); then Gaussian smearing with a fractional FWHM linear in energy.
  * The event depth is the energy-weighted interaction centroid recorded by EDepSpectrum with
    RecordLocalPosition (column W in the crystal frame); multi-interaction events therefore use one
    effective depth. Charge sharing between pixels and inter-pixel gaps are outside this model.

Default parameters (state them with any result):
  hole mu-tau = 65e-6 cm^2/V (mobility 50-80 cm^2/V/s, lifetime 1e-6 s) and bias field 1000 V/cm
  (-500 V on 5 mm), from the CZT transport table of Huh et al. 2023, Med Phys 50:3726
  (doi:10.1002/mp.16360), a Redlen module rather than the GE detector. Electron trapping is off by
  default (lambda_e = inf): with the electron mu-tau of the same table (3e-3 cm^2/V), a 7.25 mm GE
  crystal would spread full-energy events by about 6 % with depth, beyond the measured StarGuide
  FWHM of 5.7 % at 208 keV (Hoog et al. 2024, EJNMMI Phys 11:89), so the electron term is better
  left to the measured Gaussian resolution.

Caveat at 208 keV: these defaults were not fitted to a StarGuide. In a planar 177Lu point-source
check in air with systems/starguide.txt (one column, 15 cm), the 208/113 window ratio came to 1.14
without the tail, matching the 1.14 +- 0.03 measured in air by Ferri et al. 2022 (J Nucl Med 63
suppl 2:2440), and fell to 0.80 with it, so the default hole trapping looked too strong at 208 keV.
Fit mu-tau to a measured spectrum of the camera before applying the tail to 177Lu.

usage (table of CIE against depth):
  python3 czt_response.py [--pitch 2.46] [--thickness 7.25] [--mutau-h 65e-6] [--field 1000]
"""
import argparse
import math

import numpy as np


def weighting_potential(z, pitch=2.46, thickness=7.25, period=20, nterms=300):
    """phi on the pixel axis at distances z (mm) from the anode plane, normalized to phi(0) = 1."""
    P = period * pitch
    m = np.arange(nterms + 1)
    c = np.where(m == 0, pitch / P, 2.0 / (np.maximum(m, 1) * np.pi) * np.sin(m * np.pi * pitch / P))
    k = 2 * np.pi * m / P
    K = np.sqrt(k[:, None] ** 2 + k[None, :] ** 2)
    C = c[:, None] * c[None, :]
    D = thickness

    def one(zz):
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            r = np.exp(-K * zz) * (1 - np.exp(-2 * K * (D - zz))) / (1 - np.exp(-2 * K * D))
        r[0, 0] = (D - zz) / D
        return float((C * r).sum())

    zz = np.atleast_1d(np.asarray(z, float))
    v = np.array([one(q) for q in zz])
    return v / one(0.0)


def cie_table(pitch=2.46, thickness=7.25, mutau_h=65e-6, mutau_e=math.inf, field_v_per_cm=1000.0, n=726):
    """Depth grid z (mm from the anode) and CIE(z)."""
    z = np.linspace(0.0, thickness, n)
    phi = weighting_potential(z, pitch, thickness)
    dphi = -np.gradient(phi, z)
    lh = mutau_h * field_v_per_cm * 10.0          # cm^2/V * V/cm = cm -> mm
    le = mutau_e * field_v_per_cm * 10.0
    out = np.empty_like(z)
    for i, z0 in enumerate(z):
        e, h = z <= z0, z >= z0
        qe = np.trapezoid(np.exp(-(z0 - z[e]) / le) * dphi[e], z[e]) if e.sum() > 1 else 0.0
        qh = np.trapezoid(np.exp(-(z[h] - z0) / lh) * dphi[h], z[h]) if h.sum() > 1 else 0.0
        out[i] = qe + qh
    return z, out


def apply_cie(E, depth_from_anode_mm, table):
    """E' = E * CIE(depth); depth outside [0, D] is clipped."""
    z, c = table
    return np.asarray(E, float) * np.interp(np.clip(depth_from_anode_mm, z[0], z[-1]), z, c)


def frac_fwhm_linear(e1, f1, e2, f2):
    """Fractional FWHM linear in energy through (e1, f1) and (e2, f2)."""
    return lambda e: f1 + (f2 - f1) * (np.asarray(e, float) - e1) / (e2 - e1)


def window_probability(E, lo, hi, frac_fwhm):
    """Per-event probability of reading inside [lo, hi) after Gaussian smearing (analytic, no sampling)."""
    from scipy.special import ndtr
    E = np.asarray(E, float)
    s = np.clip(frac_fwhm(E), 1e-3, None) * np.maximum(E, 1e-3) / 2.3548
    return ndtr((hi - E) / s) - ndtr((lo - E) / s)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--pitch", type=float, default=2.46)
    p.add_argument("--thickness", type=float, default=7.25)
    p.add_argument("--mutau-h", type=float, default=65e-6)
    p.add_argument("--mutau-e", type=float, default=math.inf)
    p.add_argument("--field", type=float, default=1000.0)
    a = p.parse_args()
    z, c = cie_table(a.pitch, a.thickness, a.mutau_h, a.mutau_e, a.field)
    for zz in (0.1, 0.25, 0.5, 1, 1.5, 2, 3, 4, 5, 6, 7, a.thickness):
        print(f"z = {zz:5.2f} mm from anode   CIE = {np.interp(zz, z, c):.3f}")


if __name__ == "__main__":
    main()
