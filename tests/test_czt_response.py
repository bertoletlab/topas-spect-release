"""Value tests for tools/czt_response.py (no TOPAS needed).  Run: python3 tests/test_czt_response.py"""
import math, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "tools"))
import czt_response as C


def test_weighting_potential_bounds():
    z = np.array([0.0, 7.25])
    phi = C.weighting_potential(z)
    assert abs(phi[0] - 1) < 1e-9 and abs(phi[1]) < 1e-6
    # small-pixel effect: most of the potential drop sits within about one pitch of the anode
    assert C.weighting_potential([2.46])[0] < 0.2


def test_no_trapping_gives_full_charge():
    z, c = C.cie_table(mutau_h=1e3, mutau_e=1e3)
    assert np.all(np.abs(c[5:-5] - 1) < 0.01)


def test_hole_trapping_tail_shape():
    z, c = C.cie_table()
    assert c[-1] > 0.99                      # cathode side reads full energy
    assert np.interp(0.25, z, c) < 0.6       # near the anode the holes are lost
    assert np.all(np.diff(c) >= -1e-6)       # monotone in distance from the anode


def test_window_probability_unit():
    f = C.frac_fwhm_linear(140.5, 0.0527, 208.0, 0.057)
    p = C.window_probability([208.0], 0, 1e4, f)
    assert abs(p[0] - 1) < 1e-9


if __name__ == "__main__":
    for k, v in list(globals().items()):
        if k.startswith("test_"):
            v(); print("ok", k)
