"""Every Step time feature in a ring deck must put frame k on Values[k], the last frame included.

Emulates OpenTOPAS TsDoubleFromTimeFeatureStep::GetDoubleValue (4.3.0): the sequence time of frame k is
t_k = TimelineStart + k * (TimelineEnd - TimelineStart) / NumberOfSequentialTimes; the lookup first
wraps t while t >= Times[last], then returns Values[i] for the first Times[i] > t (std::map upper_bound).
Decks written with left-edge Times (0, 1, ..., N-1) fail this test: frames shift to the next value and
the last frame wraps to the start of the cycle.

Run:  python3 tests/test_step_times.py     (no TOPAS needed)
"""
import bisect
import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")


def step_index(times, t):
    """Index returned by the OpenTOPAS Step lookup at sequence time t."""
    while t >= times[-1]:
        t -= times[-1]
    i = bisect.bisect_right(times, t)
    if i >= len(times):
        raise AssertionError(f"t = {t} past the last Times entry")
    return i


def check_deck(text, name):
    n = int(re.search(r"i:Tf/NumberOfSequentialTimes\s*=\s*(\d+)", text).group(1))
    t0 = float(re.search(r"d:Tf/TimelineStart\s*=\s*([-0-9.eE]+)", text).group(1))
    t1 = float(re.search(r"d:Tf/TimelineEnd\s*=\s*([-0-9.eE]+)", text).group(1))
    feats = re.findall(r"dv:Tf/(\S+)/Times\s*=\s*(\d+)\s+([-0-9.eE ]+?)\s+s\s*$", text, re.M)
    assert feats, f"{name}: no Step time features found"
    for tf, cnt, vals in feats:
        times = [float(x) for x in vals.split()]
        assert len(times) == int(cnt) == n, f"{name}: Tf/{tf} has {len(times)} Times for {n} frames"
        got = [step_index(times, t0 + k * (t1 - t0) / n) for k in range(n)]
        bad = [k for k in range(n) if got[k] != k]
        assert not bad, f"{name}: Tf/{tf} frames {bad[:6]} land on values {[got[k] for k in bad[:6]]}"
    return len(feats), n


def test_left_edges_are_caught():
    deck = ("i:Tf/NumberOfSequentialTimes = 4\nd:Tf/TimelineStart = 0. s\nd:Tf/TimelineEnd = 3. s\n"
            "dv:Tf/X/Times = 4 0 1 2 3 s\n")
    try:
        check_deck(deck, "left-edge example")
    except AssertionError:
        return
    raise AssertionError("left-edge Times passed the check")


def test_tool_output():
    with tempfile.TemporaryDirectory() as td:
        for extra in ([], ["--acquire", "--histories", "1000"], ["--no-collimator"]):
            out = os.path.join(td, "deck.txt")
            subprocess.run([sys.executable, os.path.join(ROOT, "tools", "make_ring_motion.py"), "--system",
                            "starguide", "--ellipse", "150", "100", "--out", out, *extra],
                           check=True, capture_output=True)
            nf, n = check_deck(open(out).read(), "make_ring_motion " + " ".join(extra))
            print(f"ok make_ring_motion {' '.join(extra) or '(default)'}: {nf} features x {n} frames")


def test_shipped_examples():
    for f in ("starguide_ring.txt", "starguide_ring_acquire.txt"):
        p = os.path.join(ROOT, "examples", "acquisition", f)
        nf, n = check_deck(open(p).read(), f)
        print(f"ok {f}: {nf} features x {n} frames")


if __name__ == "__main__":
    test_left_edges_are_caught(); print("ok left-edge Times are caught")
    test_tool_output()
    test_shipped_examples()
