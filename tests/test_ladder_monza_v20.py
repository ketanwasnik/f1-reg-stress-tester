"""Decision 40 (a): Monza keeps 8.5 / 4 MJ; MZ4 is judged per world in its v20 form
(fast: r26 and r27 8.5 MJ references uncapped; slow: both binding)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import ladder_w8 as lw                                            # noqa: E402


def _summ(sh_r26, sh_r27, complete=True, R=(2.5, 2.8), S4=(3.8, 27.3)):
    return dict(caps=(8.5, 4.0), complete={"r26": complete, "r27": complete},
                R={"r26": R[0], "r27": R[1]},
                S={"r26": {4.0: S4[0]}, "r27": {4.0: S4[1]}},
                shadow={"r26": sh_r26, "r27": sh_r27})


def test_mz4_v20_expectations():
    assert lw.MZ4_V20 == {"fast": "uncapped", "slow": "binding"}
    assert lw.MZ_SETS == ("r26", "r27")


def test_mz4_per_world():
    p, _ = lw.monza_preds({"fast": _summ(0.0, 0.0005), "slow": _summ(0.146, 0.2)})
    assert p["MZ4[fast]"] is True and p["MZ4[slow]"] is True
    p, _ = lw.monza_preds({"fast": _summ(0.0, 0.05), "slow": _summ(0.146, 0.0)})
    assert p["MZ4[fast]"] is False and p["MZ4[slow]"] is False
    p, _ = lw.monza_preds({"fast": _summ(np.nan, 0.0), "slow": _summ(0.146, 0.2)})
    assert p["MZ4[fast]"] is None


def test_mz1_to_mz3_unchanged():
    p, dR = lw.monza_preds({"fast": _summ(0.0, 0.0, R=(2.52, 2.77)),
                            "slow": _summ(0.1, 0.1, R=(8.40, 3.07))})
    assert p["MZ1[fast]"] and not p["MZ1[slow]"]
    assert p["MZ3"] is not None and not p["MZ3"]          # dR changes sign
    assert abs(dR["fast"] - 0.25) < 1e-12
    assert p["MZ2[fast]"]
    p, _ = lw.monza_preds({"fast": _summ(0.0, 0.0, complete=False),
                           "slow": _summ(0.1, 0.1)})
    assert p["MZ1[fast]"] is None and p["MZ3"] is None