"""D-C diagnostic (C5.2.9 4.5 MJ at Suzuka slow): prediction kernel and constants."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import dc_diag_soc45 as dg  # noqa: E402


def test_constants():
    import dc_metrics as dm
    assert dg.ENTRY_RES_KMH == dm.RES_A_KMH == 1.0
    assert dg.WINDOW == 8 and dg.STEMS == ("r26", "r26_l_soc")


def test_judge_px():
    a = dict(v_in=200.0, binds_m=False)
    assert dg.judge_px({"r26": a, "r26_l_soc": dict(v_in=199.0, binds_m=False)}) == \
        (True, True)
    assert dg.judge_px({"r26": a, "r26_l_soc": dict(v_in=199.1, binds_m=False)}) == \
        (True, False)
    assert dg.judge_px({"r26": a, "r26_l_soc": dict(v_in=190.0, binds_m=True)}) == \
        (False, True)
    assert dg.judge_px({"r26": a}) == (None, None)