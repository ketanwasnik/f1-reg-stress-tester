"""freeze_forecast.py (Step 6, decisions 59-62): rows, bracket signs, flags, anchors,
refusals, hashing and verification, on a synthetic data set that carries the recorded
v20 values wherever an anchor reads them."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import freeze_forecast as ff  # noqa: E402

RES_T = 0.0352


def _ladder(phi, lap, S, vmax=None):
    """phi / lap / S: {set: (8.5 value, 4 value)}."""
    vmax = vmax or phi
    k = ff.key
    return dict(phi={k(s, c): v[i] for s, v in phi.items() for i, c in enumerate(ff.CAPS)},
                lap_ms={k(s, c): v[i] for s, v in lap.items() for i, c in enumerate(ff.CAPS)},
                v_max={k(s, c): v[i] for s, v in vmax.items() for i, c in enumerate(ff.CAPS)},
                S={k(s, c): v[i] for s, v in S.items() for i, c in enumerate(ff.CAPS)},
                gates={"L1": True, "L2": True, "L3": True})


def _db(dtem, flat, res_f, n_ref, lift=0.0, notes=()):
    k = ff.key
    return dict(dtem={k(s, c): v[i] for s, v in dtem.items() for i, c in enumerate(ff.CAPS)},
                flat={k(s, c): v[i] for s, v in flat.items() for i, c in enumerate(ff.CAPS)},
                lift_worst=lift, n_ref=n_ref, res_f=res_f, notes=list(notes))


@pytest.fixture
def data():
    lad = {
        "suzuka/fast": _ladder(
            phi={"r26": (337.7, 312.9), "r27": (343.5, 321.1), "r27_a5": (333.5, 322.1)},
            lap={"r26": (90000.0, 91000.0), "r27": (89786.0, 90413.0),
                 "r27_a5": (89900.0, 90500.0)},
            S={"r26": (16.0, 24.23), "r27": (13.5, 25.43), "r27_a5": (10.0, 20.0)}),
        "suzuka/slow": _ladder(
            phi={"r26": (290.4, 283.7), "r27": (300.0, 285.0), "r27_a5": (300.0, 285.0)},
            lap={"r26": (95288.0, 97320.0), "r27": (94779.0, 96447.0),
                 "r27_a5": (94785.8, 96447.0)},
            S={"r26": (14.0, 23.71), "r27": (16.0, 21.82), "r27_a5": (15.0, 21.9)}),
        "monza/fast": _ladder(
            phi={"r26": (353.1, 352.5), "r27": (399.5, 373.6), "r27_a5": (347.0, 347.0)},
            lap={"r26": (73800.0, 74604.0), "r27": (72711.0, 73835.0),
                 "r27_a5": (73961.0, 74000.0)},
            S={"r26": (1.7, 8.4), "r27": (9.8, 28.1), "r27_a5": (2.0, 2.2)}),
        "monza/slow": _ladder(
            phi={"r26": (341.1, 312.0), "r27": (346.8, 323.1), "r27_a5": (327.3, 320.7)},
            lap={"r26": (82294.0, 84261.0), "r27": (81446.0, 83162.0),
                 "r27_a5": (81734.0, 83158.0)},
            S={"r26": (8.6, 22.2), "r27": (8.0, 28.5), "r27_a5": (2.4, 20.4)}),
    }
    db = {
        "suzuka/fast": _db({"r26": (1.254, 2.940), "r27": (0.794, 2.106)},
                           {"r26": (80.0, 70.0), "r27": (90.8, 79.7)}, 2.21, 16),
        "suzuka/slow": _db({"r26": (2.758, 4.789), "r27": (1.562, 3.229),
                            "r27_a5": (1.507, 3.168)},
                           {"r26": (70.0, 60.0), "r27": (83.7, 69.4)}, 2.00, 16),
        "monza/fast": _db({"r26": (1.381, 2.186), "r27": (1.768, 2.892),
                           "r27_a5": (0.432, 0.471)},
                          {"r26": (85.0, 80.0), "r27": (85.5, 85.1)}, 2.00, 6),
        "monza/slow": _db({"r26": (3.391, 5.358), "r27": (2.060, 3.776),
                           "r27_a5": (1.233, 2.656)},
                          {"r26": (70.0, 65.0), "r27": (85.6, 73.0)}, 2.00, 6),
    }
    return {"ladder": lad, "db": db}


def _row(rows, rid, circuit, cap):
    m = [r for r in rows if r["id"] == rid and r["circuit"] == circuit and r["cap"] == cap]
    assert len(m) == 1
    return m[0]


# ---------------------------------------------------------------- anchors ----
def test_anchors_pass_on_recorded_values(data):
    a = ff.check_anchors(data)
    assert len(a) == len(ff.ANCHORS) == 12
    assert [x[0] for x in a if not x[5]] == []


def test_anchor_fails_outside_tolerance(data):
    data["ladder"]["monza/fast"]["phi"]["r27|8.5"] += 0.06          # A4 46.46
    a = {x[0]: x[5] for x in ff.check_anchors(data)}
    assert a["A4"] is False and a["A1"] is True


def test_anchor_inside_tolerance_passes(data):
    data["db"]["monza/fast"]["dtem"]["r27|8.5"] += 0.0004
    assert {x[0]: x[5] for x in ff.check_anchors(data)}["A8"] is True


def test_anchor_missing_value_fails(data):
    del data["db"]["monza/slow"]
    a = {x[0]: x for x in ff.check_anchors(data)}
    assert a["A10"][2] is None and a["A10"][5] is False


def test_ladder_only_anchors(data):
    a = ff.check_anchors({"ladder": data["ladder"]}, ("ladder",))
    assert [x[0] for x in a] == ["A1", "A2", "A3", "A4", "A5", "A6", "A7"]
    assert all(x[5] for x in a)


def test_lift_anchor_fails_when_any_context_lifts(data):
    data["db"]["monza/slow"]["lift_worst"] = 0.001
    assert {x[0]: x[5] for x in ff.check_anchors(data)}["A12"] is False


# ----------------------------------------------------------------- across ----
@pytest.mark.parametrize("vf, vs, want", [
    (1.5, -2.0, "SIGN FLIPS with drag"),
    (-1.5, -2.0, "same sign in both worlds"),
    (1.198, -1.9, "below resolution in the fast world"),
    (-1.9, 0.5, "below resolution in the slow world"),
    (0.1, -0.1, "below resolution in both worlds"),
    (None, -0.054, "n/a: not judged in the fast world"),
    (None, None, "n/a: not judged in the fast and slow world"),
])
def test_across(vf, vs, want):
    assert ff.across(vf, vs, 1.2, 1.2) == want


def test_across_uses_each_world_resolution():
    assert ff.across(2.1, 2.1, 2.21, 2.0) == "below resolution in the fast world"


def test_across_exact_resolution_is_below():
    assert ff.across(1.2, 5.0, 1.2, 1.2) == "below resolution in the fast world"


# ------------------------------------------------------------------- rows ----
def test_row_count_and_order(data):
    rows = ff.build_rows(data, RES_T)
    per_id = {}
    for r in rows:
        per_id[r["id"]] = per_id.get(r["id"], 0) + 1
    assert per_id == {"L1": 4, "L2": 4, "L3": 2, "L4a": 4, "L4b": 4, "L4c": 4, "L5": 4,
                      "D2": 4, "D3": 4, "D4": 4}
    assert [r["id"] for r in rows][:4] == ["L1"] * 4


def test_monza_db2_flips_suzuka_holds(data):
    rows = ff.build_rows(data, RES_T)
    for cap in ff.CAPS:
        assert _row(rows, "D2", "monza", cap)["across"] == "SIGN FLIPS with drag"
        assert _row(rows, "D2", "suzuka", cap)["across"] == "same sign in both worlds"
    r = _row(rows, "D2", "monza", 8.5)
    assert r["values"]["fast"] == pytest.approx(0.387)
    assert r["detail"]["slow"] == "-1.331"


def test_suzuka_s4_below_resolution_in_fast(data):
    r = _row(ff.build_rows(data, RES_T), "L3", "suzuka", 4.0)
    assert r["values"]["fast"] == pytest.approx(1.2)
    assert r["across"] == "below resolution in the fast world"


def test_db4_suzuka_fast_not_judged(data):
    r = _row(ff.build_rows(data, RES_T), "D4", "suzuka", 8.5)
    assert r["values"]["fast"] is None and r["detail"]["fast"] == "n/a"
    assert r["across"] == "n/a: not judged in the fast world"


def test_db3_uses_res_f_per_world(data):
    r = _row(ff.build_rows(data, RES_T), "D3", "monza", 8.5)
    assert r["values"]["fast"] == pytest.approx(0.5)
    assert r["across"] == "below resolution in the fast world"
    assert r["detail"]["fast"] == "85.0 -> 85.5 (+0.5)"


def test_level_detail_rows(data):
    r = _row(ff.build_rows(data, RES_T), "L2", "monza", 8.5)
    assert r["detail"]["fast"] == "353.1 -> 399.5 (+46.4)"
    r = _row(ff.build_rows(data, RES_T), "L4b", "monza", 8.5)
    assert r["detail"]["fast"] == "399.5 -> 347.0 (-52.5)"


def test_lap_rows_sign_convention(data):
    rows = ff.build_rows(data, RES_T)
    assert _row(rows, "L5", "suzuka", 4.0)["values"]["fast"] == pytest.approx(-587.0)
    assert _row(rows, "L4c", "suzuka", 8.5)["values"]["slow"] == pytest.approx(6.8)
    assert _row(rows, "L4c", "monza", 4.0)["values"]["slow"] == pytest.approx(-4.0)


def test_missing_resolution_world_is_never_judged(data):
    del data["db"]["monza/slow"]
    r = _row(ff.build_rows(data, RES_T), "D3", "monza", 8.5)
    assert r["across"] == "n/a: not judged in the slow world"


# ------------------------------------------------------------------ flags ----
def test_flags_attach_by_circuit_world_cap(data):
    rows = ff.build_rows(data, RES_T)
    assert "P50[slow]" in _row(rows, "L1", "monza", 8.5)["flags"]
    assert "P50[slow]" not in _row(rows, "L1", "monza", 4.0)["flags"]
    assert "U2[slow]" in _row(rows, "L1", "monza", 4.0)["flags"]
    assert "U2[slow]" not in _row(rows, "L1", "monza", 8.5)["flags"]
    assert "RS[slow]" in _row(rows, "D2", "suzuka", 8.5)["flags"]
    assert _row(rows, "L1", "suzuka", 4.0)["flags"] == []
    d4 = _row(rows, "D4", "suzuka", 4.0)["flags"]
    assert d4[:2] == ["TAP", "DBB"] and "NJ[fast]" in d4
    assert "NJ[fast]" not in _row(rows, "D4", "monza", 4.0)["flags"]
    assert _row(rows, "D3", "monza", 8.5)["flags"] == ["V1F[fast]"]


def test_flags_never_duplicate():
    f = ff.row_flags("D3", "suzuka", 8.5)
    assert len(f) == len(set(f))
    assert f == ["RS[slow]", "LS[slow]", "V1F[fast]"]


def test_every_flag_has_text():
    assert {x[-1] for x in ff.ROW_FLAGS} <= set(ff.FLAGS)


# --------------------------------------------------------------------- D1 ----
def test_d1_no_lift(data):
    d1 = ff.d1_row(data)
    assert d1["n_ref"] == 44
    assert d1["verdict"] == "no LIFT on any of 44 references (worst 0.000 %)"


def test_d1_lift_present(data):
    data["db"]["suzuka/fast"]["lift_worst"] = 0.52
    assert ff.d1_row(data)["verdict"].startswith("LIFT present: worst 0.520 %")


# ------------------------------------------------------------------ gates ----
def test_gates(data):
    g = dict(ff.gate_lines(data))
    assert len(g) == 16 and all(g.values())
    data["ladder"]["monza/slow"]["gates"]["L3"] = False
    data["db"]["suzuka/fast"]["notes"].append("r27 free: INCOMPLETE, starts still pending")
    g = dict(ff.gate_lines(data))
    assert g["L3[monza/slow]"] is False and g["D-B complete[suzuka/fast]"] is False
    assert g["L3[monza/fast]"] is True


# ---------------------------------------------------------------- hashing ----
def test_digest_is_order_independent_and_sensitive():
    a = {"x/a.npz": "11", "x/b.npz": "22"}
    b = {"x/b.npz": "22", "x/a.npz": "11"}
    assert ff.digest(a) == ff.digest(b)
    assert ff.digest(a) != ff.digest({"x/a.npz": "11", "x/b.npz": "23"})
    assert ff.digest(a) != ff.digest({"x/a.npz": "22", "x/b.npz": "11"})


def test_recording_wrapper(tmp_path):
    sink = set()
    f = tmp_path / "a.npz"
    w = ff.recording(lambda p: None if "missing" in str(p) else {"ok": 1}, sink)
    assert ff.recording(w, sink) is w
    w(tmp_path / "missing.npz")
    assert sink == set()
    w(f)
    assert sink == {f.resolve()}


def test_rel_is_posix(tmp_path):
    (tmp_path / "data" / "x").mkdir(parents=True)
    f = tmp_path / "data" / "x" / "a.npz"
    f.write_bytes(b"1")
    assert ff.rel(f, tmp_path) == "data/x/a.npz"


# -------------------------------------------------------------- refusals ----
def test_refusals(data, tmp_path):
    a = ff.check_anchors(data)
    g = ff.gate_lines(data)
    assert ff.freeze_refusals(a, g, False, "2027-01-15", tmp_path) == []
    why = ff.freeze_refusals(a, g, True, "15/01/2027", tmp_path)
    assert any("commit first" in w for w in why) and any("YYYY-MM-DD" in w for w in why)
    assert ff.freeze_refusals(a, g, False, None, tmp_path) == ["date 'None' is not YYYY-MM-DD"]
    (tmp_path / ff.JSON_NAME).write_text("{}")
    assert ff.freeze_refusals(a, g, False, "2027-01-15", tmp_path) == [
        f"{ff.JSON_NAME} already exists (a frozen file is never overwritten)"]


def test_refusal_on_anchor_and_gate(data, tmp_path):
    data["ladder"]["suzuka/fast"]["phi"]["r27|8.5"] = 400.0
    data["ladder"]["suzuka/fast"]["gates"]["L1"] = False
    why = ff.freeze_refusals(ff.check_anchors(data), ff.gate_lines(data), False,
                             "2027-01-15", tmp_path)
    assert why == ["anchor A1 FAIL", "gate L1[suzuka/fast] FAIL"]


# ------------------------------------------------------- write and verify ----
def _built(data):
    return dict(data=data, files={}, rows=ff.build_rows(data, RES_T), d1=ff.d1_row(data),
                anchors=ff.check_anchors(data), gates=ff.gate_lines(data),
                commit="abc1234", dirty=False, res_t=np.float64(RES_T))


def test_render_and_write_and_verify(data, tmp_path):
    lap = tmp_path / "data" / "lap.npz"
    lap.parent.mkdir()
    lap.write_bytes(b"lap bytes")
    b = _built(data)
    b["files"] = {"data/lap.npz": ff.sha256_file(lap)}
    meta = dict(date="2027-01-15", commit="abc1234", n_files=1, digest=ff.digest(b["files"]))
    md = ff.render_md(b["rows"], b["d1"], b["anchors"], b["gates"], meta)
    assert md.count("\n| L") == 26 and md.count("\n| D") == 12
    assert "SIGN FLIPS with drag" in md and "**D1**" in md
    assert "- **NJ**:" in md and "- **RS**:" in md
    checks = md.split("## Checks at the freeze")[1].split("## Verify")[0]
    assert checks.count(" PASS\n") == 12 + 16 and " FAIL\n" not in checks
    out = tmp_path / "forecast"
    ff.write_freeze(out, md, ff.payload(b, "2027-01-15"))
    p = json.loads((out / ff.JSON_NAME).read_text())
    assert p["frozen"] == "2027-01-15" and p["inputs"]["n"] == 1
    assert p["inputs"]["digest"] == meta["digest"]
    assert (out / ff.MD_NAME).read_text() == md
    assert ff.verify_files(p["inputs"]["files"], tmp_path) == {"data/lap.npz": "ok"}
    lap.write_bytes(b"lap bytes changed")
    assert ff.verify_files(p["inputs"]["files"], tmp_path) == {"data/lap.npz": "changed"}
    lap.unlink()
    assert ff.verify_files(p["inputs"]["files"], tmp_path) == {"data/lap.npz": "missing"}


def test_markdown_lists_only_used_flags(data):
    b = _built(data)
    meta = dict(date="d", commit="c", n_files=0, digest="0")
    md = ff.render_md([r for r in b["rows"] if r["id"] == "L1"], b["d1"], [], [], meta)
    assert "- **P50**:" in md and "- **NJ**:" not in md


# ------------------------------------------------------------- the cells ----
def test_ladder_cell_through_accessors():
    res = {"rows": {"r26": {"ref": {8.5: dict(start="pert", lap=73.8, phi=353.1 / 3.6),
                                    4.0: dict(start="base", lap=74.604, phi=352.5 / 3.6)},
                            "S": {8.5: 1.7, 4.0: 8.4}, "complete": True}},
           "checks": {"L1": (np.True_, {}), "L2": (True, {}), "L3": (True, {})}}
    inp = {"caps_ref": (8.5, 4.0),
           "sets": {"r26": {"refs": {8.5: {"pert": {"v_max": 353.1 / 3.6}},
                                     4.0: {"base": {"v_max": 352.5 / 3.6}}}}}}
    c = ff.ladder_cell(res, inp)
    assert c["phi"]["r26|8.5"] == pytest.approx(353.1)
    assert c["lap_ms"]["r26|4"] == pytest.approx(74604.0)
    assert c["v_max"]["r26|4"] == pytest.approx(352.5)
    assert c["S"]["r26|8.5"] == 1.7
    assert c["phi"]["r27|8.5"] is None and c["S"]["r27_a5|4"] is None
    assert c["gates"] == {"L1": True, "L2": True, "L3": True}
    assert type(c["gates"]["L1"]) is bool
    json.dumps(c)


def test_ladder_cell_incomplete_row_has_no_spread():
    res = {"rows": {"r27": {"ref": {8.5: dict(start="base", lap=72.7, phi=100.0)},
                            "S": {8.5: 9.8}, "complete": False}},
           "checks": {"L1": (False, {}), "L2": (True, {}), "L3": (True, {})}}
    inp = {"caps_ref": (8.5, 4.0), "sets": {"r27": {"refs": {8.5: {"base": {}}}}}}
    c = ff.ladder_cell(res, inp)
    assert c["S"]["r27|8.5"] is None and c["lap_ms"]["r27|8.5"] == pytest.approx(72700.0)
    assert c["v_max"]["r27|8.5"] is None and c["gates"]["L1"] is False


def test_db_cell():
    res = {"ref": {("r26", 8.5): {"sh": {"time": {"flat": 0.80, "lift": 0.0}}},
                   ("r27", 8.5): {"sh": {"time": {"flat": 0.908, "lift": 1e-6}}}},
           "dtem": {("r26", 8.5): 1.254, ("r27", 8.5): 0.794},
           "res_f": 0.0221, "notes": ["n1"]}
    c = ff.db_cell(res)
    assert c["flat"]["r27|8.5"] == pytest.approx(90.8)
    assert c["dtem"]["r26|8.5"] == 1.254
    assert c["lift_worst"] == pytest.approx(1e-4) and c["n_ref"] == 2
    assert c["res_f"] == pytest.approx(2.21) and c["notes"] == ["n1"]
    json.dumps(c)


# -------------------------------------------------------------- git state ----
def _git(root, *a):
    import subprocess
    subprocess.run(["git", *a], cwd=root, check=True, capture_output=True)


def test_git_state_untracked_code_file_is_dirty(tmp_path):
    _git(tmp_path, "init", "-q")
    _git(tmp_path, "config", "user.email", "t@t")
    _git(tmp_path, "config", "user.name", "t")
    (tmp_path / "README.md").write_text("x\n")
    _git(tmp_path, "add", "README.md")
    _git(tmp_path, "commit", "-q", "-m", "c")
    head, dirty = ff.git_state(tmp_path)
    assert len(head) == 40 and dirty is False
    (tmp_path / "scripts").mkdir()
    (tmp_path / "scripts" / "freeze_forecast.py").write_text("x\n")
    assert ff.git_state(tmp_path)[1] is True                    # untracked code file
    (tmp_path / "notes.txt").write_text("x\n")
    _git(tmp_path, "add", "scripts/freeze_forecast.py")
    _git(tmp_path, "commit", "-q", "-m", "c2")
    assert ff.git_state(tmp_path)[1] is False                   # other untracked: fine
    (tmp_path / "README.md").write_text("y\n")
    assert ff.git_state(tmp_path)[1] is True                    # tracked change