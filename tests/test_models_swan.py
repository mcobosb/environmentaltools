"""Tests of environmentaltools.models.swan (no SWAN executable needed)."""

import json

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from environmentaltools.models import swan
from environmentaltools.models.common import Grid


@pytest.fixture
def project(tmp_path):
    xs, ys = np.meshgrid(np.linspace(-1000, 11000, 40), np.linspace(-1000, 9000, 40))
    np.savetxt(tmp_path / "bathy.xyz", np.column_stack([xs.ravel(), ys.ravel(), 50 - ys.ravel() / 200]))
    pd.DataFrame({"name": ["A", "B"], "x": [5000.0, 7000.0], "y": [6000.0, 7000.0]}).to_csv(
        tmp_path / "points.csv", index=False)
    pd.DataFrame({"id": [1, 2], "Hs": [1.5, 3.0], "Tp": [6.0, 9.0], "DirM": [250.0, 80.0],
                  "Vv": [0.0, 12.0], "DirV": [260.0, 70.0]}).to_csv(tmp_path / "states.csv", index=False)
    cfg = {
        "project": "test",
        "grids": {
            "outer": {"regular": {"xp": 0, "yp": 0, "alp": 0, "dx": 500, "dy": 500, "nx": 21, "ny": 17},
                      "bathymetry": {"file": "bathy.xyz"},
                      "boundaries": [{"side": "S"},
                                     {"segment_ij": [20, 0, 20, 16],
                                      "variable": [{"s": 0, "hs": 0.8, "dir": 10}, {"s": 8000, "hs": 1.0}]}]},
            "inner": {"regular": {"xp": 3000, "yp": 4000, "alp": 0, "dx": 100, "dy": 100, "nx": 41, "ny": 31},
                      "bathymetry": {"file": "bathy.xyz"}, "nested_in": "outer"},
        },
        "outputs": {"points": "points.csv", "maps": {"inner": {"quantities": ["XP", "YP", "HSIGN"]}}},
        "states": {"file": "states.csv", "id": "id"},
        "variants": {"S1": {}, "S0": {"physics": {"wcap": "WCAP KOMEN delta=1", "setup": None}}},
    }
    import yaml

    f = tmp_path / "swan.yaml"
    f.write_text(yaml.safe_dump(cfg))
    return swan.load_config(f)


def test_grid_order_and_perimeter(project):
    assert project.grid_names == ["outer", "inner"]
    g = project.grids()["inner"]
    j, i = g.perimeter()
    assert len(j) == 2 * (41 + 31) - 4
    assert (j[0], i[0]) == (0, 0) and (j[41], i[41]) == (1, 40)


def test_prepare_writes_cases(project):
    man = swan.prepare(project, verbose=False)
    assert len(man) == 4 and set(man.variant) == {"S0", "S1"}
    root = project.cases_dir
    common = root / "_common"
    assert (common / "nest_inner.pts").exists() and (common / "points.pts").exists()
    s1 = (root / "S1" / "1" / "INPUT_1_outer").read_bytes().decode()
    assert "\r\n" in s1
    s1 = s1.replace("\r\n", "\n")
    assert "CGRID REGULAR 0 0 0 10000 8000 20 16" in s1
    assert "BOUN SIDE S CCW CONSTANT PAR 1.50 6.00 250.00 4.00" in s1
    assert "VARIABLE PAR 0.0 1.20 6.00 260.00 4.00 _" in s1
    assert "WIND 0.01 260.00" in s1                       # min_wind
    assert "SPEC 'NEST1' SPEC2D ABS 'nest_inner.sp2'" in s1
    assert "WCAP KOMEN delta=0" in s1 and "SETUP" in s1
    assert s1.endswith("\nCOMPUTE\nSTOP\n")               # without STATIONARY (an error with a gfortran build)
    s0 = (root / "S0" / "1" / "INPUT_1_outer").read_text()
    assert "WCAP KOMEN delta=1" in s0 and "SETUP" not in s0
    inner = (root / "S1" / "2" / "INPUT_2_inner").read_text()
    assert "BOUN NEST 'nest_inner.sp2' CLOSED" in inner and "TABLE 'COMPGRID' NOHEAD 'map_inner.tab'" in inner
    meta = json.loads((root / "S1" / "2" / "case.json").read_text())
    assert [s["grid"] for s in meta["stages"]] == ["outer", "inner"]


def test_read_table_and_print(tmp_path):
    (tmp_path / "p.tab").write_text(
        "%\n% Run:  Table:PTS  SWAN version:41.51.3\n%\n%  Xp  Yp  Hsig  X-Windv  Y-Windv\n%  [m] [m] [m] [m/s] [m/s]\n%\n"
        "  1.0  2.0  0.50  1.0  2.0\n  3.0  4.0  -9.0  1.0  2.0\n")
    t = swan.read_table(tmp_path / "p.tab", ["XP", "YP", "HSIGN", "WIND"])
    assert list(t.columns) == ["x", "y", "hs", "wind_x", "wind_y"] and np.isnan(t.hs[1])
    assert swan.read_table(tmp_path / "p.tab").columns[2] == "Hsig"
    (tmp_path / "PRINT").write_text("DELTARES VERSION NUMBER 41.51.3\n iteration    7; sweep 4\n"
                                    " accuracy OK in  97.50 % of wet grid points ( 97.00 % required)\n")
    p = swan.read_print(tmp_path / "PRINT")
    assert p["converged"] and p["iterations"] == 7 and p["version"] == "41.51.3"
    assert (p["errors"], p["warnings"], p["messages"]) == (0, 0, [])


def test_print_messages_and_case_diagnostics(tmp_path):
    """Every kind of SWAN message is counted (MSGERR writes 'Warning', 'Error', 'Severe error', 'Terminating
    error'; a few are written as '** WARNING :'), and a case that did not converge is reported."""
    from environmentaltools.models.swan.run import case_diagnostics

    (tmp_path / "PRINT_outer").write_text(
        " iteration    3; sweep 4\n accuracy OK in  99.10 % of wet grid points ( 97.00 % required)\n"
        "  ** WARNING : Differences in wave height at the boundary\n"
        " ** Warning          : Wind velocity is zero\n ** Warning          : Wind velocity is zero\n"
        " ** Error            : It is not recommended to use quadruplets\n"
        " ** Severe error     : grid too small\n ** Terminating error: no input\n")
    p = swan.read_print(tmp_path / "PRINT_outer")
    assert (p["warnings"], p["errors"]) == (3, 3)
    assert p["messages"][:2] == ["Warning: Differences in wave height at the boundary",
                                 "Warning: Wind velocity is zero"]                # each one once
    (tmp_path / "PRINT_inner").write_text(
        " iteration   50; sweep 4\n accuracy OK in  96.20 % of wet grid points ( 97.00 % required)\n")
    note, info = case_diagnostics(tmp_path, ["outer", "inner"])
    assert note == "outer: 3 SWAN errors, 3 SWAN warnings; inner: not converged (96.2 % < 97 %)"
    assert not info["inner"]["converged"]
    (tmp_path / "PRINT_inner").write_text(" accuracy OK in  99.00 % of wet grid points ( 97.00 % required)\n")
    (tmp_path / "PRINT_outer").write_text(" accuracy OK in  98.00 % of wet grid points ( 97.00 % required)\n")
    assert case_diagnostics(tmp_path, ["outer", "inner"])[0] == ""              # nothing to look at


def test_delft_grid_roundtrip(tmp_path):
    g = Grid.regular_grid(0, 0, 30, 10, 20, 5, 4)
    lines = ["Coordinate System = Cartesian", "Missing Value = -999", "       5       4", " 0 0 0"]
    for arr in (g.x, g.y):
        for j in range(4):
            lines.append(f" ETA=    {j + 1}   " + "   ".join(f"{v:.6f}" for v in arr[j]))
    (tmp_path / "g.grd").write_text("\n".join(lines))
    (tmp_path / "g.dep").write_text("\n".join(" ".join(["10.0"] * 6) for _ in range(5)))
    h = Grid.from_delft(tmp_path / "g.grd", tmp_path / "g.dep")
    assert np.allclose(h.x, g.x, atol=1e-5) and h.depth.shape == (4, 5) and (h.mxc, h.myc) == (4, 3)


@pytest.mark.skipif(__import__("platform").system() == "Windows", reason="fake executable is a shell script")
def test_run_with_fake_executable(project, tmp_path):
    exe = tmp_path / "fake_swan"
    exe.write_text("#!/bin/sh\n"
                   "for f in $(grep -o \"'[a-z_]*\\.\\(tab\\|sp2\\)'\" INPUT | tr -d \"'\"); do printf '  1.0 2.0 0.5\\n  3.0 4.0 0.7\\n' > $f; done\n"
                   "printf 'DELTARES VERSION NUMBER 41.51.3\\n iteration 3; sweep 4\\n"
                   " accuracy OK in  98.00 %% of wet grid points ( 97.00 %% required)\\n' > PRINT\n")
    exe.chmod(0o755)
    cfg = swan.load_config(project.file, {"executable": str(exe), "outputs": {"point_quantities": ["XP", "YP", "HSIGN"]},
                                          "variants": {}})
    swan.prepare(cfg, verbose=False)
    assert set(pd.read_excel(cfg.overview_file)["result"]) == {"pending"}
    log = swan.run(cfg, filter="1", verbose=False)
    assert log.ok.all() and (cfg.results_dir / "1" / "done.json").exists()
    overview = pd.read_excel(cfg.overview_file, dtype={"case": str}).set_index("case")["result"]   # updated by run
    assert overview["1"] == "done" and overview["2"] == "pending"
    assert swan.run(cfg, verbose=False).shape[0] == 1          # only case "2" was pending
    assert set(pd.read_excel(cfg.overview_file)["result"]) == {"done"}
    s = swan.summary(cfg)
    assert len(s) == 4 and s.converged.all()
    pts = swan.read_points(cfg)
    assert set(pts.grid) == {"outer", "inner"} and len(pts) == 2 * 2 * 2 and "Hs" in pts   # cases × grids × points


def _fake_swan_with_maps(tmp_path):
    exe = tmp_path / "fake_swan"
    # points: 2 rows (x y hs); maps: the whole grid (x y hs) read from the coordinates of the regular grid
    exe.write_text("#!/bin/sh\n"
                   "for f in $(grep -o \"'points_[a-z]*\\.tab'\" INPUT | tr -d \"'\"); do printf '1 2 0.5\\n3 4 0.7\\n' > $f; done\n"
                   "for f in $(grep -o \"'map_[a-z]*\\.tab'\" INPUT | tr -d \"'\"); do "
                   "awk 'BEGIN{for(i=0;i<20;i++)for(j=0;j<20;j++)print 3000+100*i, 4000+100*j, 1+i/20}' > $f; done\n"
                   "printf ' iteration 3; sweep 4\\n accuracy OK in  98.00 %% of wet grid points ( 97.00 %% required)\\n' > PRINT\n")
    exe.chmod(0o755)
    return exe


@pytest.mark.skipif(__import__("platform").system() == "Windows", reason="fake executable is a shell script")
def test_archive_maps_and_figures(project, tmp_path):
    exe = _fake_swan_with_maps(tmp_path)
    cfg = swan.load_config(project.file, {
        "executable": str(exe), "archive_dir": str(tmp_path / "archive"), "variants": {},
        "outputs": {"point_quantities": ["XP", "YP", "HSIGN"],
                    "maps": {"inner": {"quantities": ["XP", "YP", "HSIGN"], "store": "archive"}},
                    "figures": {"quantity": "hs", "dpi": 50}}})
    swan.prepare(cfg, verbose=False, overwrite=True)
    log = swan.run(cfg, cases=["1"], verbose=False)
    assert log.ok.all() and "figure_error" not in log
    assert (tmp_path / "archive" / "1" / "map_inner.tab").exists()
    assert not (cfg.results_dir / "1" / "map_inner.tab").exists()
    assert (cfg.results_dir / "1" / "maps_1.png").exists()
    assert len(swan.read_map(cfg, "1", "inner")) == 400              # found in archive_dir
    assert swan.run(cfg, cases=["1"], force=True, verbose=False).ok.all()
    with pytest.raises(ValueError):
        swan.load_config(project.file, {"outputs": {"maps": {"inner": {"quantities": ["HSIGN"], "store": "archive"}}}})


def _fake_swan(tmp_path):
    exe = tmp_path / "fake_swan"
    exe.write_text("#!/bin/sh\n"
                   "for f in $(grep -o \"'[a-z_]*\\.\\(tab\\|sp2\\)'\" INPUT | tr -d \"'\"); do printf '  1.0 2.0 0.5\\n  3.0 4.0 0.7\\n' > $f; done\n"
                   "printf ' iteration 3; sweep 4\\n accuracy OK in  98.00 %% of wet grid points ( 97.00 %% required)\\n' > PRINT\n")
    exe.chmod(0o755)
    return exe


def test_prepare_only_redoes_what_changed(project, tmp_path):
    """A second prepare keeps everything; a changed state updates only its cases; overwrite keeps the results."""
    cfg = swan.load_config(project.file, {"variants": {}, "executable": str(_fake_swan(tmp_path)),
                                          "outputs": {"point_quantities": ["XP", "YP", "HSIGN"]}})
    assert set(swan.prepare(cfg, verbose=False)["status"]) == {"created"}
    assert cfg.overview_file.exists()
    swan.run(cfg, verbose=False)
    assert set(swan.prepare(cfg, verbose=False)["status"]) == {"kept"}
    assert set(swan.prepare(cfg, overwrite=True, verbose=False)["status"]) == {"kept"}
    assert (cfg.results_dir / "1" / "done.json").exists()                   # same content: result kept

    states = pd.read_csv(tmp_path / "states.csv")
    states.loc[states.id == 2, "Hs"] = 3.5
    states.to_csv(tmp_path / "states.csv", index=False)
    status = swan.prepare(cfg, verbose=False).set_index("case")["status"]
    assert status["2"] == "updated" and status["1"] == "kept"
    assert not (cfg.results_dir / "2" / "done.json").exists() and (cfg.results_dir / "1" / "done.json").exists()
    assert list(swan.run(cfg, verbose=False)["case"]) == ["2"]

    # a change of the grids/points (_common) updates every case
    pd.DataFrame({"name": ["A"], "x": [5000.0], "y": [6000.0]}).to_csv(tmp_path / "points.csv", index=False)
    assert set(swan.prepare(cfg, verbose=False)["status"]) == {"updated"}


def test_variants_table(project, tmp_path):
    pd.DataFrame({"variant": ["S1", "S0", "D2"], "description": ["base", "Komen delta 1", ""],
                  "physics.wcap": [None, "WCAP KOMEN delta=1", None], "physics.setup": [None, "off", None],
                  "boundary_spectrum.spreading_value": [None, None, 2]}).to_excel(tmp_path / "variants.xlsx", index=False)
    cfg = swan.load_config(project.file, {"variants": {}, "variants_file": "variants.xlsx"})
    assert cfg["variants"] == {"S1": {}, "S0": {"physics": {"wcap": "WCAP KOMEN delta=1", "setup": None}},
                               "D2": {"boundary_spectrum": {"spreading_value": 2}}}
    man = swan.prepare(cfg, verbose=False)
    assert sorted(man["case"]) == ["D2/1", "D2/2", "S0/1", "S0/2", "S1/1", "S1/2"]
    text = (cfg.cases_dir / "S0" / "1" / "INPUT_1_outer").read_text(encoding="latin-1")
    assert "WCAP KOMEN delta=1" in text and "SETUP" not in text
    overview = pd.read_excel(cfg.overview_file, sheet_name=None)
    assert {"cases", "variants", "grids", "legend"} <= set(overview)
    v = overview["variants"].set_index("parameter")
    assert v.loc["physics.wcap", "S0"] == "WCAP KOMEN delta=1" and v.loc["physics.wcap", "base"] == "WCAP KOMEN delta=0"
    with pytest.raises(ValueError):                       # same variant in the YAML and in the table
        swan.load_config(project.file, {"variants": {"S1": {}}, "variants_file": "variants.xlsx"})


def test_check_config_breaking_removed(project, capsys):
    """Removing BREAK leaves SWAN's default breaking (checked with SWAN 41.51): prepare warns, naming the variants;
    OFF BREAKING switches it off and gives no warning."""
    assert swan.check_config(project) == []
    cfg = swan.load_config(project.file, {"variants": {"S1": {}, "nb": {"physics": {"breaking": None}},
                                                       "ob": {"physics": {"breaking": "OFF BREAKING"}}}})
    assert swan.check_config(cfg.variant("ob")) == []
    assert "OFF BREAKING" in swan.check_config(cfg.variant("nb"))[0]
    swan.prepare(cfg, verbose=False)
    out = capsys.readouterr().out
    assert "Warning: physics.breaking is removed" in out and out.count("physics.breaking") == 1
    assert "(variants: nb)" in out


def test_states_with_dates(project, tmp_path):
    """states: time makes every state an instant: named after its date without id, stored in case.json (so that
    read_points gives a time series); repeated dates are an error; an id column still names the states."""
    pd.DataFrame({"name": ["a", "b"], "date": ["2021-01-10 00:00", "2021-01-10 01:00"], "Hs": [1.5, 3.0],
                  "Tp": [6.0, 9.0], "DirM": [250.0, 80.0], "Vv": [5.0, 12.0],
                  "DirV": [260.0, 70.0]}).to_csv(tmp_path / "ts.csv", index=False)
    cfg = swan.load_config(project.file, {"states": {"file": "ts.csv", "id": None, "time": "date"}, "variants": {}})
    states = swan.load_states(cfg)
    assert list(states.index) == ["20210110T0000", "20210110T0100"]
    assert states["time"].iloc[1] == pd.Timestamp("2021-01-10 01:00")
    swan.prepare(cfg, verbose=False)
    meta = json.loads((cfg.cases_dir / "20210110T0100" / "case.json").read_text())
    assert meta["values"]["time"] == "2021-01-10T01:00:00" and meta["values"]["Hs"] == 3.0
    named = swan.load_config(project.file, {"states": {"file": "ts.csv", "id": "name", "time": "date"}})
    assert list(swan.load_states(named).index) == ["a", "b"]
    pd.DataFrame({"date": ["2021-01-10", "2021-01-10"], "Hs": [1, 2], "Tp": [6, 9], "DirM": [0, 0]}).to_csv(
        tmp_path / "rep.csv", index=False)
    with pytest.raises(ValueError, match="repeated dates"):
        swan.load_states(swan.load_config(project.file, {"states": {"file": "rep.csv", "id": None, "time": "date"}}))


def test_states_figure(project):
    """prepare draws the sea states next to cases_overview.xlsx; without wind columns the wind rose says so."""
    swan.prepare(project, verbose=False)
    assert (project.overview_file.parent / "states.png").exists()
    states = swan.load_states(project).drop(columns=["Vv", "DirV"])
    fig = swan.plot_states(states)
    assert len(fig.axes) == 3 and any(t.get_text() == "no wind" for t in fig.axes[2].texts)


def test_postprocess_and_command_line(project, tmp_path):
    from environmentaltools.models.swan.__main__ import main

    import yaml

    f = tmp_path / "swan_cli.yaml"
    f.write_text(yaml.safe_dump({**yaml.safe_load(project.file.read_text()), "variants": {},
                                 "executable": str(_fake_swan(tmp_path)),
                                 "outputs": {**yaml.safe_load(project.file.read_text())["outputs"], "maps": {},
                                             "point_quantities": ["XP", "YP", "HSIGN"]}}))
    main(["all", str(f)])
    cfg = swan.load_config(f)
    # what the steps write in outputs/, one folder per step; the run folder (3_run/_run) is gone once the cases finish
    assert sorted(p.name for p in (tmp_path / "outputs").iterdir()) == ["2_prepare", "3_run", "4_postprocess"]
    assert cfg.results_dir == tmp_path / "outputs" / "3_run" and not (cfg.results_dir / "_run").exists()
    pts = pd.read_excel(cfg.postprocess_dir / "extract" / "points.xlsx")
    assert len(pts) == 2 * 2 * 2 and {"case", "grid", "point", "hs", "Hs"} <= set(pts.columns)
    assert len(pd.read_excel(cfg.postprocess_dir / "convergence.xlsx")) == 4
    assert set(swan.postprocess(cfg, verbose=False)["status"]) == {"up to date"}

    import time

    time.sleep(0.05)
    raw = yaml.safe_load(f.read_text())
    f.write_text(yaml.safe_dump({**raw, "timeout_hours": 5}))             # block 3: nothing to postprocess again
    assert set(swan.postprocess(swan.load_config(f), verbose=False)["status"]) == {"up to date"}
    raw["outputs"]["figures"] = {"quantity": "hs"}
    f.write_text(yaml.safe_dump(raw))                                     # outputs: the tables again
    status = swan.postprocess(swan.load_config(f), verbose=False).set_index("output")["status"]
    assert status["extract/points.xlsx"].startswith("written")


def test_compare_variants():
    """a − b state by state on the finest grid of each point; directions in (−180, 180]; summary per point."""
    rows = []
    for v, hs, d in (("base", 2.0, 355.0), ("k1", 2.5, 5.0)):
        for g, f in (("outer", 1.0), ("inner", 0.9)):
            rows += [{"case": f"{v}/s1", "state": "s1", "variant": v, "grid": g, "point": "A", "hs": hs * f,
                      "tps": 10.0, "dir": d},
                     {"case": f"{v}/s1", "state": "s1", "variant": v, "grid": g, "point": "B",
                      "hs": np.nan if g == "inner" else hs, "tps": 9.0, "dir": d}]      # B outside the inner grid
    summ, cases = swan.compare_variants(pd.DataFrame(rows), "k1", "base", grids=["outer", "inner"])
    c = cases.set_index("point")
    assert c.loc["A", "grid"] == "inner" and c.loc["B", "grid"] == "outer"
    assert c.loc["A", "hs_diff"] == pytest.approx(0.45) and c.loc["B", "hs_diff"] == pytest.approx(0.5)
    assert c.loc["A", "dir_diff"] == pytest.approx(10.0)                          # 5 − 355, not −350
    s = summ.set_index(["point", "quantity"])
    assert s.loc[("B", "hs"), "max_rel_diff"] == pytest.approx(0.25) and s.loc[("A", "tps"), "max_abs_diff"] == 0


def test_compare_mode_and_old_postprocess_section(project, tmp_path, capsys):
    """compare: every variant against the reference (files in compare/); the old 'postprocess: maps:' section of a
    project file is read as 'extract: maps:'."""
    import yaml

    raw = yaml.safe_load(project.file.read_text())
    f = tmp_path / "old.yaml"
    f.write_text(yaml.safe_dump({**raw, "postprocess": {"maps": {"cases": ["1"]}}}))
    with pytest.warns(DeprecationWarning):
        old = swan.load_config(f)
    assert old["extract"]["maps"]["cases"] == ["1"] and "'postprocess: maps:' is now" in capsys.readouterr().out
    cfg = swan.load_config(project.file, {"executable": str(_fake_swan(tmp_path)),
                                          "outputs": {"maps": {}, "point_quantities": ["XP", "YP", "HSIGN"]},
                                          "compare": {"reference": "S1", "quantities": ["hs"]}})
    assert swan.compare_pairs(cfg) == [("S0", "S1")]
    swan.prepare(cfg, verbose=False)
    swan.run(cfg, verbose=False)
    status = dict(swan.postprocess(cfg, verbose=False)[["output", "status"]].to_numpy())
    assert status["compare/S0_vs_S1.xlsx"].startswith("written")
    assert (cfg.postprocess_dir / "compare" / "S0_vs_S1.png").exists()
    assert set(pd.read_excel(cfg.postprocess_dir / "compare" / "S0_vs_S1.xlsx", sheet_name=None)) >= {"summary",
                                                                                                    "cases"}
    with pytest.raises(ValueError, match="compare: unknown variants"):
        swan.load_config(project.file, {"compare": {"reference": "nope"}})


def test_compare_observations_pairs_and_metrics():
    """Each model instant takes the closest observation within max_lag_minutes; metrics of error_metrics."""
    t = pd.date_range("2021-01-10", periods=4, freq="h")
    series = pd.DataFrame({"variant": "base", "time": t, "point": "A", "hs": [1.0, 2.0, 3.0, 4.0]})
    obs_t = [t[0] + pd.Timedelta(minutes=5), t[1], t[2] - pd.Timedelta(minutes=10), t[3] + pd.Timedelta(minutes=40)]
    obs = pd.DataFrame({"A_hs": [1.1, 2.2, 3.3, 9.9]}, index=pd.DatetimeIndex(obs_t, name="time"))
    stations = pd.DataFrame({"name": ["A_hs"], "variable": ["hs"], "point": ["A"]})
    metrics, pairs = swan.compare_observations(series, stations, obs, max_lag_minutes=30)
    m = metrics.iloc[0]
    assert m["n"] == 3 and len(pairs) == 3                        # the last one is 40 min away: not paired
    assert m["bias"] == pytest.approx(-0.2) and m["obs_mean"] == pytest.approx(2.2)
    assert m["si"] == pytest.approx(np.std([-0.1, -0.2, -0.3]) / 2.2)


def test_observations_mode(project, tmp_path):
    """Cases with a date against a buoy; a model series made outside (model_series); no dates: a clear error."""
    pd.DataFrame({"date": ["2021-01-10 00:00", "2021-01-10 01:00"], "Hs": [1.5, 3.0], "Tp": [6.0, 9.0],
                  "DirM": [250.0, 80.0], "Vv": [5.0, 12.0], "DirV": [260.0, 70.0]}).to_csv(tmp_path / "ts.csv",
                                                                                         index=False)
    pd.DataFrame({"time": ["2021-01-10 00:05", "2021-01-10 01:05"], "buoy_A": [0.6, 0.6]}).to_csv(
        tmp_path / "buoy.csv", index=False)
    pd.DataFrame({"name": ["buoy_A"], "variable": ["hs"], "point": ["A"]}).to_csv(tmp_path / "st.csv", index=False)
    obs = {"file": "buoy.csv", "stations": "st.csv"}
    cfg = swan.load_config(project.file, {
        "variants": {}, "executable": str(_fake_swan(tmp_path)), "observations": obs,
        "states": {"file": "ts.csv", "id": None, "time": "date"},
        "outputs": {"maps": {}, "point_quantities": ["XP", "YP", "HSIGN"]}})
    swan.prepare(cfg, verbose=False)
    swan.run(cfg, verbose=False)
    status = dict(swan.postprocess(cfg, verbose=False)[["output", "status"]].to_numpy())
    assert status["observations/observations.xlsx"].startswith("written")
    m = pd.read_excel(cfg.postprocess_dir / "observations" / "observations.xlsx", "metrics").iloc[0]
    assert m["n"] == 2 and m["bias"] == pytest.approx(0.5 - 0.6)              # the fake SWAN gives Hs 0.5 at A
    pd.DataFrame({"time": ["2021-01-10 00:00", "2021-01-10 01:00"], "point": "A", "hs": [0.7, 0.8]}).to_csv(
        tmp_path / "rebuilt.csv", index=False)
    outside = swan.model_series(cfg, {**obs, "model_series": "rebuilt.csv"})
    assert set(outside["variant"]) == {"rebuilt"} and outside["hs"].tolist() == [0.7, 0.8]
    undated = swan.load_config(project.file, {"variants": {}, "observations": obs, "results_dir": "undated"})
    with pytest.raises(ValueError, match="needs states with a date"):
        swan.model_series(undated)


def test_write_tables_leaves_no_half_file(tmp_path):
    """A failed write leaves the previous file (or none), never half a file taken as up to date."""
    from environmentaltools.models.common.tables import write_tables

    bad = pd.DataFrame([[1, 2]], columns=pd.MultiIndex.from_tuples([("a", "x"), ("a", "y")]))
    with pytest.raises(NotImplementedError):
        write_tables(tmp_path / "t.xlsx", {"s": bad})
    assert not (tmp_path / "t.xlsx").exists() and not list(tmp_path.glob(".*tmp*"))


def test_executable_resolution(project, tmp_path, monkeypatch):
    exe = _fake_swan(tmp_path)
    monkeypatch.delenv("SWAN_EXE", raising=False)
    cfg = swan.load_config(project.file, {"executable": [str(tmp_path / "missing"), str(exe)]})
    assert swan.swan_executable(cfg) == exe
    monkeypatch.setenv("SWAN_EXE", str(exe))
    assert swan.swan_executable(swan.load_config(project.file, {"executable": str(tmp_path / "missing")})) == exe
    monkeypatch.delenv("SWAN_EXE")
    with pytest.raises(FileNotFoundError):
        swan.swan_executable(swan.load_config(project.file, {"executable": str(tmp_path / "missing")}))


def test_executable_for_another_system(project, tmp_path, monkeypatch):
    """An executable that the system cannot start (e.g. a Linux build on macOS) fails the case, not the call."""
    monkeypatch.delenv("SWAN_EXE", raising=False)
    exe = tmp_path / "linux_swan"
    exe.write_bytes(b"\x7fELF not for this system")
    exe.chmod(0o755)
    cfg = swan.load_config(project.file, {"executable": str(exe), "variants": {}})
    swan.prepare(cfg, verbose=False)
    log = swan.run(cfg, verbose=False)
    assert list(log["case"]) == ["1"] and not log["ok"].any()            # the first case failed: the batch stops
    assert log["error"].str.contains("could not be started").all()
    assert (cfg.results_dir / "run_log.csv").exists() and not (cfg.results_dir / "1" / "done.json").exists()


def test_boundary_stretches_and_inspect_grids(project, tmp_path):
    """Stretches of water along the grid sides, from a project file still without boundaries."""
    from environmentaltools.models.common import Grid

    g = Grid.regular_grid(0, 0, 0, 100, 100, 6, 5, "g")
    g.depth = np.full(g.shape, 50.0)
    g.depth[:, 0] = [0, 0, 5, 6, 0]                                   # side i = 0: a short shallow stretch
    t = g.boundary_stretches()
    deep = t[t.side == "i = 5"].iloc[0]
    assert deep.segment_ij == [5, 0, 5, 4] and deep.nodes == 5 and deep.depth_mean == 50
    shallow = t[t.side == "i = 0"].iloc[0]
    assert shallow.segment_ij == [0, 2, 0, 3] and shallow.depth_max == 6

    import yaml

    raw = yaml.safe_load(project.file.read_text())
    for grid in raw["grids"].values():
        grid.pop("boundaries", None)
    f = tmp_path / "no_boundaries.yaml"
    f.write_text(yaml.safe_dump(raw))
    table = swan.inspect_grids(f, points=tmp_path / "points.csv", file_name=tmp_path / "grids.png",
                               table_file=tmp_path / "stretches.xlsx")
    assert set(table.grid) == {"outer"} and (tmp_path / "grids.png").exists()      # inner is nested: no boundaries
    assert (tmp_path / "stretches.xlsx").exists()


def test_compass_side():
    """The side SWAN forces with BOUN SIDE: the one whose outward normal is closest to the direction (swanpre2)."""
    g = Grid.regular_grid(0, 0, 0, 100, 100, 5, 3, "g")
    assert [g.compass_side(s) for s in ("N", "E", "S", "W")] == ["j = 2", "i = 4", "j = 0", "i = 0"]
    g = Grid.regular_grid(0, 0, 90, 100, 100, 5, 3, "g")                 # x axis to the North
    assert [g.compass_side(s) for s in ("N", "E", "S", "W")] == ["i = 4", "j = 0", "i = 0", "j = 2"]
    g = Grid.regular_grid(0, 0, 0, 100, 100, 5, 3, "g")
    assert g.compass_side("N", nor=0) == "i = 4"                          # SET NOR=0: North is the x axis


def test_command_inspect(project, tmp_path, capsys):
    """inspect: the grids and their stretches in outputs/1_inspect; with boundaries, also the forced ones."""
    from environmentaltools.models.swan.__main__ import main

    import yaml

    main(["inspect", str(project.file)])
    out = capsys.readouterr().out
    assert "segment_ij" in out and "Boundaries: " in out and "nested in 'outer'" in out
    folder = tmp_path / "outputs" / "1_inspect"
    for name in ("grids.png", "grids_stretches.xlsx", "grids_boundaries.png"):
        assert (folder / name).exists()
    ax = swan.plot_grids(project)
    assert "forced boundary" in ax.get_legend_handles_labels()[1]       # side S and segment_ij drawn

    raw = yaml.safe_load(project.file.read_text())
    raw["grids"]["outer"].pop("boundaries")
    project.file.write_text(yaml.safe_dump(raw))
    for name in ("grids.png", "grids_boundaries.png"):
        (folder / name).unlink()
    main(["inspect", str(project.file)])                                   # no boundaries yet: only the grids
    assert "Boundaries: not drawn" in capsys.readouterr().out
    assert (folder / "grids.png").exists() and not (folder / "grids_boundaries.png").exists()


def test_run_dir_temp(project, tmp_path):
    """run_dir: temp → SWAN runs in the system temporary folder (results in a synced folder), the same folder for
    the project every time, removed when its cases finish; the results are copied to results_dir as usual."""
    import tempfile

    cfg = swan.load_config(project.file, {"variants": {}, "executable": str(_fake_swan(tmp_path)), "run_dir": "temp",
                                          "outputs": {"point_quantities": ["XP", "YP", "HSIGN"]}})
    assert cfg.run_dir.parent == Path(tempfile.gettempdir()) and cfg.run_dir.name.startswith("swan_")
    assert swan.load_config(project.file, {"run_dir": True}).run_dir == cfg.run_dir
    assert swan.load_config(project.file).run_dir == swan.load_config(project.file).results_dir / "_run"
    swan.prepare(cfg, verbose=False)
    swan.run(cfg, verbose=False)
    assert (cfg.results_dir / "1" / "done.json").exists() and not cfg.run_dir.exists()


def test_active_variants(project, tmp_path):
    """Only the active variants are prepared and run, each one in its own folder; switching a variant on or off
    does not change the cases of the others."""
    cfg = swan.load_config(project.file, {"executable": str(_fake_swan(tmp_path)), "active_variants": ["S1"],
                                          "outputs": {"point_quantities": ["XP", "YP", "HSIGN"]}})
    man = swan.prepare(cfg, verbose=False)
    assert list(man["case"]) == ["S1/1", "S1/2"] and not (cfg.cases_dir / "S0").exists()
    swan.run(cfg, verbose=False)
    assert (cfg.results_dir / "S1" / "1" / "done.json").exists()
    assert sorted(swan.read_points(cfg)["case"].unique()) == ["S1/1", "S1/2"]

    cfg = swan.load_config(project.file, {"executable": str(_fake_swan(tmp_path)),
                                          "outputs": {"point_quantities": ["XP", "YP", "HSIGN"]}})   # all variants
    status = swan.prepare(cfg, verbose=False).set_index("case")["status"]
    assert status["S1/1"] == "kept" and status["S0/1"] == "created"
    assert [c for c in swan.run(cfg, variants=["S0"], verbose=False)["case"]] == ["S0/1", "S0/2"]
    # a prepared variant that is no longer active is not run
    cfg = swan.load_config(project.file, {"executable": str(_fake_swan(tmp_path)), "active_variants": ["S1"],
                                          "outputs": {"point_quantities": ["XP", "YP", "HSIGN"]}})
    assert len(swan.run(cfg, force=True, verbose=False)) == 2
    with pytest.raises(ValueError):
        swan.load_config(project.file, {"active_variants": ["nope"]})


def test_template_loads():
    """The project template (four blocks) is a valid project file."""
    cfg = swan.load_config(swan.TEMPLATE)
    assert list(cfg["grids"]) == ["outer", "inner"] and cfg["grids"]["inner"]["nested_in"] == "outer"
    assert cfg["states"]["file"] == "inputs/states.csv" and cfg["extract"]["maps"]["cases"] == ["storm"]


def test_planar_beach(tmp_path):
    xyz = swan.planar_beach(length=1000, width=800, offshore_depth=20, spacing=100, file_name=tmp_path / "b.xyz")
    assert len(xyz) == 11 * 10 and xyz.depth.max() == 20 and xyz.depth.min() < 0       # reaches beyond the coast
    assert np.isclose(xyz.loc[xyz.y == 400, "depth"], 10).all()
    assert np.loadtxt(tmp_path / "b.xyz").shape == (110, 3)


def test_nodes_outside_the_bathymetry(tmp_path, capsys):
    """Nodes outside the bathymetry points take the nearest depth, and prepare and inspect_grids say so."""
    g = Grid.regular_grid(0, 0, 0, 100, 100, 5, 3, "g")
    g.set_depth_from_points([0, 300, 0, 300], [0, 0, 200, 200], [10, 10, 10, 10])   # nodes at x = 400 outside
    assert g.filled_nodes == 3 and np.allclose(g.depth, 10)
    assert "3 of 15 nodes (20.0 %) are outside the bathymetry" in g.bathymetry_warning()
    g.set_depth_from_points([0, 400, 0, 400], [0, 0, 200, 200], [10, 10, 10, 10])
    assert g.filled_nodes == 0 and g.bathymetry_warning() is None

    swan.new_project(tmp_path / "p", verbose=False)
    cfg = swan.load_config(tmp_path / "p" / "swan.yaml")
    swan.prepare(cfg, verbose=False)
    assert "outside the bathymetry" not in capsys.readouterr().out                 # the idealised beach covers its grids
    wider = swan.load_config(tmp_path / "p" / "swan.yaml", {"grids": {"outer": {"regular": {"xp": -2000, "nx": 137}}}})
    swan.prepare(wider, verbose=False)                                             # printed also without verbose
    assert "grid 'outer': 528 of 4521 nodes" in capsys.readouterr().out
    swan.inspect_grids(wider, verbose=False)                                       # the first thing to run on a new coast
    assert "grid 'outer': 528 of 4521 nodes" in capsys.readouterr().out


def test_new_project(tmp_path):
    """new: a project that runs as it comes (checked with SWAN 41.51; here up to prepare)."""
    from environmentaltools.models.swan.__main__ import main

    main(["new", str(tmp_path / "p")])
    f = tmp_path / "p" / "swan.yaml"
    assert f.read_text() == swan.TEMPLATE.read_text()
    assert {x.name for x in (tmp_path / "p" / "inputs").iterdir()} == {"bathymetry.xyz", "states.csv", "points.csv"}
    cfg = swan.load_config(f)
    grids = cfg.grids()
    assert np.nanmax(grids["outer"].depth) == pytest.approx(40) and np.nanmin(grids["inner"].depth) == pytest.approx(0, abs=1e-6)
    man = swan.prepare(cfg, verbose=False)
    assert sorted(man.case) == ["calm", "moderate", "storm"]
    with pytest.raises(SystemExit):                       # an existing project is not replaced
        main(["new", str(tmp_path / "p")])
    (tmp_path / "p" / "inputs" / "states.csv").write_text("id,Hs,Tp,DirM\nmine,1,8,180\n")
    swan.new_project(tmp_path / "p", overwrite=True, verbose=False)
    assert "mine" in (tmp_path / "p" / "inputs" / "states.csv").read_text()   # inputs that exist are kept


def test_maps_on_grid_coordinates(tmp_path):
    """Maps are drawn on the grid coordinates: in UTM the XP/YP of SWAN tables keep only 4 significant digits."""
    import matplotlib
    import yaml

    matplotlib.use("Agg")
    x0, y0 = 550000.0, 4060000.0
    xs, ys = np.meshgrid(np.linspace(x0 - 500, x0 + 3500, 20), np.linspace(y0 - 500, y0 + 3500, 20))
    np.savetxt(tmp_path / "bathy.xyz", np.column_stack([xs.ravel(), ys.ravel(), 20 + 0 * xs.ravel()]))
    pd.DataFrame({"id": [1], "Hs": [1.0], "Tp": [8.0], "DirM": [180.0]}).to_csv(tmp_path / "states.csv", index=False)
    f = tmp_path / "swan.yaml"
    f.write_text(yaml.safe_dump({
        "grids": {"g": {"regular": {"xp": x0, "yp": y0, "alp": 0, "dx": 50, "dy": 50, "nx": 61, "ny": 41},
                        "bathymetry": {"file": "bathy.xyz"}, "boundaries": [{"side": "S"}]}},
        "outputs": {"maps": {"g": {"quantities": ["XP", "YP", "HSIGN", "DIR"]}}},
        "states": {"file": "states.csv", "id": "id"}}))
    cfg = swan.load_config(f)
    g = cfg.grids()["g"]
    (cfg.results_dir / "1").mkdir(parents=True)
    rows = [f"{float(f'{x:.4g}'):.4E} {float(f'{y:.4g}'):.4E} {1 + (y - y0) / 2000:.3f} 180.0"   # as SWAN writes them
            for x, y in zip(g.x.ravel(), g.y.ravel())]
    (cfg.results_dir / "1" / "map_g.tab").write_text("\n".join(rows) + "\n")
    m = swan.read_map(cfg, "1", "g")
    assert np.unique(m.y).size < 10                                     # 41 rows of nodes, a few distinct YP
    ax = swan.plot_map(cfg, "1", "g")
    assert ax.get_ylim() == (y0, y0 + 2000) and ax.get_xlim() == (x0, x0 + 3000)
    from matplotlib.quiver import Quiver

    arrows = next(c for c in ax.collections if isinstance(c, Quiver))
    assert np.unique(arrows.get_offsets()[:, 1]).size > 10            # arrows on the grid rows, not on a few YP
    ax.figure.canvas.draw()
    labels = [t.get_text() for t in ax.get_xticklabels() if t.get_text()]
    assert len(labels) == len(set(labels)) and "550.5" in labels       # km with decimals, none repeated
    assert ax.figure.axes[-1].get_ylabel() == "Hs (m)"                   # colour bar with units
    fig = swan.plot_case_maps(cfg, "1")
    ticks = fig.axes[-1].get_yticks()
    assert np.allclose(ticks * 10, np.round(ticks * 10))                 # round levels (0.1 m), not 3.766…


@pytest.mark.skipif(__import__("platform").system() == "Windows", reason="fake executable is a shell script")
def test_maps_of_a_state_in_every_variant(project, tmp_path):
    """extract: maps: cases: a state without variant stands for that state in every active variant."""
    cfg = swan.load_config(project.file, {
        "executable": str(_fake_swan_with_maps(tmp_path)),
        "outputs": {"point_quantities": ["XP", "YP", "HSIGN"], "maps": {"inner": {"quantities": ["XP", "YP", "HSIGN"]}}},
        "extract": {"maps": {"cases": ["1", "S0/2", "9"]}}})
    assert sorted(swan.map_cases(cfg)) == ["S0/1", "S0/2", "S0/9", "S1/1", "S1/9"]
    swan.prepare(cfg, verbose=False)
    swan.run(cfg, cases=["S1/1", "S0/1", "S0/2"], verbose=False)
    status = dict(swan.postprocess(cfg, verbose=False)[["output", "status"]].to_numpy())
    assert [status[f"extract/maps/{c}.png"] for c in ["S1/1", "S0/1", "S0/2"]] == ["written"] * 3
    assert status["extract/maps/S1/9.png"] == status["extract/maps/S0/9.png"] == "no result"
    assert (cfg.postprocess_dir / "extract" / "maps" / "S0" / "1.png").exists()
    single = swan.load_config(project.file, {"variants": {}, "extract": {"maps": {"cases": ["1"]}}})
    assert swan.map_cases(single) == ["1"]                                # without variants, as before
