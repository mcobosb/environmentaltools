"""Tests of download.copernicus without network: copernicusmarine and cdsapi are replaced by fakes."""

import sys
import types
import zipfile

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from environmentaltools.download import copernicus as cop


@pytest.fixture
def fake_marine(monkeypatch):
    """A copernicusmarine module that records the calls and writes small files."""
    calls = []

    def subset(**kw):
        calls.append(("subset", kw))
        (kw["output_directory"] / kw["output_filename"]).write_text("data")

    def get(**kw):
        if kw.get("skip_existing") and kw.get("no_directories"):
            raise ValueError("skip_existing and no_directories are mutually exclusive")
        calls.append(("get", kw))
        name = "IR_TS_MO_6100198.nc"
        if not kw.get("dry_run"):
            (kw["output_directory"] / name).write_text("data")
        return types.SimpleNamespace(files=[types.SimpleNamespace(filename=f"history/MO/{name}")])

    monkeypatch.setitem(sys.modules, "copernicusmarine", types.SimpleNamespace(subset=subset, get=get))
    return calls


@pytest.fixture
def fake_cds(monkeypatch):
    """A cdsapi module whose client writes a zip with two files."""
    calls = []

    class Client:
        def retrieve(self, dataset, request, target):
            calls.append((dataset, request))
            with zipfile.ZipFile(target, "w") as z:
                z.writestr("a.nc", "a")
                z.writestr("b.nc", "b")

    monkeypatch.setitem(sys.modules, "cdsapi", types.SimpleNamespace(Client=Client))
    return calls


def test_marine_point_takes_the_nearest(tmp_path, fake_marine):
    out = cop.marine("ds", tmp_path / "sub" / "rea.nc", variables=["VHM0"], lon=-2.475, lat=36.543,
                     start="1998-01-01", end="1998-12-31")
    assert out.read_text() == "data" and not list(out.parent.glob("*.partial*"))
    kw = fake_marine[0][1]
    assert kw["coordinates_selection_method"] == "nearest"
    assert kw["minimum_longitude"] == kw["maximum_longitude"] == -2.475
    assert kw["netcdf_compression_level"] == 1


def test_marine_box_and_skip(tmp_path, fake_marine):
    out = tmp_path / "box.nc"
    cop.marine("ds", out, lon=(-1.5, -4.0), lat=(36.3, 37.0))
    kw = fake_marine[0][1]
    assert (kw["minimum_longitude"], kw["maximum_longitude"]) == (-4.0, -1.5)
    assert kw["coordinates_selection_method"] == "inside"
    cop.marine("ds", out, lon=(-1.5, -4.0), lat=(36.3, 37.0))
    assert len(fake_marine) == 1                       # already there: not downloaded again
    cop.marine("ds", out, lon=(-1.5, -4.0), lat=(36.3, 37.0), overwrite=True)
    assert len(fake_marine) == 2


def test_marine_bad_coordinate(tmp_path, fake_marine):
    with pytest.raises(ValueError, match="lon must be"):
        cop.marine("ds", tmp_path / "x.nc", lon=(1, 2, 3))


def test_marine_files(tmp_path, fake_marine):
    files = cop.marine_files("ds", tmp_path, part="history", filter="*6100198.nc")
    assert files == [tmp_path / "IR_TS_MO_6100198.nc"] and files[0].exists()
    assert [c[1].get("dry_run", False) for c in fake_marine] == [True, False]
    cop.marine_files("ds", tmp_path, part="history", filter="*6100198.nc")
    assert len(fake_marine) == 3                       # already there: only listed, not downloaded again


def test_cds_split_and_unzip(tmp_path, fake_cds):
    request = {"variable": ["significant_wave_height"], "year": ["1990", "1991"]}
    files = cop.cds("sis-ocean-wave-timeseries", request, tmp_path / "hist_{year}.zip", split="year")
    assert [c[1]["year"] for c in fake_cds] == [["1990"], ["1991"]]
    assert sorted(f.relative_to(tmp_path).as_posix() for f in files) == [
        "hist_1990/a.nc", "hist_1990/b.nc", "hist_1991/a.nc", "hist_1991/b.nc"]
    assert not list(tmp_path.glob("*.zip"))
    cop.cds("sis-ocean-wave-timeseries", request, tmp_path / "hist_{year}.zip", split="year")
    assert len(fake_cds) == 2                          # already there: not downloaded again


def test_cds_split_needs_pattern(tmp_path, fake_cds):
    with pytest.raises(ValueError, match="must contain"):
        cop.cds("x", {"year": ["1990"]}, tmp_path / "a.zip", split="year")


def test_read_insitu_keeps_good_data(tmp_path):
    time = pd.date_range("2000-01-01", periods=4, freq="h")
    hs = np.array([[1.0, np.nan], [2.0, np.nan], [3.0, np.nan], [np.nan, np.nan]])
    ds = xr.Dataset(
        {"VHM0": (("TIME", "DEPTH"), hs, {"units": "m", "long_name": "Hm0"}),
         "VHM0_QC": (("TIME", "DEPTH"), np.array([[1, 9], [4, 9], [2, 9], [9, 9]], dtype="int8")),
         "TIME_QC": ("TIME", np.array([1, 1, 1, 1], dtype="int8")),
         "POSITION_QC": ("TIME", np.array([1, 1, 1, 1], dtype="int8")),
         "LONGITUDE": ("LATITUDE", [-2.475]), "DEPH": (("TIME", "DEPTH"), np.zeros((4, 2)))},
        coords={"TIME": time, "LATITUDE": [36.543]}, attrs={"platform_code": "6100198"})
    f = tmp_path / "buoy.nc"
    ds.to_netcdf(f)
    out = cop.read_insitu(f)
    assert list(out.columns) == ["VHM0"]
    assert out["VHM0"].tolist() == [1.0, 3.0]          # flag 4 (bad) and the empty instant are left out
    assert out.attrs["platform"] == "6100198" and out.attrs["units"]["VHM0"] == "m"
    with pytest.raises(KeyError, match="VTPK"):
        cop.read_insitu(f, ["VTPK"])
    ds["POSITION_QC"][2] = 4                           # buoy off its mooring at the third instant
    ds.to_netcdf(tmp_path / "moved.nc")
    assert cop.read_insitu(tmp_path / "moved.nc")["VHM0"].tolist() == [1.0]
    assert cop.read_insitu(tmp_path / "moved.nc", check_position=False)["VHM0"].tolist() == [1.0, 3.0]
    ds["POSITION_QC"][:] = 9                           # buoy that reports no position: everything is kept
    ds.to_netcdf(tmp_path / "nopos.nc")
    assert cop.read_insitu(tmp_path / "nopos.nc")["VHM0"].tolist() == [1.0, 3.0]


def test_old_entry_points_warn(tmp_path, fake_marine, fake_cds):
    from environmentaltools.download import (ProjectionDataConfig, ProjectionDownloader,
                                             descargar_copernicus)
    with pytest.warns(DeprecationWarning, match="copernicus.marine"):
        out = descargar_copernicus("ds", None, ["VHM0"], {"lon_min": -3, "lon_max": -2, "lat_min": 36,
                                                          "lat_max": 37}, {"inicio": "2020-01-01", "fin": "2020-02-01"},
                                   tmp_path)
    assert out.name == "oleaje_2020-01-01.nc"
    with pytest.warns(DeprecationWarning, match="copernicus.cds"):
        dl = ProjectionDownloader(ProjectionDataConfig({"output_directory": tmp_path, "years": ["1990"]}))
    path = dl.download("hist_1990.zip")
    assert zipfile.is_zipfile(path)                    # the old class leaves the zip as it is


def test_emodnet_bathymetry_tiles(tmp_path, monkeypatch):
    """The box is asked in tiles (one 502 retried) and joined on one regular grid."""
    import rasterio
    from rasterio.io import MemoryFile
    from rasterio.transform import from_origin
    import requests
    from environmentaltools.download import emodnet

    calls = []

    def fake_get(url, params, timeout):
        p = dict((k, v) for k, v in params if k != "subset")
        sub = [v for k, v in params if k == "subset"]
        lat = [float(v) for v in sub[0][4:-1].split(",")]
        lon = [float(v) for v in sub[1][5:-1].split(",")]
        calls.append((lon, lat))
        if len(calls) == 1:
            return types.SimpleNamespace(status_code=502, headers={"content-type": "text/html"}, text="bad gateway")
        step = 0.25
        nx, ny = round((lon[1] - lon[0]) / step), round((lat[1] - lat[0]) / step)
        z = np.full((ny, nx), -10.0, dtype="float32") - lon[0]
        with MemoryFile() as mem:
            with mem.open(driver="GTiff", width=nx, height=ny, count=1, dtype="float32", crs="EPSG:4326",
                          transform=from_origin(lon[0], lat[1], step, step)) as dst:
                dst.write(z, 1)
            content = mem.read()
        return types.SimpleNamespace(status_code=200, headers={"content-type": "image/tiff"}, content=content)

    monkeypatch.setattr(requests, "get", fake_get)
    f = emodnet.bathymetry(tmp_path / "b.nc", lon=(0, 2), lat=(40, 41), tile_deg=1, wait=0)
    ds = xr.open_dataset(f)
    assert dict(ds.sizes) == {"latitude": 4, "longitude": 8}
    assert np.allclose(np.diff(ds["longitude"]), 0.25)
    assert ds["elevation"].sel(longitude=1.125).values.tolist() == [-11.0] * 4     # second tile (lon 1–2)
    assert len(calls) == 3                                                           # 2 tiles + 1 retry
    emodnet.bathymetry(tmp_path / "b.nc", lon=(0, 2), lat=(40, 41))
    assert len(calls) == 3                                                           # already there
