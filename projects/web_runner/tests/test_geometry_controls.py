"""Geometry tools: defaults from nadir.c, limb.c, zenith.c."""
import pytest
from jurassic_web.catalog import datasets
from jurassic_web.configuration import GEOMETRY_DEFAULTS, import_form, make_control, normalize


def params(geometry, **changes):
    return {"geometry": geometry, "gases": ["CO2"], "channels": ["667.7820"],
            "output": "bbt", "rayds": 10, "raydz": 0.1, "refrac": True,
            "kernel": False, **changes}


def test_geometry_defaults_follow_original_c_tools(app):
    ds = datasets(app)["airs"]
    for g, expected in (("nadir",90),("limb",66),("zenith",61)):
        values = normalize(params(g), ds)
        assert values["geometry_params"] == {k:float(v) for k,v in GEOMETRY_DEFAULTS[g].items()}
        # In a new control file the UI writes exactly one assignment per key.
        # Fake test fixture ships only the nadir example file.
        if g == "nadir":
            ctl = make_control(app.config["JURASSIC_ROOT"],values,ds)
            assert ctl.count("LAT0 = ") == 1
            assert "LAT0 = -8.01" in ctl
            assert "OBSZ = 700" in ctl


def test_custom_geometry_control_file(app):
    ds = datasets(app)["airs"]
    x = normalize(params("nadir",geometry_params={"LAT0":-4,"LAT1":4,"DLAT":2,"OBSZ":800,"T0":10,"T1":20,"DT":10}),ds)
    ctl = make_control(app.config["JURASSIC_ROOT"],x,ds)
    for line in ("LAT0 = -4", "LAT1 = 4", "DLAT = 2", "OBSZ = 800", "T0 = 10", "T1 = 20", "DT = 10"):
        assert line in ctl


def test_geometry_rejects_bad_scans_before_executing(app):
    ds = datasets(app)["airs"]
    bad = [
        ("nadir", {"LAT0":8,"LAT1":-8}),
        ("nadir", {"DLAT":0}),
        ("nadir", {"LAT0":-90,"LAT1":90,"DLAT":0.01}),
        ("nadir", {"T0":0,"T1":1000,"DT":1}),
        ("nadir", {"Z0":4}),
        ("limb", {"OBSZ":10,"Z1":12}),
        ("zenith", {"OBSZ":800,"VPZ":700}),
        ("zenith", {"DTHETA":"nan"}),
    ]
    for geom, controls in bad:
        with pytest.raises(ValueError):
            normalize(params(geom,geometry_params=controls),ds)


def test_safe_ctl_import_geometry_values():
    imported = import_form("NG = 1\nEMITTER[0] = CO2\nND = 1\nNU[0] = 667.7820\nLAT0 = -6\nLAT1 = 6\nDLAT = 1\nTBLBASE = /tmp/not-imported\n")
    assert imported["geometry_params"] == {"LAT0": "-6", "LAT1": "6", "DLAT": "1"}
    assert "tblbase" not in imported


def test_preview_geometry_validation(client, headers):
    base=params("nadir",geometry_params={"LAT0":0,"LAT1":1,"DLAT":1})
    base["dataset"] = "airs"
    r=client.post("/api/config/preview",json=base,headers=headers)
    assert r.status_code == 200 and "LAT0 = 0" in r.json["text"]
    base["geometry_params"]={"LAT0":0,"LAT1":90,"DLAT":0.01}
    r=client.post("/api/config/preview",json=base,headers=headers)
    assert r.status_code == 400
    assert "500" in r.json["error"]
