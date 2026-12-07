"""EGA/CGA controls must exactly match original JURASSIC's FORMOD switch."""
import time
from pathlib import Path
import pytest
from jurassic_web.catalog import datasets
from jurassic_web.configuration import normalize, make_control, import_form


def params(**overrides):
    data = {"geometry": "nadir", "dataset": "airs", "gases": ["CO2"],
            "channels": ["667.7820"], "output": "bbt", "rayds": 10,
            "raydz": 0.1, "refrac": True, "kernel": False}
    data.update(overrides)
    return data


def test_ega_is_default_and_control_includes_it(app):
    ds = datasets(app)["airs"]
    config = make_control(app.config["JURASSIC_ROOT"], normalize(params(), ds), ds)
    assert config.count("FORMOD = ") == 1
    assert "FORMOD = 1" in config
    assert "RAYDS = 10" in config and "RAYDZ = 0.1" in config
    assert "REFRAC = 1" in config


@pytest.mark.parametrize("mode", [0, 1, "0", "1"])
def test_modes_in_real_preview_route(client, app, headers, mode):
    response = client.post("/api/config/preview", json=params(formod=mode), headers=headers)
    assert response.status_code == 200, response.json
    ctl = response.json["text"]
    assert ctl.count("FORMOD = ") == 1
    assert f"FORMOD = {int(mode)}" in ctl
    assert "RAYDS = 10" in ctl and "RAYDZ = 0.1" in ctl


@pytest.mark.parametrize("invalid", [2, "2", -1, "external", True, False, 1.0, None, {}, []])
def test_unsupported_modes_rejected_by_backend(client, headers, invalid):
    result = client.post("/api/config/preview", json=params(formod=invalid), headers=headers)
    assert result.status_code == 400, result.json
    assert "FORMOD" in result.json["error"]


def test_import_only_modes_zero_and_one():
    valid = import_form("FORMOD = 0\nNG = 1\nEMITTER[0] = CO2\nND = 1\nNU[0] = 667.7820\n")
    assert valid["formod"] == "0"
    with pytest.raises(ValueError, match="Only EGA"):
        import_form("FORMOD = 2\nNG = 1\nEMITTER[0] = CO2\n")
    other = import_form("NG = 1\nEMITTER[0] = CO2\nRFMBIN = /tmp/malicious\n")
    assert "rfmbin" not in other


def test_single_directive_overwrites_original_example(app):
    example = Path(app.config["JURASSIC_ROOT"]) / "projects/examples/nadir/nadir.ctl"
    example.write_text(example.read_text() + "FORMOD = 2\n")
    ds = datasets(app)["airs"]
    cfg = make_control(app.config["JURASSIC_ROOT"], normalize(params(formod=0), ds), ds)
    assert cfg.count("FORMOD = ") == 1
    assert "FORMOD = 0" in cfg and "FORMOD = 2" not in cfg


def test_formod_setting_is_saved_in_a_real_run(client, app, headers):
    result = client.post('/api/runs', json=params(formod=0), headers=headers)
    assert result.status_code == 202, result.json
    uid = result.json['id']
    info = None
    for _ in range(100):
        info = client.get('/api/runs/' + uid).json
        if info['status'] in ('completed', 'failed'):
            break
        time.sleep(0.1)
    assert info['status'] == 'completed', info
    run_dir = Path(app.config['INSTANCE_DIR']) / 'runs' / uid
    assert 'FORMOD = 0' in (run_dir / 'config.ctl').read_text()
    assert info['parameters']['formod'] == 0
