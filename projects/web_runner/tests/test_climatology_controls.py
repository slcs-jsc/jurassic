"""JuMACS files are selected by model ID, never by uploaded paths."""
import io
import time
from pathlib import Path
import pytest
from jurassic_web.catalog import datasets
from jurassic_web.configuration import JUMACS_FILES, import_form, make_control, normalize


def spec(**patch):
    return {"geometry":"nadir","dataset":"airs","gases":["CO2"],
            "channels":["667.7820"],"output":"bbt","rayds":10,
            "raydz":0.1,"refrac":True,"kernel":False, **patch}


def test_builtin_default_retained(app):
    ds=datasets(app)["airs"]
    p=normalize(spec(),ds)
    ctl=make_control(app.config["JURASSIC_ROOT"],p,ds)
    assert p["climatology"]=="built_in"
    assert ctl.count("CLIM_FILE = ")==1
    assert "CLIM_FILE = -" in ctl
    assert "CLIM_Z0 = 0" in ctl and "CLIM_Z1 = 90" in ctl


@pytest.mark.parametrize("model", ["emac","geosccm","waccmx"])
def test_jumacs_select_and_preview(app,client,headers,model):
    root=Path(app.config["JURASSIC_ROOT"])
    (root/"data").mkdir(exist_ok=True)
    filename=root/"data"/JUMACS_FILES[model]
    filename.write_bytes(b"nonempty test fixture; real model validates NetCDF")
    p=client.post("/api/config/preview",json=spec(climatology=model,
        clim_params={"CLIM_Z0":3,"CLIM_Z1":80,"CLIM_DZ":2,
                     "CLIM_LAT":45,"CLIM_ZSURF":1}),headers=headers)
    assert p.status_code==200,p.get_json()
    ctl=p.json["text"]
    assert f"CLIM_FILE = {filename}" in ctl
    for s in ("CLIM_Z0 = 3", "CLIM_Z1 = 80", "CLIM_DZ = 2",
              "CLIM_LAT = 45", "CLIM_ZSURF = 1"):
        assert s in ctl
    assert ctl.count("CLIM_FILE = ")==1


def test_missing_climate_file_rejected(client,headers):
    p=client.post('/api/config/preview',json=spec(climatology='waccmx'),headers=headers)
    assert p.status_code==400 and 'not found' in p.json['error'].lower()


@pytest.mark.parametrize('bad',[
    {'climatology':'/tmp/not_allowed.nc'},
    {'climatology':'emac','clim_params':{'CLIM_FILE':'/tmp/hijack.nc'}},
    {'clim_params':{'CLIM_DZ':0}},
    {'clim_params':{'CLIM_LAT':93}},
    {'clim_params':{'CLIM_Z0':90,'CLIM_Z1':40}},
    {'clim_params':{'CLIM_Z0':0,'CLIM_Z1':120,'CLIM_DZ':0.1}},
    {'clim_params':{'CLIM_ZSURF':2}},
])
def test_bad_climate_grid_or_source_rejected(app,bad):
    if bad.get('climatology')=='emac':
        d=Path(app.config['JURASSIC_ROOT'])/'data'; d.mkdir(exist_ok=True)
        (d/JUMACS_FILES['emac']).write_bytes(b'test')
    with pytest.raises(ValueError):
        normalize(spec(**bad),datasets(app)['airs'],app.config['JURASSIC_ROOT'])


def test_clim_import_allows_grid_not_raw_paths():
    v=import_form('NG = 1\nEMITTER[0] = CO2\nND = 1\nNU[0] = 667.7820\nCLIM_FILE = /etc/passwd\nCLIM_LAT = 45\nCLIM_ZSURF = 1\n')
    assert v['clim_params']=={'CLIM_LAT':'45','CLIM_ZSURF':'1'}
    assert 'climatology' not in v


def test_server_refuses_upload_with_jumacs(client,headers,app):
    root=Path(app.config['JURASSIC_ROOT'])
    (root/'data').mkdir(exist_ok=True)
    (root/'data'/JUMACS_FILES['emac']).write_bytes(b'test')
    r=client.post('/api/runs',data={'payload':__import__('json').dumps(spec(climatology='emac')),
        'atmosphere':(io.BytesIO(b'# $1 = time\n0 0 0\n'),'test.tab')},headers=headers)
    assert r.status_code==400 and 'not both' in r.json['error']


def test_selected_climatology_reaches_runner(client,headers,app):
    root=Path(app.config['JURASSIC_ROOT'])
    (root/'data').mkdir(exist_ok=True)
    path=root/'data'/JUMACS_FILES['geosccm']; path.write_bytes(b'test fixture')
    res=client.post('/api/runs',json=spec(climatology='geosccm'),headers=headers)
    assert res.status_code==202,res.json
    uid=res.json['id']; result=None
    for _ in range(60):
        result=client.get('/api/runs/'+uid).json
        if result['status'] in ('completed','failed'): break
        time.sleep(0.1)
    assert result['status']=='completed',result
    config=Path(app.config['INSTANCE_DIR'])/'runs'/uid/'config.ctl'
    assert f'CLIM_FILE = {path}' in config.read_text()
    assert (config.parent/'logs'/'climatology.log').exists()
