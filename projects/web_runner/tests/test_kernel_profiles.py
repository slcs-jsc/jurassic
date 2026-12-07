"""Jacobian vertical profiles, selectors and route validation."""
from pathlib import Path
import pytest
from jurassic_web.parsers import kernel_choices, kernel_profile
from jurassic_web.plotting import render_kernel


def _sample(tmp_path):
    path = tmp_path / 'kernel.tab'
    path.write_text("""# index channel time viewz lon lat state_idx quantity time alt lon lat Jacobian
0 792.0000 0 3 0 0 0 PRESSURE 0 0 0 0 -1e-8
0 792.0000 0 3 0 0 1 PRESSURE 0 1 0 0 -2e-8
0 792.0000 0 3 0 0 2 TEMPERATURE 0 2 0 0 0.0001
0 792.0000 0 3 0 0 0 HNO4 0 1 0 0 -10000
0 792.0000 0 3 0 0 0 EXTINCT_WINDOW_0 0 1 0 0 -0.15
1 792.0000 0 3 0 0 0 PRESSURE 0 1 0 0 -3e-8
2 793.0000 0 3 0 0 0 PRESSURE 0 1 0 0 -4e-8
""")
    return path


def test_kernel_selection_and_altitude_axes(tmp_path):
    path=_sample(tmp_path)
    choices=kernel_choices(path)
    assert choices['channels']==['792.0000','793.0000']
    assert choices['quantities'][:2]==['TEMPERATURE','PRESSURE']
    assert choices['observations']['792.0000']==[0,1]
    info=kernel_profile(path, 'PRESSURE', '792.0000', 0)
    assert info['traces'][0]['x']==[-1e-8, -2e-8]
    assert info['traces'][0]['y']==[0.0,1.0]
    assert info['ylabel']=='Atmospheric altitude (km)'
    assert 'hPa' in info['xlabel']
    assert kernel_profile(path,'HNO4','792.0000',0)['traces'][0]['x']==[-10000]
    assert kernel_profile(path,'EXTINCT_WINDOW_0','792.0000',0)['traces'][0]['x']==[-0.15]
    with pytest.raises(ValueError): kernel_profile(path,'BAD','792.0000',0)
    with pytest.raises(ValueError): kernel_profile(path,'PRESSURE','792.0000',99)
    with pytest.raises(ValueError): kernel_profile(path,'PRESSURE','xxx',0)


def test_kernel_export_uses_vertical_line(tmp_path, monkeypatch):
    from jurassic_web import plotting
    path=_sample(tmp_path)
    seen={}
    def capture(fig, output):
        ax=fig.axes[0]
        seen['x']=list(ax.lines[0].get_xdata())
        seen['y']=list(ax.lines[0].get_ydata())
        seen['ylabel']=ax.get_ylabel()
        plotting.plt.close(fig)
    monkeypatch.setattr(plotting,'_save',capture)
    render_kernel(path,tmp_path/'image.png',quantity='PRESSURE',channel='792.0000',observation=0)
    assert seen['x']==[-1e-8,-2e-8]
    assert seen['y']==[0.0,1.0]
    assert seen['ylabel']=='Atmospheric altitude (km)'


def test_kernel_options_and_png_routes(client, headers):
    import time
    spec={'geometry':'nadir','dataset':'airs','gases':['CO2'], 'channels':['667.7820'],
          'output':'radiance','rayds':10,'raydz':0.1,'refrac':True,'kernel':True}
    response=client.post('/api/runs',json=spec,headers=headers)
    assert response.status_code==202,response.json
    uid=response.json['id']
    for _ in range(120):
        run=client.get('/api/runs/'+uid).json
        if run['status'] in ('completed','failed'):
            assert run['status']=='completed',run
            break
        time.sleep(0.1)
    else: raise AssertionError('Run did not complete')
    options=client.get(f'/api/runs/{uid}/kernel/options')
    assert options.status_code==200
    assert options.json['quantities']==['TEMPERATURE']
    assert options.json['channels']==['667.7820']
    response=client.get(f'/api/runs/{uid}/kernel?quantity=TEMPERATURE&channel=667.7820&observation=0')
    assert response.status_code==200,response.json
    assert response.json['traces'][0]['y']==[0.0]
    img=client.get(f'/api/runs/{uid}/plot/kernels.png?quantity=TEMPERATURE&channel=667.7820&observation=0')
    assert img.status_code==200,img.json if img.is_json else ''
    assert img.data.startswith(b'\x89PNG')
    assert client.get(f'/api/runs/{uid}/kernel?quantity=WRONG').status_code==422
    assert client.get(f'/api/runs/{uid}/plot/kernels.png?observation=999999').status_code==422
