from pathlib import Path
import pytest
from jurassic_web.parsers import read_table, chart, summary


def test_radiance_table(tmp_path):
    path=tmp_path/'rad.tab'
    path.write_text(''.join(f'# ${i} = Example column {i}\n' for i in range(1,13))+'0 700 0 0 0 0 -8 0 0 0 251 0.5\n')
    table, headers=read_table(path)
    assert table.shape==(1,12)
    assert len(headers)==12
    info=summary(path,['667.7820'])
    assert info['rows']==1
    rad=chart(path,'nadir',['667.7820'])
    assert rad['traces'][0]['y']==[251.0]
    trans=chart(path,'nadir',['667.7820'],'transmittance')
    assert trans['traces'][0]['y']==[0.5]


def test_bad_radiance_rejected(tmp_path):
    path=tmp_path/'rad.tab'
    path.write_text('0 0 nan\n')
    with pytest.raises(ValueError): read_table(path)


def test_limb_radiance_and_transmittance_use_vertical_altitude(tmp_path):
    path = tmp_path / 'rad.tab'
    # Standard 10 geometry columns followed by one radiance and transmittance.
    path.write_text('0 700 0 0 0 0 27 3 0 0 251 0.50\n'
                    '0 700 0 0 0 0 28 8 0 0 260 0.75\n')
    radiance = chart(path, 'limb', ['792.0000'])
    assert radiance['xlabel'] == 'Radiance / brightness temperature'
    assert radiance['ylabel'] == 'Tangent altitude (km)'
    assert radiance['traces'][0]['x'] == [251.0, 260.0]
    assert radiance['traces'][0]['y'] == [3.0, 8.0]
    transmittance = chart(path, 'limb', ['792.0000'], 'transmittance')
    assert transmittance['xlabel'] == 'Transmittance (–)'
    assert transmittance['traces'][0]['x'] == [0.5, 0.75]
    assert transmittance['traces'][0]['y'] == [3.0, 8.0]


def test_nadir_keeps_horizontal_latitude(tmp_path):
    path = tmp_path / 'rad.tab'
    path.write_text('0 700 0 0 0 0 -8 3 0 0 251 0.50\n')
    result = chart(path, 'nadir', ['792.0000'])
    assert result['xlabel'] == 'View-point latitude (°)'
    assert result['x'] == [-8.0]
    assert result['traces'][0]['y'] == [251.0]
    assert 'x' not in result['traces'][0]
