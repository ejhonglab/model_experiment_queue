"""reports/stage_matrices.py on planted templates: no saved run is read."""
import pytest

from reports import stage_matrices as S

M = 'results/apl_effect/matrices/'


def test_parse_stage():
    assert S.parse_stage('stage__E163__C1_fam') == ('E163', 'C1_fam')
    assert S.parse_stage('stage__E136__family') == ('E136', 'family')
    for bad in ('E12_breadth_apl__spikes_k2', 'stage__E999__x', 'stage__E161'):
        with pytest.raises(ValueError):
            S.parse_stage(bad)


def test_button_labels():
    t = '\n'.join([
        '| change | value | APL16 distance matrices |',
        '|---|---|---|',
        f'| the drive at 0.5 | 1 | !button[matrices]({M}stage__E161__D1.png) |',
        f'| two exponents | 2 | !button[exponent 1]({M}stage__E161__T1.png) !button[exponent 2]({M}stage__E161__T2.png) |',
        '',
        '| reading | the flies | the best family |',
        '|---|---|---|',
        f'| APL16 distance matrices | !button[KC data]({M}data.png) | !button[matrices]({M}stage__E136__family.png) |',
    ])
    lab = S.button_labels(t)
    assert lab['stage__E161__D1'] == 'the drive at 0.5'
    assert lab['stage__E161__T1'] == 'two exponents: exponent 1'
    assert lab['stage__E136__family'] == 'the best family'
    assert lab['data'] == 'the flies: KC data'
