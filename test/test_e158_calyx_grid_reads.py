"""Tests of experiments/E158_calyx_grid_reads.py (E158's runner: the grid's reads, each panel's own glomeruli and the
chosen cells on model flies): the cells and their run order as the entry gives them (disco's data), a lane's read list
(each cell whole, `--range`, `--cells`, `--reverse`), the tags, resume (a read whose row is in any lane's table is
skipped, a claimed one left to its lane), step 4's interface (`run_location`, `read_held`), the identity's comparison on
planted runs (exact, a changed count, a missing stage matrix) and its gate, and the open readings' refusal. No model is
built or run."""
import json
import types

import numpy as np
import pandas as pd
import pytest

from experiments import E136_stage_population_fit as F
from experiments import E147_reads as E147R
from experiments import E158_calyx_grid_reads as G
from experiments import E158_calyx_released_panels as M
from kcq import stage_readings as R

from test_e136_stage_population_fit import _out_and_built

P = dict(fixed_thr=40.0, wAPLKC_scale=0.2, wKCAPL_scale=1e-4, wAPLPN_scale=0.4, wPNAPL_scale=1e-3, wKCKC_scale=26.0)
RISE = 3.24


@pytest.fixture
def planted(monkeypatch, tmp_path):
    """disco's folders under tmp_path, the host 'viki', E135's mode, and E136's `read_at` replaced by a planted read
    that saves a planted run and appends its row as `read_at` does (recording its calls)."""
    from experiments import E134_population_baseline as B
    res, loc, arc = tmp_path / 'res', tmp_path / 'loc', tmp_path / 'arc'
    for mod in (G, E147R, B, F):
        monkeypatch.setattr(mod, '_host', lambda: 'viki')
    monkeypatch.setitem(M.DIRS, 'results', res)
    monkeypatch.setitem(M.DIRS, 'local', loc)
    monkeypatch.setitem(M.DIRS, 'archive', arc)
    monkeypatch.setattr(F, 'require_e135', lambda: dict(mode='search', rung=None, outcome='e'))
    calls = []

    def read_at(tag, arm, z, wiring, panel, half, lane, root, dirs, reclaim=False, done=None, extra=None,
                label='E136', script=''):
        assert B.claim(tag, lane, reclaim, root=root)
        calls.append(dict(tag=tag, arm=arm, z=dict(z), wiring=wiring, panel=panel, lane=lane, dirs=list(dirs),
                          extra=dict(extra or {})))
        out, built = _out_and_built()
        R.save_step3_run(tag, out, built.meta, built.orn, dict(model='C2', wiring=wiring, panel=panel, tag=tag,
                                                               params=P, params_off=P), dirs)
        row = dict(tag=tag, arm=arm, panel=panel, wiring=wiring, **(extra or {}), rate_on=0.0915, rate_off=0.2,
                   frac_on_target=0.0915, frac_off_target=0.2, at_bound_thr=False, at_bound_apl=False, **P)
        F._append_row(root / f'reads_viki_{lane}.csv', row)
        return row
    monkeypatch.setattr(F, 'read_at', read_at)
    monkeypatch.setattr(G, 'require_grid_open', lambda: {})
    return types.SimpleNamespace(res=res, loc=loc, arc=arc, calls=calls)


def test_cells_and_order_as_the_entry_gives_them():
    """16 new cells: the six at 314, then the seven at 31.4 (the family's own additive term), then the three at 1000,
    each part from the highest dose down; the doses E141's x RISE**0.5, x RISE, x RISE**1.5 (so D1.8 and D5.8 are cells
    exactly), APL->bouton x1 and x0.155; the eight saved cells are the entry's."""
    new = G.new_cells()
    assert len(new) == 16 and len({c.name for c in new}) == 16
    assert [c.pn_inhadd for c in new] == [314.0] * 6 + [31.4088] * 7 + [1000.0] * 3
    for part in (new[:6], new[6:13], new[13:]):
        ks = [c.kckc for c in part]
        assert ks == sorted(ks, reverse=True)
    assert {round(c.kckc, 6) for c in new} == {1.0, 1.8, 3.24, 5.832}
    assert {c.aplpn for c in new} == {1.0, 0.155}
    assert all(c.saved is None for c in new)
    grid = {(round(c.pn_inhadd, 4), round(c.kckc, 6), c.aplpn) for c in M.CELLS}
    assert len(grid) == 24 == len(M.CELLS)
    saved = {c.saved for c in M.SAVED_CELLS}
    assert saved == set(G.SAVED_SHORT.values())
    d58 = G.find_cell('D5.8')
    assert d58.kckc == RISE ** 1.5 and d58.aplpn == 0.155 and d58.pn_inhadd == 1000.0
    from experiments import E141_kckc_rise_forms as E141
    assert M.cell_z(d58) == E141.arm_z('D5.8')
    assert M.cell_z(G.find_cell('D1.8')) == E141.arm_z('D1.8')
    from experiments import E139_normalization_ladder as E139
    for short, (s, r) in {'F314': ('F', 314.0), 'B1000': ('B', 1000.0), 'K1000': ('K', 1000.0)}.items():
        assert M.cell_z(G.find_cell(short)) == pytest.approx(E139.point_z(s, r), abs=1e-15)
    fam = G.find_cell('family')
    assert M.cell_z(fam) == dict(aplpn=0.0, kckc=0.0, inhadd=0.0, inhsc=0.0)
    assert F.pn_norm_kws(M.cell_z(fam)) == {}


def test_lane_read_list():
    """512 reads, each cell whole (4 inputs x 8 wirings), in the run order; `--range`, `--cells` and `--reverse`."""
    jobs = G.planned_grid(G.select_cells())
    assert len(jobs) == 512 and len({G.grid_tag(*j) for j in jobs}) == 512
    first = G.new_cells()[0]
    assert all(c is first for c, _, _ in jobs[:32])
    assert [inp for _, inp, _ in jobs[:32:8]] == list(M.INPUTS)
    assert [w for _, _, w in jobs[:8]] == list(M.WIRINGS)
    assert [c.name for c in G.select_cells(rng='13:')] == [c.name for c in G.new_cells()[13:]]
    assert [c.name for c in G.select_cells(rng=':2')] == [c.name for c in G.new_cells()[:2]]
    names = [G.new_cells()[5].name, G.new_cells()[1].name]
    assert [c.name for c in G.select_cells(names)] == names[::-1]
    rev = G.planned_grid(G.select_cells(), reverse=True)
    assert rev[0][0] is G.new_cells()[-1] and [inp for _, inp, _ in rev[:32:8]] == list(M.INPUTS)
    with pytest.raises(ValueError):
        G.select_cells(['D5.8'])
    with pytest.raises(KeyError):
        G.select_cells(['a2_k1_b1'])


def test_tags():
    c = G.new_cells()[0]
    assert G.grid_tag(c, 'megamat', 'P3') == f'{c.name}_megamat_P3'
    assert G.identity_tag(G.find_cell('D5.8'), 'megamat', 'P3') == 'identity_a1000_k5p832_b0p155_megamat_P3'
    with pytest.raises(ValueError):
        G.grid_tag(c, 'kmix', 'P3')
    assert G.own_tag('A1', 'megamat', 'zero', 'P3') == 'own_A1_megamat_zero_P3'


def test_a_read_through_e136_a1_at_the_cells_coordinates(planted):
    c = G.new_cells()[0]
    row = G.read_cell(c, 'validation2', 'M2', 'viki', G.part_root(G.GRID), G.run_dirs(G.GRID))
    (call,) = planted.calls
    assert call['arm'] == 'A1' and call['z'] == M.cell_z(c) and call['panel'] == 'validation2'
    assert call['dirs'] == [planted.loc / 'grid' / 'read', planted.arc / 'grid' / 'read']
    assert call['extra']['cell'] == c.name and call['extra']['step'] == 3
    assert call['extra']['kckc_factor'] == c.kckc and call['extra']['cell_pn_inhadd'] == 314.0
    assert not {'pn_inhadd', 'pn_inhsc'} & set(call['extra'])     # E136's read_at records the model's own
    assert row['tag'] == G.grid_tag(c, 'validation2', 'M2')
    assert (planted.res / 'grid' / 'claims' / row['tag'] / 'claim.json').exists()


def test_resume_skips_done_and_claimed(planted):
    """A lane skips a read whose row is in any lane's table (another host's included) and one claimed by another lane;
    `max_reads` stops it after that many reads of its own."""
    from experiments import E134_population_baseline as B
    c = G.new_cells()[0]
    root = G.part_root(G.GRID)
    done = G.grid_tag(c, 'megamat', 'real')
    pd.DataFrame([dict(tag=done, host='hal')]).to_csv(root / 'reads_hal_hal-2.csv', index=False)
    other = G.grid_tag(c, 'megamat', 'P1')
    assert B.claim(other, 'atlas', False, root=root)
    s = G.part_grid('viki', names=[c.name], max_reads=2)
    assert [x['tag'] for x in planted.calls] == [G.grid_tag(c, 'megamat', w) for w in ('P2', 'M1')]
    assert s['made_here'] == 2 and s['planned'] == 32 and s['done_of_lane'] == 3
    s = G.part_grid('viki', names=[c.name], max_reads=1)
    assert planted.calls[-1]['tag'] == G.grid_tag(c, 'megamat', 'P3')
    assert G.done_tags(G.GRID) >= {done, *[G.grid_tag(c, 'megamat', w) for w in ('P2', 'M1', 'P3')]}


def test_step4_interface(planted):
    c = G.new_cells()[2]
    assert G.run_location(c, 'apl16', 'P4') is None and G.read_held(c, 'apl16', 'P4') is None
    G.read_cell(c, 'apl16', 'P4', 'viki', G.part_root(G.GRID), G.run_dirs(G.GRID))
    tag, dirs = G.run_location(c, 'apl16', 'P4')
    run = R.load_step3_run(tag, dirs=dirs)
    assert run.wiring == 'P4' and run.input_panel == 'apl16'
    assert G.read_held(c, 'apl16', 'P4') is True
    with pytest.raises(ValueError):
        G.run_location(G.find_cell('F1000'), 'apl16', 'P4')


def test_is_held():
    row = dict(rate_on=0.0915, frac_on_target=0.0915, rate_off=0.2, frac_off_target=0.2, at_bound_thr=False,
               at_bound_apl='False')
    assert G.is_held(row)
    assert not G.is_held(dict(row, rate_on=0.0915 * 1.006))
    assert not G.is_held(dict(row, at_bound_apl='True'))
    assert not G.is_held({})


def _saved(tmp_path, tag, out, built, params=P):
    R.save_step3_run(tag, out, built.meta, built.orn, dict(model='C2', wiring='P3', panel='megamat', tag=tag,
                                                           params=params, params_off=params), [tmp_path])
    return R.load_step3_run(tag, dirs=[tmp_path])


def test_identity_compare_on_planted_runs(monkeypatch, tmp_path):
    out, built = _out_and_built()
    ref = _saved(tmp_path, 'ref', out, built)
    monkeypatch.setattr(G, 'saved_run', lambda c, inp, w: ref)
    c = G.find_cell('D5.8')
    _saved(tmp_path, 'same', out, built)
    r = G.identity_compare(c, 'megamat', 'P3', 'same', [tmp_path])
    assert r['exact'] and r['n_frames'] > 0 and r['params_max_rel_diff'] == 0.0
    out2 = {k: dict(v) for k, v in out.items()}
    sc = out2['on']['spike_counts'].copy()
    sc.iloc[0, 0] += 1
    out2['on']['spike_counts'] = sc
    _saved(tmp_path, 'count', out2, built)
    r = G.identity_compare(c, 'megamat', 'P3', 'count', [tmp_path])
    assert not r['exact'] and r['counts']['on/spike_counts'] == 1
    _saved(tmp_path, 'param', out, built, params=dict(P, fixed_thr=40.0 * (1 + 1e-9)))
    assert not G.identity_compare(c, 'megamat', 'P3', 'param', [tmp_path])['exact']
    out3 = {k: dict(v) for k, v in out.items()}
    out3['off'].pop(next(k for k in out3['off'] if k.endswith('_win')))
    _saved(tmp_path, 'missing', out3, built)
    r = G.identity_compare(c, 'megamat', 'P3', 'missing', [tmp_path])
    assert not r['exact'] and r['frames_missing']


def test_identity_gate(planted):
    with pytest.raises(RuntimeError, match='no identity'):
        G.require_identity()
    root = G.part_root(G.IDENTITY)
    (root / 'identity_viki.json').write_text(json.dumps(dict(records={'identity_x': dict(exact=True)})))
    assert G.require_identity()
    (root / 'identity_hal.json').write_text(json.dumps(dict(records={'identity_x': dict(exact=False)})))
    with pytest.raises(RuntimeError, match='failed'):
        G.require_identity()


def test_identity_refuses_what_is_not_a_read_through_a1():
    with pytest.raises(ValueError):
        G.saved_run(G.find_cell('family'), 'megamat', 'P3')
    with pytest.raises(ValueError):
        G.saved_run(G.find_cell('F1000'), 'apl16', 'P3')
    with pytest.raises(ValueError):
        G.saved_run(G.new_cells()[0], 'megamat', 'P3')


def test_open_readings_refuse():
    for k, v in G.READINGS.items():
        if v is None:
            with pytest.raises(RuntimeError, match='open'):
                G.require_reading(k)
