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


def test_readings_as_ruled(monkeypatch):
    """N14 to N17 (notes/E158_rulings.md), and a reading set back to None refuses."""
    assert G.READINGS == dict(own_permutation_form='block_within_panel', own_permutation_seeds=(1,),
                              own_permutation_wirings='all8', own_identity_wirings='P3')
    assert 'claude-fable-5-2' in G.RULED_BY and '12:02' in G.RULED_BY
    for k in G.READINGS:
        assert G.require_reading(k) == G.READINGS[k]
        monkeypatch.setitem(G.READINGS, k, None)
        with pytest.raises(RuntimeError, match='open'):
            G.require_reading(k)


# ---------------------------------------------------------------------------
# steps 2 and 5 on a planted model

GL = ('DM1', 'VA4', 'VL1', 'DL4', 'VM4', 'DA1', 'V', 'VA1d', 'VA1v', 'DA4l')     # a planted wiring's glomeruli
READ = dict(own_permutation_form='block_within_panel', own_permutation_seeds=(1,), own_permutation_wirings='all8',
            own_identity_wirings='P3')


def _planted_model(zero_fills=True):
    """A planted `simulate_with_input`: the spike counts scaled by the input's total over the planted wiring's glomeruli
    (`zero_fills`: a glomerulus outside the input counts as 0, as the model zero-fills it) or by its number of rows
    (a model that does not), and records its calls."""
    calls = []

    def sim(m, wiring, inp, orn, lock134, label=''):
        calls.append((m['setting'], inp, wiring, orn.shape[0]))
        k = float(orn.reindex(list(GL)).fillna(0.0).abs().to_numpy().sum()) if zero_fills else float(orn.shape[0])
        out, built = _out_and_built()
        out = {c: {kk: (v * (1.0 + 1e-3 * k) if kk == 'spike_counts' else v) for kk, v in d.items()}
               for c, d in out.items()}
        built.info = {'model': 'C2'}
        n_on, n_off = E147R.n_responses(out['on']['responses']), E147R.n_responses(out['off']['responses'])
        size = out['on']['responses'].size
        hold = dict(thr_factor=1.0, apl_factor=1.0, at_bound_thr=False, at_bound_apl=False, n_sims=5, history=[],
                    n_on=n_on, n_off=n_off, target_on=n_on, target_off=n_off)
        return dict(out=out, built=built, params=dict(P), params_off=dict(P, wAPLKC_scale=0.0), hold=hold, kws={},
                    targets=(n_off, n_on, n_off / size, n_on / size), p_start=dict(P),
                    pn=dict(pn_inhadd=31.4088, pn_inhsc=368.6631), e135=None)
    sim.calls = calls
    return sim


@pytest.fixture
def planted_inputs(planted, monkeypatch, tmp_path):
    """The planted folders, the readings set (READ), a planted wiring (GL), E134's lock, the model's start and the
    commits planted; `reference_run` the planted model's run at the lab's input (saved under tmp_path/ref)."""
    for k, v in READ.items():
        monkeypatch.setitem(G.READINGS, k, v)
    monkeypatch.setattr(G, 'wiring_glomeruli', lambda w: tuple(sorted(GL)))
    monkeypatch.setattr(R, 'require_lock', lambda: {})
    monkeypatch.setattr(G, 'require_part_open', lambda step0_passed=True: {})
    monkeypatch.setattr(G, 'commits', lambda: dict(queue_commit='q', queue_dirty=False))
    from kcq import harness as H
    monkeypatch.setattr(H, 'model_provenance', lambda orn_deltas=None: {'planted': True})
    monkeypatch.setattr(G, 'model_of', lambda s, inp, w: dict(setting=getattr(s, 'name', s), arm='A1', z={'kckc': 0.1},
                                                                p0=None, start='held_megamat_point'))
    ref_dir = tmp_path / 'ref'
    from experiments import E134_population_baseline as B

    def reference_run(s, inp, w, lab=None):
        tag = f'ref_{getattr(s, "name", s)}_{inp}_{w}'
        if not (ref_dir / f'{tag}_run.json').exists():
            lab = B.panel_input(inp) if lab is None else lab
            sim = _planted_model()(dict(setting=s), w, inp, lab, {})
            R.save_step3_run(tag, sim['out'], sim['built'].meta, sim['built'].orn,
                             dict(model='C2', wiring=w, panel=inp, tag=tag, params=P, params_off=sim['params_off']),
                             [ref_dir])
        return R.load_step3_run(tag, dirs=[ref_dir])
    monkeypatch.setattr(G, 'reference_run', reference_run)
    return planted


def test_own_inputs():
    """The added rows: megamat's VA4 and VL1, validation2's DL4 and VM4, the mixtures' seven further glomeruli that the
    wiring has; the lab input's 36 rows unchanged; at zero all 0; permuted, every row keeps its values, no odor keeps
    its label, and the mixtures' kiwi and control stimuli stay apart."""
    from experiments import E134_population_baseline as B
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(G, 'wiring_glomeruli', lambda w: tuple(sorted(set(GL) - {'V'})))
        for k, v in READ.items():
            mp.setitem(G.READINGS, k, v)
        assert G.own_glomeruli('megamat', 'P3') == ['VA4', 'VL1']
        assert G.own_glomeruli('validation2', 'P3') == ['DL4', 'VM4']
        assert G.own_glomeruli('mixtures', 'P3') == ['DA1', 'VA1d', 'VA1v', 'VL1', 'DA4l']   # V: not in the wiring
        for inp in G.OWN_INPUTS:
            lab = B.panel_input(inp)
            gl = G.own_glomeruli(inp, 'P3')
            meas, zero, perm = (G.own_input(inp, v, 'P3') for v in ('measured', 'zero', 'perm1'))
            for x in (meas, zero, perm):
                assert list(x.index) == list(lab.index) + gl and x.columns.equals(lab.columns)
                pd.testing.assert_frame_equal(x.iloc[:36], lab.astype(float), check_names=False)
            assert (zero.iloc[36:].to_numpy() == 0).all()
            src = G.own_source(inp).loc[gl, list(lab.columns)].to_numpy(dtype=float)
            assert np.array_equal(meas.iloc[36:].to_numpy(), src)
            pm, mm = perm.iloc[36:].to_numpy(), meas.iloc[36:].to_numpy()
            assert all(np.array_equal(np.sort(pm[i]), np.sort(mm[i])) for i in range(len(gl)))
            for j in range(pm.shape[1]):
                assert not np.array_equal(pm[:, j], mm[:, j]) or np.unique(mm[:, j]).size == 1
            if inp == 'mixtures':
                lev = np.asarray(lab.columns.get_level_values(0))
                for b in set(lev):
                    cols = np.flatnonzero(lev == b)
                    assert np.array_equal(np.sort(pm[:, cols], axis=1), np.sort(mm[:, cols], axis=1))
            assert np.array_equal(G.own_input(inp, 'perm1', 'P3').to_numpy(), perm.to_numpy())
            assert not np.array_equal(G.own_input(inp, 'perm2', 'P3').to_numpy(), perm.to_numpy())


def test_own_plan():
    """Step 2's reads: the six zero identities on P3, the 48 measured, the 48 permuted, about 100 (the entry's)."""
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(G, 'wiring_glomeruli', lambda w: tuple(sorted(GL)))
        for k, v in READ.items():
            mp.setitem(G.READINGS, k, v)
        jobs = G.planned_own()
        assert len(jobs) == 102 and len({G.own_tag(*j) for j in jobs}) == 102
        assert [j[2] for j in jobs[:6]] == ['zero'] * 6 and {j[3] for j in jobs[:6]} == {'P3'}
        assert {j[2] for j in jobs[6:54]} == {'measured'} and {j[2] for j in jobs[54:]} == {'perm1'}
        mp.setitem(G.READINGS, 'own_permutation_seeds', (1, 2))
        mp.setitem(G.READINGS, 'own_permutation_wirings', 'T')
        mp.setitem(G.READINGS, 'own_identity_wirings', 'all8')
        assert len(G.planned_own()) == 48 + 48 + 2 * 24


def test_glomeruli_added_at_zero_return_the_saved_run(planted_inputs):
    """The entry's planted test: the rows added at zero return the saved run (a model that zero-fills a glomerulus
    without input), and the measured reads follow; a model that does not fail the identity, which stops that setting's
    and panel's reads (letter (k))."""
    sim = _planted_model()
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(G, 'simulate_with_input', sim)
        s = G.part_own('viki', max_reads=3)
    recs = G._records(G.OWN)
    assert len(recs) == 6 and all(r['exact'] for r in recs.values())
    assert s['made_here'] == 3 and not s['identity_failed']
    assert [c[3] for c in sim.calls[:6]] == [38, 38, 42, 38, 38, 42]   # DA4m: not in the planted wiring
    tab = G.reads_table(G.OWN)
    assert set(tab.variant) == {'zero', 'measured'} and tab.held.all()
    run = R.load_step3_run(G.own_tag('family', 'megamat', 'zero', 'P3'), dirs=G.run_dirs(G.OWN))
    assert run.info['added_glomeruli'] == 'VA4 VL1' and len(run.info['input_glomeruli']) == 38


def test_a_failed_zero_identity_stops_its_reads(planted_inputs):
    sim = _planted_model(zero_fills=False)
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(G, 'simulate_with_input', sim)
        s = G.part_own('viki', max_reads=3)
    recs = G._records(G.OWN)
    assert len(recs) == 6 and not any(r['exact'] for r in recs.values())
    assert s['made_here'] == 0 and len(s['identity_failed']) == 6
    assert set(G.reads_table(G.OWN).variant) == {'zero'}


def test_flies_plan_and_choice(monkeypatch):
    monkeypatch.setattr(G, 'input_flies', lambda inp: [f'f{i}' for i in range(6 if inp == 'validation2' else 9)])
    cells = G.chosen_cells(['D5.8', G.new_cells()[0].name])
    jobs = G.planned_flies(cells)
    assert len(jobs) == 2 * (3 + 4 * (6 + 9 + 9)) and len({G.fly_tag(*j) for j in jobs}) == len(jobs)
    assert [(j[1], j[2], j[3]) for j in jobs[:3]] == [(i, 'zero', 'P3') for i in G.FLY_INPUTS]
    assert {j[3] for j in jobs[3:99]} == set(M.T_WIRINGS)
    for bad in ([], ['D5.8', 'D5.8'], ['D5.8', 'F1000', 'B1000', 'K1000']):
        with pytest.raises(ValueError):
            G.chosen_cells(bad)


def test_flies_wait_on_their_identity(planted_inputs, monkeypatch):
    """A cell's model flies on an input are read once its zero-deviation fly returns its read at the lab's input there;
    a failed identity on one input stops that input's reads only."""
    from experiments import E134_population_baseline as B
    monkeypatch.setattr(G, 'input_flies', lambda inp: ['f0', 'f1'])
    monkeypatch.setattr(G, 'input_checks', lambda inp: {'input': inp})

    def fly_input(fly, inp):
        lab = B.panel_input(inp).astype(float)
        if fly == G.ZERO_FLY and inp != 'megamat':
            return lab
        return lab * (1.0 + 0.01 * (1 + int(fly[1:]) if fly != G.ZERO_FLY else 1))
    monkeypatch.setattr(G, 'fly_input', fly_input)
    sim = _planted_model()
    monkeypatch.setattr(G, 'simulate_with_input', sim)
    c = G.new_cells()[0]
    s = G.part_flies([c.name], 'viki')
    recs = G._records(G.FLIES)
    assert {r['input']: r['exact'] for r in recs.values()} == {'validation2': True, 'megamat': False, 'mixtures': True}
    assert s['identity_failed'] == [(c.name, 'megamat')]
    tab = G.reads_table(G.FLIES)
    reads = tab[tab.fly != G.ZERO_FLY]
    assert len(reads) == 2 * 4 * 2 and set(reads.input) == {'validation2', 'mixtures'}
    assert set(reads.wiring) == set(M.T_WIRINGS) and (reads.cell == c.name).all() and (reads.step == 5).all()


def test_gates_call_step0(monkeypatch):
    """The grid and step 2 refuse until disco's `require_step0()` passes with every identity passed (the entry's
    Priority); step 5 reads step 0's record as disco's later parts do (passed=False); all after disco's lock, its new
    cells checked, and the runner's identity; the archive twin is disco's `archive_dir()`."""
    calls = []
    lock = dict(new_cells=[c.name for c in M.NEW_CELLS])
    monkeypatch.setattr(M, 'require_lock', lambda copy=None, shared=None: calls.append('lock') or lock)
    monkeypatch.setattr(M, 'require_step0', lambda passed=True: calls.append(('step0', passed)) or {})
    monkeypatch.setattr(G, 'require_identity', lambda: calls.append('identity') or {'x': {}})
    monkeypatch.setattr(F, 'require_gate', lambda: calls.append('gate') or {})
    monkeypatch.setattr(F, 'require_e135', lambda: dict(mode='search', rung=None, outcome='e'))
    G.require_grid_open()
    assert calls == ['lock', ('step0', True), 'identity', 'gate']
    calls.clear()
    G.require_part_open(step0_passed=True)
    assert calls == ['lock', ('step0', True), 'identity']
    calls.clear()
    G.require_part_open(step0_passed=False)
    assert calls == ['lock', ('step0', False), 'identity']

    def refuse(passed=True):
        raise RuntimeError('step 0 identities not all passed')
    monkeypatch.setattr(M, 'require_step0', refuse)
    with pytest.raises(RuntimeError, match='step 0'):
        G.require_grid_open()
    monkeypatch.setattr(M, 'require_lock', lambda copy=None, shared=None: dict(new_cells=lock['new_cells'][::-1]))
    with pytest.raises(RuntimeError, match='new cells'):
        G.require_part_open()
    assert G.archive_root() == M.archive_dir()
    assert G.run_dirs(G.GRID)[1] == M.archive_dir() / 'grid' / 'read'


def test_n17_a_wiring_with_other_glomeruli_gets_its_own_identity(monkeypatch):
    """N17: P3's identity, and one more on a wiring whose added glomeruli differ (here M2 without V, on the mixtures)."""
    for k, v in READ.items():
        monkeypatch.setitem(G.READINGS, k, v)
    monkeypatch.setattr(G, 'wiring_glomeruli', lambda w: tuple(sorted(set(GL) - ({'V'} if w == 'M2' else set()))))
    assert G.own_identity_wirings('megamat') == ('P3',) and G.own_identity_wirings('validation2') == ('P3',)
    assert G.own_identity_wirings('mixtures') == ('P3', 'M2') and G.own_identity_wirings() == ('P3', 'M2')
    jobs = G.planned_own()
    assert len(jobs) == 104 and sum(j[2] == 'zero' for j in jobs) == 8
    byw = G.own_glomeruli_by_wiring()
    assert byw['mixtures']['M2'] == [g for g in byw['mixtures']['P3'] if g != 'V']


def _second_planted(monkeypatch, tmp_path, moves):
    """The decision's inputs planted: the measured runs present (`R.load_step3_run` returns a token), the references,
    A1's fit runs and E136's spreads; `strength_errors` the family's base 1.0 + 0.01 x the wiring's index (an own spread
    of about 0.0245), a setting's base the same, its measured rows that plus `moves[(setting, input)]`."""
    for k, v in READ.items():
        monkeypatch.setitem(G.READINGS, k, v)
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'res')
    monkeypatch.setitem(M.DIRS, 'local', tmp_path / 'loc')
    monkeypatch.setitem(M.DIRS, 'archive', tmp_path / 'arc')
    monkeypatch.setattr(G, 'commits', lambda: dict(queue_commit='q'))
    monkeypatch.setattr(R, 'load_step3_run', lambda tag, dirs=None, settled=True: ('run', tag))
    monkeypatch.setattr(G, 'reference_run', lambda s, i, w: ('ref', s, i, w))
    monkeypatch.setattr(G, 'a1_fit_runs', lambda ws: {w: ('fit', w) for w in ws})
    monkeypatch.setattr(G, 'e136_spreads', lambda: {'stage': 0.020, 'validation2/validation2/on': 0.038,
                                                    'mixtures/cmix/on': 0.027})
    calls = []

    def errs(name, inp, runs):
        calls.append((name, inp, tuple(runs)))
        s, kind = name.split('__')
        base = {w: 1.0 + 0.01 * M.WIRINGS.index(w) for w in runs}
        d = moves.get((s, inp), 0.0) if kind.startswith('measured') else 0.0
        return {w: v + d for w, v in base.items()}
    monkeypatch.setattr(G, 'strength_errors', errs)
    return calls


def test_second_draw_decision(monkeypatch, tmp_path):
    """N15: a second draw where the measured rows move the input's reading by more than its spread, either way (megamat
    against E136's 0.020, the six and the control mixtures against the family's own SD over its eight wirings); A1's
    megamat change on T, its S reads beside against its fit's best evaluation."""
    own = float(np.std([1.0 + 0.01 * k for k in range(8)], ddof=1))
    moves = {('family', 'megamat'): -0.021, ('A1', 'megamat'): 0.019, ('family', 'validation2'): own + 0.001,
             ('A1', 'mixtures'): -(own - 0.001)}
    calls = _second_planted(monkeypatch, tmp_path, moves)
    doc = G.second_draw_decision()
    p = doc['pairs']
    assert {k: r['second'] for k, r in p.items()} == {
        'family/megamat': True, 'family/validation2': True, 'family/mixtures': False,
        'A1/megamat': False, 'A1/validation2': False, 'A1/mixtures': False}
    assert p['family/megamat']['spread'] == 0.020 and p['family/validation2']['spread'] == pytest.approx(own)
    assert p['A1/megamat']['wirings'] == list(M.T_WIRINGS) and set(p['A1/megamat']['change']) == set(M.T_WIRINGS)
    assert set(p['A1/megamat']['beside_S']['change']) == set(M.S_WIRINGS)
    assert p['A1/megamat']['beside_S']['change']['real'] == pytest.approx(0.019)
    assert set(p['family/mixtures']['change']) == set(M.WIRINGS)
    assert (tmp_path / 'res' / 'own_glomeruli' / G.SECOND_FILE).exists()
    assert ('family__base', 'megamat', tuple(M.WIRINGS)) in calls
    assert G.SECOND_DRAW_UNIT == 'setting_input'  # as ruled (notes/E158_rulings.md, "N15's unit")
    assert G.second_draw_pairs(doc) == [('family', 'megamat'), ('family', 'validation2')]
    monkeypatch.setattr(G, 'SECOND_DRAW_UNIT', None)
    with pytest.raises(RuntimeError, match='open'):
        G.second_draw_pairs(doc)
    monkeypatch.setattr(G, 'SECOND_DRAW_UNIT', 'input')
    assert G.second_draw_pairs(doc) == [('family', 'megamat'), ('family', 'validation2'), ('A1', 'megamat'),
                                        ('A1', 'validation2')]


def test_second_draw_waits_on_the_first(monkeypatch, tmp_path):
    _second_planted(monkeypatch, tmp_path, {})
    for mod in (G, E147R):  # the lane 'viki' on any host that runs the tests
        monkeypatch.setattr(mod, '_host', lambda: 'viki')
    monkeypatch.setattr(G, 'wiring_glomeruli', lambda w: tuple(sorted(GL)))
    monkeypatch.setattr(G, 'require_part_open', lambda step0_passed=True: {})
    with pytest.raises(RuntimeError, match='seed-1 reads'):
        G.part_own_second('viki')


def test_write_variants(monkeypatch, tmp_path):
    """`write_variants`: one row per archived run of the three parts, its reads' row joined (the cell's own PN terms where
    the read recorded none, step 2's input variant, held from `is_held`), and a run with no row refused."""
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'res')
    monkeypatch.setitem(M.DIRS, 'archive', tmp_path / 'arc')
    base = dict(rate_on=0.0915, frac_on_target=0.0915, rate_off=0.2, frac_off_target=0.2, at_bound_thr=False,
                at_bound_apl=False, fixed_thr=100.0, wKCKC_scale=60.0, off_wKCKC_scale=61.0, host='viki', lane='viki',
                time='2026-12-01 08:00')
    reads = {
        G.GRID: [dict(base, tag='a31p4_k1_b1_megamat_M1', step=3, cell='a31p4_k1_b1', panel='megamat', wiring='M1',
                      inhadd_level=31.4, kckc_factor=1.0, aplpn_factor=1.0, cell_pn_inhadd=31.4088,
                      cell_pn_inhsc=368.6631, z_kckc=0.0),
                 dict(base, tag='a1000_k1_b1_megamat_M1', step=3, cell='a1000_k1_b1', panel='megamat', wiring='M1',
                      inhadd_level=1000.0, kckc_factor=1.0, aplpn_factor=1.0, pn_inhadd=1000.0, pn_inhsc=544.4,
                      cell_pn_inhadd=1000.0, cell_pn_inhsc=544.4, at_bound_thr=True)],
        G.OWN: [dict(base, tag='own_A1_megamat_zero_M1', step=2, setting='A1', input='megamat', variant='zero',
                     wiring='M1', pn_inhadd=1017.3, pn_inhsc=598.9)],
        G.FLIES: [dict(base, tag='fly_a1000_k1_b1_megamat_f0_M2', step=5, cell='a1000_k1_b1', setting='a1000_k1_b1',
                       input='megamat', fly='f0', wiring='M2', input_variant='repro', pn_inhadd=1000.0, pn_inhsc=544.4)],
    }
    for part, rows in reads.items():
        pd.DataFrame(rows).to_csv(G.part_root(part) / 'reads_viki_viki.csv', index=False)
        d = tmp_path / 'arc' / part / G.READ_SUB
        d.mkdir(parents=True)
        for r in rows:
            (d / f"{r['tag']}_run.json").write_text(json.dumps(dict(tag=r['tag'], model='C2', params_off=dict(
                fixed_thr=120.0))))
    df = G.write_variants().set_index('tag')
    assert (tmp_path / 'res' / 'variants.csv').exists()
    assert len(df) == 4 and set(df.part) == {G.GRID, G.OWN, G.FLIES}
    g = df.loc['a31p4_k1_b1_megamat_M1']
    assert g.pn_inhadd == 31.4088 and g.pn_inhsc == 368.6631 and g.setting == 'a31p4_k1_b1' and g.input == 'megamat'
    assert g.off_fixed_thr == 120.0 and g.held and g.reading == 'read' and g.subdir == f'{G.GRID}/{G.READ_SUB}'
    assert not df.loc['a1000_k1_b1_megamat_M1', 'held']
    o = df.loc['own_A1_megamat_zero_M1']
    assert o.input_variant == 'zero' and o.reading == 'identity' and o.setting == 'A1' and o.step == 2
    f = df.loc['fly_a1000_k1_b1_megamat_f0_M2']
    assert f.fly == 'f0' and f.input_variant == 'repro' and f.reading == 'read' and 'model fly' in f.kind
    (tmp_path / 'arc' / G.OWN / G.READ_SUB / 'own_family_megamat_zero_M1_run.json').write_text(
        json.dumps(dict(tag='own_family_megamat_zero_M1')))
    with pytest.raises(ValueError, match='no row'):
        G.write_variants()
