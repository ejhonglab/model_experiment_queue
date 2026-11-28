"""Tests of experiments/E150_reads.py (E150's runner: part B's identity runs and reads on validation2's and the mixtures'
inputs with each ORN fly's own input): the read list's order and counts (disco's points), the settings' starts and
models, the lanes and the claims (two lanes never take one read), a read's row, run and provenance on a planted model, an
unheld read kept and a failed one released, a lane's resume and two lanes sharing a step, the rows as disco's and atlas's
readers take them, the input checks on planted ORN flies (an input fly with no deviation is the lab's input, the lock's
sha256), the identity on planted runs, and the hold against E136's and E134's. No model is built or run; the input
checks read the lab's validation2 and mixture inputs (shared data), as atlas's tests do."""
import json
import types

import numpy as np
import pandas as pd
import pytest

from experiments import E136_stage_population_fit as F
from experiments import E147_reads as E147R
from experiments import E150_heldout_panels_calyx as M
from experiments import E150_input_flies as I
from experiments import E150_reads as E
from kcq import harness as H
from kcq import stage_readings as R

from test_e136_stage_population_fit import _fake_read_pipeline, _out_and_built

COMMITS = dict(queue_commit='q', queue_dirty=False, pyolfsysm_commit='p', pyolfsysm_dirty=False)
P = dict(fixed_thr=40.0, wAPLKC_scale=0.2, wKCAPL_scale=1e-4, wAPLPN_scale=0.4, wPNAPL_scale=1e-3, wKCKC_scale=26.0)


def _lock_part_b():
    return dict(points={str(k): [M.point_tag(p.setting, p.input, p.fly, p.wiring) for p in M.planned_points(k)]
                        for k in (5, 6)},
                step7=[M.point_tag(s, 'validation2', f, w) for s in M.STEP7_SETTINGS for w in M.T_WIRINGS
                       for f in M.input_fly_labels('validation2')])


def _open_step7(res):
    res.mkdir(parents=True, exist_ok=True)
    (res / 'part_a_classes.json').write_text(json.dumps({'reads_calyx': {'kc_soma/validation2/on': {'strength': True}}}))


def _planted_sim(orn=None, miss=0, setting='family'):
    out, built = _out_and_built()
    built.info = {'model': 'C2'}
    if orn is not None:
        built.orn = orn
    n_on, n_off = E.n_responses(out['on']['responses']), E.n_responses(out['off']['responses'])
    size = out['on']['responses'].size
    hold = dict(thr_factor=0.9, apl_factor=1.1, at_bound_thr=False, at_bound_apl=False, n_sims=7, history=[],
                n_on=n_on, n_off=n_off, target_on=n_on + miss, target_off=n_off)
    kws = {} if setting == 'family' else dict(pn_inhadd=1000.0, pn_inhsc=500.0)
    return dict(out=out, built=built, params=dict(P), params_off=dict(P, wAPLKC_scale=0.0, wAPLPN_scale=0.0),
                hold=hold, kws=kws, targets=(n_off, n_on + miss, n_off / size, (n_on + miss) / size),
                arm='family' if setting == 'family' else 'A1', z={} if setting == 'family' else dict(kckc=0.1),
                start='fit', p_start=dict(P), pn=E.pn_terms(kws),
                e135=None if setting == 'family' else dict(pn_mode='search', pn_rung=None, e135_outcome='e'))


@pytest.fixture
def planted(monkeypatch, tmp_path):
    """disco's folders under tmp_path, the host 'hal', the locks, the commits, the provenance and the lab-input
    readings planted; `E.simulate` replaced by a planted model fly that records its calls, `E.input_of` by planted
    inputs (one per fly), the input checks by a record."""
    from experiments import E134_population_baseline as B
    res, loc, arc = tmp_path / 'res', tmp_path / 'loc', tmp_path / 'arc'
    for mod in (E, E147R, B):
        monkeypatch.setattr(mod, '_host', lambda: 'hal')
    monkeypatch.setitem(M.DIRS, 'results', res)
    monkeypatch.setitem(M.DIRS, 'local', loc)
    monkeypatch.setitem(M.DIRS, 'archive', arc)
    lock = dict(planted=True, part_b=_lock_part_b())
    monkeypatch.setattr(M, 'require_lock', lambda part='A', copy=None, shared=None: dict(lock, part=part))
    monkeypatch.setattr(R, 'require_lock', lambda: {})
    monkeypatch.setattr(E, 'commits', lambda: dict(COMMITS))
    monkeypatch.setattr(H, 'model_provenance', lambda orn_deltas=None: {'planted': True})
    monkeypatch.setattr(E, 'own_params', lambda s, inp, w: dict(params=dict(P, fixed_thr=50.0), params_off=dict(P),
                                                                source='planted'))
    calls = []

    def sim(setting, inp, wiring, orn, lock134, label='E150'):
        calls.append((setting, inp, wiring, orn.attrs.get('fly')))
        return _planted_sim(orn, setting=setting)
    monkeypatch.setattr(E, 'simulate', sim)
    _, built = _out_and_built()

    def orn_of(fly, inp):
        k = 0 if fly == M.IDENTITY_FLY else int(fly[1:]) + 1
        o = built.orn * (1.0 + 0.01 * k) + (0.0 if inp == 'validation2' else 0.5)
        o.attrs['fly'] = fly
        return o
    monkeypatch.setattr(E, 'input_of', orn_of)
    checked = []
    monkeypatch.setattr(E, 'input_checks', lambda inp, lock=None: checked.append((inp, lock)) or {'input': inp})
    return types.SimpleNamespace(res=res, loc=loc, arc=arc, calls=calls, checked=checked, orn_of=orn_of)


def _pt(step=6, setting='family', inp='validation2', fly='f3', wiring='P4'):
    return M.Point(step, setting, inp, fly, wiring)


def test_lanes(monkeypatch):
    monkeypatch.setattr(E147R, '_host', lambda: 'hal')
    assert E.lane_name() == 'hal' and E.lane_name('hal-2') == 'hal-2'
    for bad in ('atlas', 'hal_2', 'halx'):
        with pytest.raises(ValueError):
            E.lane_name(bad)


def test_read_list_order_and_counts(tmp_path, monkeypatch):
    """Step 6: 180 reads, validation2 first (the family's 48, then A1's 24), then the mixtures (72, 36), T first; step 7:
    48 once validation2's strength reads the calyx, refused before; step 5 is the identity's (2), not a read step; every
    point has a start; `--reverse` the same list from its other end."""
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    s6 = E.planned(6)
    assert len(s6) == 180 and len({E.tag_of(p) for p in s6}) == 180
    assert [p.input for p in s6[:72]] == ['validation2'] * 72 and {p.input for p in s6[72:]} == {'mixtures'}
    assert [p.setting for p in s6[:72]] == ['family'] * 48 + ['A1'] * 24
    assert [p.setting for p in s6[72:]] == ['family'] * 72 + ['A1'] * 36
    assert [p.wiring for p in s6[:6]] == ['P3'] * 6 and [p.fly for p in s6[:6]] == list(M.input_fly_labels('validation2'))
    assert {p.wiring for p in s6 if p.setting == 'A1'} == set(M.T_WIRINGS)
    assert {p.wiring for p in s6[:48]} == set(M.WIRINGS) and {p.wiring for p in s6[:24]} == set(M.T_WIRINGS)
    assert E.planned(6, reverse=True) == s6[::-1] and E.planned('6') == s6
    with pytest.raises(RuntimeError, match='step 7'):
        E.planned(7)
    _open_step7(tmp_path)
    s7 = E.planned(7)
    assert len(s7) == 48 and [p.setting for p in s7] == ['F1000'] * 24 + ['K1000'] * 24
    assert {p.input for p in s7} == {'validation2'} and {p.wiring for p in s7} == set(M.T_WIRINGS)
    with pytest.raises(ValueError):
        E.planned(5)
    ids = E.identity_points()
    assert [(p.setting, p.input, p.fly, p.wiring) for p in ids] == [('family', 'validation2', 'zero', 'P3'),
                                                                     ('family', 'mixtures', 'zero', 'P3')]
    assert {(p.setting, p.input) for p in s6 + s7 + ids} == set(E.STARTS)


def test_setting_models_and_starts(monkeypatch):
    """The family's hold starts from the wiring's fit on the mixtures (E134's mixtures_held) and from the held megamat
    point on validation2 (E136's family read); A1 at E136's classed point and F1000 / K1000 at E139's `point_z` from the
    held megamat point; an A1-arm setting refuses E135's table mode."""
    from experiments import E83_cross_wiring_fit as E83
    from experiments import E139_normalization_ladder as E139
    fit = dict(P, fixed_thr=90.0)
    monkeypatch.setattr(E83, 'saved_fit', lambda w: {'p': dict(fit)})
    z = dict(aplpn=np.log(0.155), kckc=np.log(3.24), inhadd=np.log(1017.0 / 31.4088), inhsc=0.0)
    monkeypatch.setattr(F, 'fitted_z', lambda arm: dict(z))
    monkeypatch.setattr(F, 'require_e135', lambda: dict(mode='search', rung=None, outcome='e'))
    m = E.setting_model('family', 'mixtures', 'P3')
    assert m['arm'] == F.FAMILY and m['z'] == {} and m['p0'] == fit and m['start'] == 'fit'
    m = E.setting_model('family', 'validation2', 'P3')
    assert m['p0'] is None and m['start'] == 'held_megamat_point'
    m = E.setting_model('A1', 'mixtures', 'M2')
    assert m['arm'] == 'A1' and m['z'] == z and m['p0'] is None
    for s, v in (('F1000', 'F'), ('K1000', 'K')):
        m = E.setting_model(s, 'validation2', 'P4')
        assert m['arm'] == 'A1' and m['z'] == E139.point_z(v, 1000.0) and m['p0'] is None
    with pytest.raises(ValueError):
        E.setting_model('F1000', 'mixtures', 'P3')
    monkeypatch.setattr(F, 'require_e135', lambda: dict(mode='table', rung='R1', outcome='a'))
    with pytest.raises(RuntimeError, match='table'):
        E.setting_model('A1', 'validation2', 'P3')
    assert E.setting_model('family', 'validation2', 'P3')['start'] == 'held_megamat_point'


def test_simulate_on_the_fake_pipeline(monkeypatch):
    """`simulate` on E136's fake read pipeline: the hold gets the setting's start with its factors and the input given,
    the model its PN terms (olfsysm's defaults for the family), and a run that differs from the hold's outputs raises."""
    from experiments import E83_cross_wiring_fit as E83
    from experiments import E134_population_baseline as B
    from experiments.E3_drive_dependent_gain import PN_INHADD_DEFAULT, PN_INHSC_DEFAULT
    from experiments.E77_input_screen import inhsc_for
    got = _fake_read_pipeline(monkeypatch)
    _, built = _out_and_built()
    fit = dict(P, fixed_thr=90.0, wAPLKC_scale=0.05)
    monkeypatch.setattr(E83, 'saved_fit', lambda w: {'p': dict(fit)})
    z = dict(aplpn=np.log(0.5), kckc=np.log(2.0), inhadd=np.log(1000.0 / 31.4088), inhsc=0.0)
    monkeypatch.setattr(F, 'fitted_z', lambda arm: dict(z))
    s = E.simulate('family', 'mixtures', 'P3', built.orn, {})
    assert got['hold_params'] == pytest.approx(fit) and s['start'] == 'fit' and s['kws'] == {} and s['e135'] is None
    assert s['pn'] == dict(pn_inhadd=PN_INHADD_DEFAULT, pn_inhsc=PN_INHSC_DEFAULT)
    s = E.simulate('family', 'validation2', 'P3', built.orn, {})
    assert got['hold_params'] == pytest.approx(P) and s['p_start'] == pytest.approx(P)
    s = E.simulate('A1', 'validation2', 'P3', built.orn, {})
    assert got['hold_params']['wAPLPN_scale'] == pytest.approx(0.2) and got['hold_params']['wKCKC_scale'] == \
        pytest.approx(52.0) and s['pn']['pn_inhadd'] == pytest.approx(1000.0) and s['e135']['pn_mode'] == 'search'
    s = E.simulate('K1000', 'validation2', 'P3', built.orn, {})
    assert got['hold_params']['wKCKC_scale'] == pytest.approx(26.0 * 3.24) and got['hold_params']['wAPLPN_scale'] == \
        pytest.approx(0.4)
    assert s['pn'] == pytest.approx(dict(pn_inhadd=1000.0, pn_inhsc=inhsc_for(1000.0)))
    out, _ = _out_and_built()
    bad = {c: dict(v) for c, v in out.items()}
    bad['on']['spike_counts'] = bad['on']['spike_counts'] + 1.0
    monkeypatch.setattr(B, 'run_stages', lambda pt, b, p, poff, claw_reader=None: bad)
    with pytest.raises(RuntimeError, match="hold's outputs"):
        E.simulate('family', 'mixtures', 'P3', built.orn, {})
    assert F.MEASURE == 'all'                                           # E136's measure restored


def test_read_one_row_run_and_provenance(planted):
    pt = _pt(setting='A1')
    root, d = planted.res, M.run_dirs(pt.step, pt.setting, pt.input, pt.wiring, pt.fly)
    row = E.read_one(pt, 'hal', root, d)
    tag = 'A1_validation2_f3_P4'
    assert row['tag'] == tag and list(row)[:len(M.READ_COLUMNS)] == list(M.READ_COLUMNS)
    assert row['held'] and row['held'] == M.is_held(row) and row['held_counts'] and row['held_exact']
    assert (row['step'], row['setting'], row['input'], row['fly'], row['input_variant']) == (6, 'A1', 'validation2',
                                                                                              'f3', 'repro')
    assert row['thr_factor'] == 0.9 and row['hold_n_sims'] == 7 and row['pn_inhadd'] == 1000.0
    assert row['thr_vs_own'] == pytest.approx(40.0 / 50.0) and row['own_source'] == 'planted'
    assert row['z_kckc'] == 0.1 and row['pn_mode'] == 'search' and row['queue_commit'] == 'q'
    tab = pd.read_csv(root / 'reads_hal_hal.csv')
    assert list(tab.tag) == [tag] and list(tab.columns)[:len(M.READ_COLUMNS)] == list(M.READ_COLUMNS)
    assert list(M.reads_table().tag) == [tag]
    for dd in d:                                                        # local and the archive's twin
        run = R.load_step3_run(tag, dirs=[dd])
        assert (run.info['step'], run.info['setting'], run.info['input'], run.info['fly']) == (6, 'A1', 'validation2',
                                                                                               'f3')
        assert run.info['input_sha256'] == row['input_sha256']
    prov = json.loads((root / 'provenance_read_hal_hal.json').read_text())
    assert set(prov['points']) == {tag} and prov['points'][tag]['model'] == {'planted': True}
    # done, then claimed by another lane: skipped without a simulation
    n = len(planted.calls)
    assert E.read_one(pt, 'hal', root, d, done={tag}) is None
    other = _pt(fly='f4')
    assert E.claim(E.tag_of(other), 'hal-2', root)
    assert E.read_one(other, 'hal', root, d) is None
    assert E.read_one(other, 'hal', root, d, reclaim=True) is None      # another lane's claim stays its own
    assert len(planted.calls) == n


def test_unheld_read_is_kept(planted, monkeypatch):
    monkeypatch.setattr(E, 'simulate', lambda s, inp, w, orn, l, label='': _planted_sim(orn, miss=1))
    pt = _pt(inp='mixtures', fly='f8', wiring='M1')
    row = E.read_one(pt, 'hal', planted.res, E.dirs_of(pt))
    assert not row['held'] and not row['held_counts'] and not row['held_exact']
    assert R.load_step3_run(row['tag'], dirs=E.dirs_of(pt)) is not None
    assert list(M.reads_table().tag) == [row['tag']] and not M.is_held(M.reads_table().iloc[0])


def test_failed_read_releases_its_claim(planted, monkeypatch):
    def boom(*a, **k):
        raise RuntimeError('planted failure')
    monkeypatch.setattr(E, 'simulate', boom)
    pt = _pt()
    with pytest.raises(RuntimeError, match='planted failure'):
        E.read_one(pt, 'hal', planted.res, E.dirs_of(pt))
    assert not (planted.res / 'claims' / E.tag_of(pt)).exists()


def test_lanes_share_a_step_and_resume(planted, monkeypatch):
    monkeypatch.setattr(E, 'require_identity', lambda: {})
    monkeypatch.setattr(R, 'save_step3_run', lambda *a, **k: [])         # the runs are not what this test reads
    s = E.part_reads(6, 'hal', max_reads=3)
    assert s['made_here'] == 3 and s['done_of_step'] == 3 and s['planned'] == 180
    assert sorted({i for i, _ in planted.checked}) == ['mixtures', 'validation2']
    assert all(lk['part'] == 'B' for _, lk in planted.checked)
    s = E.part_reads(6, 'hal-2', reverse=True, max_reads=2)
    assert s['made_here'] == 2
    pts = E.planned(6)
    tags = [E.tag_of(p) for p in pts]
    tab = M.reads_table()
    assert set(tab.tag) == set(tags[:3]) | set(tags[-2:]) and set(tab[tab.lane == 'hal-2'].tag) == set(tags[-2:])
    assert E.claim(tags[10], 'hal-3', planted.res)                     # a read held by a lane still running
    s = E.part_reads(6, 'hal', archive=False)
    assert s['made_here'] == 180 - 5 - 1 and s['unheld_here'] == [] and s['not_exact_here'] == []
    assert len(planted.calls) == len(set(planted.calls)) == 179        # no read simulated twice
    assert set(M.reads_table().tag) == set(tags) - {tags[10]}
    key = [(p.setting, p.input, p.wiring, p.fly) for p in pts]
    assert planted.calls[:3] == key[:3] and planted.calls[3:5] == key[::-1][:2]


def test_rows_are_what_the_score_reads(planted, monkeypatch):
    """disco's and atlas's readers on the rows and runs this runner writes: every READ_COLUMNS column in every row and
    none empty (but the threads), the tags parsed (disco's `parse_tag`) into the rows' setting, input, fly and wiring,
    'held' disco's `is_held`, every run found in disco's `run_dirs` with its input, and every input_sha256 that of the
    input the read was given."""
    from experiments.E77_input_screen import frame_sha256
    monkeypatch.setattr(E, 'require_identity', lambda: {})
    _open_step7(planted.res)
    E.part_reads(6, 'hal', max_reads=4)
    E.part_reads(6, 'hal-2', reverse=True, max_reads=3)
    E.part_reads(7, 'hal', max_reads=2)
    rows = M.reads_table()
    assert len(rows) == 9 and set(M.READ_COLUMNS) <= set(rows.columns)
    assert not rows[list(M.READ_COLUMNS)].drop(columns=['threads']).isna().any().any()
    assert {int(s) for s in rows.step} == {6, 7} and set(rows.setting) == {'family', 'A1', 'F1000'}
    for r in rows.to_dict('records'):
        assert M.parse_tag(r['tag']) == (r['setting'], r['input'], r['fly'], r['wiring'])
        assert bool(r['held']) == M.is_held(r)
        run = R.load_step3_run(r['tag'], dirs=M.run_dirs(int(r['step']), r['setting'], r['input'], r['wiring'], r['fly']))
        assert run.info['input_sha256'] == r['input_sha256'] == frame_sha256(planted.orn_of(r['fly'], r['input']))
    assert set(rows[rows.setting == 'family'].pn_inhadd) == {31.4088}
    # atlas's part-B score: the points parsed, none taken for the identity, every run found, every input the lock's
    pts = I.part_b_points(rows)
    assert len(pts) == 9 and not pts.identity.any() and pts.held.all() and len(I.available_b(pts)) == 9
    assert list(pts.step) == [int(s) for s in rows.step]
    lock = {'input_flies': {inp: dict(inputs_sha256={f: frame_sha256(planted.orn_of(f, inp))
                                                     for f in M.input_fly_labels(inp)},
                                      zero_deviation_sha256=frame_sha256(planted.orn_of(M.IDENTITY_FLY, inp)))
                            for inp in M.PART_B_INPUTS}}
    bad, rec = I.check_inputs_b(pts, lock)
    assert bad == [] and rec['n_bitwise'] == 9


def test_reads_wait_for_the_identity(planted):
    with pytest.raises(RuntimeError, match='identity'):
        E.part_reads(6, 'hal', max_reads=1)
    assert planted.calls == []


def test_cli(monkeypatch):
    got = []
    monkeypatch.setattr(E, 'part_reads', lambda *a, **k: got.append(('reads', a)))
    monkeypatch.setattr(E, 'part_identity', lambda *a, **k: got.append(('identity', a)) or {})
    monkeypatch.setenv('OMP_NUM_THREADS', '1')
    monkeypatch.setenv('OMP_THREAD_LIMIT', '1')
    E.main(['--part', 'reads', '--step', '6', '--lane', 'hal', '--reverse', '--max-reads', '2'])
    E.main(['--part', 'reads', '--step', '7', '--lane', 'hal-2', '--no-archive'])
    E.main(['--part', 'identity', '--lane', 'hal'])
    assert got == [('reads', ('6', 'hal', True, False, 2, True)), ('reads', ('7', 'hal-2', False, False, None, False)),
                   ('identity', ('hal', False, True))]
    with pytest.raises(SystemExit):
        E.main(['--part', 'reads', '--step', '5'])


# ---------------------------------------------------------------------------
# the input checks, on atlas's construction with planted ORN flies

def _flies_long(panel, n_flies, seed=0):
    """atlas's planted long table (`planted_long`, small trial noise) with a reproducible deviation of each fly: every
    (fly, stimulus, glomerulus) entry scaled by a factor of its own, the same on every trial, so that E85's r_g is
    above 0 and the flies' deviations are not."""
    from test_e150_input_flies import planted_long
    df = planted_long(panel, n_flies=n_flies, noise=0.02, seed=seed)
    rng = np.random.default_rng(seed + 1)
    g = df.groupby(['date', 'roi', 'panel', 'odor1']).ngroup().to_numpy()
    return df.assign(value=df.value * (1.0 + 0.3 * rng.standard_normal(g.max() + 1))[g])


def _plant_flies(monkeypatch, n=None):
    Fp = {p: I.orn_flies(p, _flies_long(p, (n or {}).get(p, M.N_INPUT_FLIES[p]))) for p in I.PANELS}
    real = I.orn_flies
    monkeypatch.setattr(I, 'orn_flies', lambda panel, df=None: Fp[panel] if df is None else real(panel, df))
    return Fp


@pytest.fixture
def planted_flies(monkeypatch):
    return _plant_flies(monkeypatch)


def _lock_of(checks):
    return {'input_flies': {inp: dict(lab_input_sha256=c['lab_sha256'], zero_deviation_sha256=c['zero_sha256'],
                                      inputs_sha256={f: v['sha256'] for f, v in c['flies'].items()})
                            for inp, c in checks.items()}}


def test_input_checks(planted_flies, monkeypatch):
    """The zero-deviation input fly is the lab's input, every fly differs from it, the mean over the flies is it, and
    atlas's identities pass; against the lock's section every sha256 must match; and `input_of` gives atlas's input."""
    from experiments.E77_input_screen import frame_sha256
    checks = E.part_inputs()
    for inp, c in checks.items():
        assert c['lab_sha256'] == c['zero_sha256'] and c['max_mean_rel_diff'] <= E.INPUT_MEAN_TOL
        assert list(c['flies']) == list(M.input_fly_labels(inp))
        assert all(v['n_entries_changed'] > 0 for v in c['flies'].values()) and c['identities']['passed']
        assert frame_sha256(E.input_of('f2', inp)) == c['flies']['f2']['sha256']
        assert frame_sha256(E.input_of(M.IDENTITY_FLY, inp)) == c['lab_sha256']
    lock = _lock_of(checks)
    assert all(c['as_lock'] for c in E.part_inputs(lock).values())
    bad = json.loads(json.dumps(lock))
    bad['input_flies']['mixtures']['inputs_sha256']['f4'] = '0' * 64
    with pytest.raises(RuntimeError, match="lock's 'input_flies'"):
        E.input_checks('mixtures', bad)
    with pytest.raises(RuntimeError, match="no 'input_flies'"):
        E.input_checks('validation2', {'input_flies': {}})


def test_input_checks_fail(planted_flies, monkeypatch):
    lab = I.lab_input('validation2')
    zero = I.zero_deviation_input
    monkeypatch.setattr(I, 'zero_deviation_input', lambda p: lab * 1.001)
    with pytest.raises(RuntimeError, match='zero-deviation'):
        E.input_checks('validation2')
    monkeypatch.setattr(I, 'zero_deviation_input', zero)
    good = I.input_fly
    monkeypatch.setattr(I, 'input_fly', lambda f, p, variant='repro', F=None:
                        good(f, p, variant, F) + (1.0 if (f == 'f2' and variant == 'repro') else 0.0))
    with pytest.raises(RuntimeError, match='mean over the input flies'):
        E.input_checks('validation2')
    monkeypatch.setattr(I, 'input_fly', good)
    _plant_flies(monkeypatch, n={'mixtures': 8})
    with pytest.raises(RuntimeError, match="disco's"):
        E.input_checks('mixtures')


# ---------------------------------------------------------------------------
# the identity

def _planted_reference(planted, monkeypatch, bad=None):
    """The identity's reference: a planted saved run (as E134's and E136's are loaded), with `bad` 'count' a one-count
    difference in the APL-on spike counts or 'frame' a stage matrix the identity run lacks."""
    out, built = _out_and_built()
    R.save_step3_run('ref', out, built.meta, built.orn, dict(model='C2', wiring='P3', panel='validation2',
                                                            reading='read', params=dict(P), params_off=dict(P)),
                     [planted.loc / 'ref'])
    run = R.load_step3_run('ref', dirs=[planted.loc / 'ref'])
    outputs = {c: (out[c]['responses'], out[c]['spike_counts']) for c in R.CONDITIONS}
    if bad == 'count':
        x = out['on']['spike_counts'].copy()
        x.iloc[0, 0] += 1
        outputs = dict(outputs, on=(out['on']['responses'], x))
    if bad == 'frame':
        run.conditions['on'] = dict(run.conditions['on'], extra_stage=run.conditions['on']['spike_counts'])
    ref = dict(params=dict(P), params_off=dict(P, wAPLKC_scale=0.0, wAPLPN_scale=0.0), run=run, outputs=outputs,
               source='planted reference')
    monkeypatch.setattr(E, 'lab_reading', lambda s, inp, w: ref)
    monkeypatch.setattr(E, 'part_inputs', lambda lock=None: {i: {'planted': True} for i in M.PART_B_INPUTS})
    return ref


def test_identity_on_planted_runs(planted, monkeypatch):
    """Both identity runs reproduce the planted reference exactly (responses, spike counts and every stage matrix), are
    recorded and not read again; the reads then pass `require_identity`."""
    _planted_reference(planted, monkeypatch)
    rec = E.part_identity('hal')
    assert set(rec) == {'family_validation2_zero_P3', 'family_mixtures_zero_P3'}
    for r in rec.values():
        assert r['exact'] and set(r['counts'].values()) == {0} and r['n_frames'] > 0
        assert set(r['frames'].values()) == {0} and r['frames_missing'] == [] and r['params_max_rel_diff'] == 0.0
    assert [c[:2] for c in planted.calls] == [('family', 'validation2'), ('family', 'mixtures')]
    assert {c[3] for c in planted.calls} == {'zero'}
    assert set(E.require_identity()) == set(rec)
    assert (planted.res / 'identity' / 'identity_hal.json').exists()
    tab = M.reads_table()                                               # in the reads' table, as atlas's score reads
    assert list(tab.input_variant) == ['zero', 'zero'] and list(tab.step) == [5, 5] and list(tab.fly) == ['zero'] * 2
    pts = I.part_b_points(tab)
    assert pts.identity.all() and list(pts.step) == [5, 5] and len(I.available_b(pts)) == 2
    assert all((planted.loc / 'step5' / 'family' / i / 'P3' / 'zero').is_dir() for i in ('validation2', 'mixtures'))
    assert E.part_identity('hal') and len(planted.calls) == 2           # recorded: not read again


@pytest.mark.parametrize('bad', ['count', 'frame'])
def test_identity_fails(planted, monkeypatch, bad):
    _planted_reference(planted, monkeypatch, bad)
    with pytest.raises(RuntimeError, match='identity fails'):
        E.part_identity('hal')
    with pytest.raises(RuntimeError, match='identity fails'):
        E.require_identity()
    with pytest.raises(RuntimeError, match='identity'):
        E.part_reads(6, 'hal', max_reads=1)
    assert len(planted.calls) == 1


def test_identity_without_records_blocks(planted):
    with pytest.raises(RuntimeError, match='no exact identity'):
        E.require_identity()


# ---------------------------------------------------------------------------
# the hold against E136's and E134's

def test_hold_with_input_is_hold_at_on_the_held_out_inputs(monkeypatch):
    """On validation2's and the mixtures' inputs from the held megamat point, E147's `hold_with_input` hands E77's hold
    and E83's simulator exactly what E136's `hold_at` does (the family, A1 and E139's F and K at pn_inhadd 1000), as
    E136's family, A1 and E139's reads were held."""
    from experiments import E134_population_baseline as B
    from experiments import E139_normalization_ladder as E139
    from test_e147_reads import _recording_hold
    seen = _recording_hold(monkeypatch)
    z1 = dict(aplpn=np.log(0.155), kckc=np.log(3.24), inhadd=np.log(1017.0 / 31.4088), inhsc=0.1)
    for arm, z in ((F.FAMILY, {}), ('A1', z1), ('A1', E139.point_z('F', 1000.0)), ('A1', E139.point_z('K', 1000.0))):
        for panel in ('validation2', 'mixtures'):
            seen.clear()
            a = F.hold_at(arm, z, 'P3', panel, label='x', lock={})
            b = E147R.hold_with_input(arm, z, 'P3', panel, B.panel_input(panel), None, {}, label='x')
            ka, kb = seen
            assert ka['built'][1].pop('orn') is kb['built'][1].pop('orn')
            assert ka == kb, (arm, panel)
            for k in ('kws', 'breadth', 'claw_thr', 'targets', 'p0', 'off_extra'):
                assert a[k] == b[k], (arm, panel, k)


def test_family_mixture_hold_is_e134s(monkeypatch):
    """The family's mixture hold from the wiring's fit is E134's held mixture run's: the same targets (E134's
    `held_targets` against E136's `read_targets`, on a planted lock and fit) and the same brackets (E77's defaults, which
    E134 used, against E136's HOLD_RANGE, which `hold_with_input` passes)."""
    from experiments import E77_input_screen as S
    from experiments import E83_cross_wiring_fit as E83
    from experiments import E134_population_baseline as B
    n_kc = 1830
    fit = dict(p=dict(P), target_on=1488, target_off=3280, size=n_kc * 16,
               saved={'on': (pd.DataFrame(np.zeros((n_kc, 1))), None)})
    monkeypatch.setattr(E83, 'saved_fit', lambda w: fit)
    lock = {'populations': {'kc_soma__kmix__wild_type': {'odors': list('abcdefg'), 'response_rate':
                                                         {'mean_over_flies': 0.048}},
                            'kc_soma__cmix__wild_type': {'odors': list('abcdefghi'), 'response_rate':
                                                         {'mean_over_flies': 0.061}}}}
    a = B.held_targets(B.Point('mixtures', 'held', 'P3'), n_kc * 16, lock)
    b = F.read_targets('P3', 'mixtures', 16, lock)
    assert a == b
    assert tuple(S.APL_BRACKET) == tuple(F.HOLD_RANGE) and B.HELD_OFF_RULE == 'ratio'
    assert E.STARTS[('family', 'mixtures')] == 'fit' and E.STARTS[('family', 'validation2')] == 'held_megamat_point'


def test_points_are_the_locks(tmp_path, monkeypatch):
    """Steps 5 to 7's points are the committed lock's part_b points, in its order; a list that differs is refused."""
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    lock = json.loads(M.LOCK_COPY.read_text())
    E.check_lock_points(5, E.identity_points(), lock)
    E.check_lock_points(6, E.planned(6), lock)
    _open_step7(tmp_path)
    E.check_lock_points(7, E.planned(7), lock)
    with pytest.raises(RuntimeError, match="lock's part_b"):
        E.check_lock_points(6, E.planned(6)[1:], lock)
    with pytest.raises(RuntimeError, match="lock's part_b"):
        E.check_lock_points(6, E.planned(6, reverse=True), lock)
