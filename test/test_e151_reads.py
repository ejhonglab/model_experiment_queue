"""Tests of experiments/E151_reads.py (E151's runner: part B's identity runs and reads of the six calyx settings on
validation2 with each ORN fly's own input): the read list's order and counts (disco's points), the settings' models
against E139's and E141's (the hold, the simulator, the build and the claw reader each gets, S's shuffled matrix, N's
APL-off KC-KC scale, G's gain), the references, the lanes and the claims, a read's row, run and provenance on a planted
model, an unheld read kept and a failed one released, a lane's resume and two lanes sharing the step, the rows as disco's
readers take them, the lock's points and input frames, the input checks on planted flies, and the identity on planted
runs (a failed identity stops its setting's reads only). No model is built or run; two tests read shared data (the saved
references and the frozen input frames) and are skipped where it is not reachable."""
import json
import types

import numpy as np
import pandas as pd
import pytest

from experiments import E136_stage_population_fit as F
from experiments import E147_reads as E147R
from experiments import E151_reads as E
from experiments import E151_validation2_other_flies as M
from kcq import harness as H
from kcq import stage_readings as R

from test_e136_stage_population_fit import _out_and_built

COMMITS = dict(queue_commit='q', queue_dirty=False, pyolfsysm_commit='p', pyolfsysm_dirty=False)
P = dict(fixed_thr=40.0, wAPLKC_scale=0.2, wKCAPL_scale=1e-4, wAPLPN_scale=0.4, wPNAPL_scale=1e-3, wKCKC_scale=26.0)
SETTINGS = ('B', 'D1.8', 'D5.8', 'S', 'N', 'G')
FORMS = ('S', 'N', 'G')


def _tags(step):
    return [M.point_tag(p.setting, p.fly, p.wiring) for p in M.planned_points(step)]


def _section():
    return dict(inputs_sha256={f: f'sha_{f}' for f in M.input_fly_labels()}, lab_input_sha256='lab',
                zero_deviation_sha256='lab')


def _lock():
    return dict(planted=True, part_b=dict(points={'6': _tags(6), '7': _tags(7)}, input_flies=_section()))


def _plant_matrix(monkeypatch):
    """E122's matrices planted (one object per arm, as E141's `arm_def` asks for them)."""
    from experiments import E122_feedback_neuron as E122
    mats = {a: pd.DataFrame(np.full((3, 3), k)) for a, k in (('U', 1.0), ('TY', 2.0), ('SH', 3.0))}
    monkeypatch.setattr(E122, 'load_matrix', lambda arm: mats[arm])
    return mats


def _planted_sim(orn=None, miss=0, setting='B'):
    out, built = _out_and_built()
    built.info = {'model': 'C2'}
    if orn is not None:
        built.orn = orn
    n_on, n_off = E147R.n_responses(out['on']['responses']), E147R.n_responses(out['off']['responses'])
    size = out['on']['responses'].size
    hold = dict(thr_factor=0.9, apl_factor=1.1, at_bound_thr=False, at_bound_apl=False, n_sims=7, history=[],
                n_on=n_on, n_off=n_off, target_on=n_on + miss, target_off=n_off)
    m = E.setting_model(setting)
    kws = dict(pn_inhadd=1000.0, pn_inhsc=544.4)
    return dict(out=out, built=built, params=dict(P), params_off=dict(P, wAPLKC_scale=0.0, wAPLPN_scale=0.0),
                hold=hold, kws=kws, targets=(n_off, n_on + miss, n_off / size, (n_on + miss) / size), arm=m['arm'],
                z=dict(m['z']), start=m['start'], p_start=dict(P), off_extra=None, pn=E.e150r().pn_terms(kws),
                e135=dict(pn_mode='search', pn_rung=None, e135_outcome='e') if m['arm'] == 'A1' else None)


@pytest.fixture(autouse=True)
def _no_leaked_variants(monkeypatch):
    """E136's variant registry without the names of this runner's E141 arms for each test: E143's `e136()` registers
    E139's and E141's variants and leaves them registered, so after another test file that used it (e.g.
    test_e150_input_flies.py) E136's `extra_arms` would refuse S, N and G as already registered (atlas, 2026-11-29)."""
    monkeypatch.setattr(F, 'VARIANT_LOADERS', {k: v for k, v in F.VARIANT_LOADERS.items()
                                               if not str(k).endswith('_inhadd1000')})


@pytest.fixture
def planted(monkeypatch, tmp_path):
    """disco's folders under tmp_path, the host 'hal', the locks, the commits, the provenance, E135's mode and the
    lab-input readings planted; `E.simulate` replaced by a planted model fly that records its calls, `E.input_of` by
    planted inputs (one per fly), the input checks by a record."""
    from experiments import E134_population_baseline as B
    res, loc, arc = tmp_path / 'res', tmp_path / 'loc', tmp_path / 'arc'
    for mod in (E, E147R, B):
        monkeypatch.setattr(mod, '_host', lambda: 'hal')
    monkeypatch.setitem(M.DIRS, 'results', res)
    monkeypatch.setitem(M.DIRS, 'local', loc)
    monkeypatch.setitem(M.DIRS, 'archive', arc)
    lock = _lock()
    monkeypatch.setattr(M, 'require_lock', lambda part='A', copy=None, shared=None: dict(lock, part=part))
    monkeypatch.setattr(R, 'require_lock', lambda: {})
    monkeypatch.setattr(F, 'require_e135', lambda: dict(mode='search', rung=None, outcome='e'))
    monkeypatch.setattr(E, 'commits', lambda: dict(COMMITS))
    monkeypatch.setattr(H, 'model_provenance', lambda orn_deltas=None: {'planted': True})
    monkeypatch.setattr(E, 'own_params', lambda s, w: dict(params=dict(P, fixed_thr=50.0), params_off=dict(P),
                                                           source='planted'))
    calls = []

    def sim(setting, wiring, orn, lock134, label='E151'):
        calls.append((setting, wiring, orn.attrs.get('fly')))
        return _planted_sim(orn, setting=setting)
    monkeypatch.setattr(E, 'simulate', sim)
    _, built = _out_and_built()

    def orn_of(fly):
        k = 0 if fly == M.IDENTITY_FLY else int(fly[1:]) + 1
        o = built.orn * (1.0 + 0.01 * k)
        o.attrs['fly'] = fly
        return o
    monkeypatch.setattr(E, 'input_of', orn_of)
    checked = []
    monkeypatch.setattr(E, 'inputs_check', lambda lock=None: checked.append(lock) or {'input': 'validation2'})
    return types.SimpleNamespace(res=res, loc=loc, arc=arc, calls=calls, checked=checked, orn_of=orn_of, lock=lock)


def _pt(step=7, setting='D1.8', fly='f3', wiring='P4'):
    return M.Point(step, setting, 'validation2', fly, wiring)


def test_lanes(monkeypatch):
    monkeypatch.setattr(E147R, '_host', lambda: 'hal')
    assert E.lane_name() == 'hal' and E.lane_name('hal-2') == 'hal-2'
    for bad in ('viki', 'hal_2', 'halx'):
        with pytest.raises(ValueError):
            E.lane_name(bad)


def test_read_list_order_and_counts():
    """Step 7: 144 reads, B, D1.8 and D5.8 first, then S, N and G, each on T wiring by wiring with the six input flies;
    `--reverse` the same list from its other end; step 6 is the identity's (6, one per setting on P3 with the
    zero-deviation fly), not a read step."""
    s7 = E.planned(7)
    assert len(s7) == 144 and len({E.tag_of(p) for p in s7}) == 144
    assert [p.setting for p in s7[::24]] == list(SETTINGS)
    assert [p.setting for p in s7[:72]] == ['B'] * 24 + ['D1.8'] * 24 + ['D5.8'] * 24
    assert [p.wiring for p in s7[:6]] == ['P3'] * 6 and [p.fly for p in s7[:6]] == list(M.input_fly_labels())
    assert [p.wiring for p in s7[:24:6]] == list(M.T_WIRINGS) and {p.input for p in s7} == {'validation2'}
    assert E.planned(7, reverse=True) == s7[::-1] and E.planned('7') == s7
    for bad in (5, 6):
        with pytest.raises(ValueError):
            E.planned(bad)
    ids = E.identity_points()
    assert [(p.step, p.setting, p.input, p.fly, p.wiring) for p in ids] == [(6, s, 'validation2', 'zero', 'P3')
                                                                            for s in SETTINGS]
    assert E.tag_of(s7[0]) == 'B_validation2_f0_P3' and E.tag_of(ids[1]) == 'D1.8_validation2_zero_P3'


def test_setting_models(monkeypatch):
    """B is A1 at E139's point_z('B', 1000); D1.8 and D5.8 are A1 at E141's arm_z; S, N and G are E141's own arms at
    its arm_z; every hold starts from the held megamat point; an A1-arm setting refuses E135's table mode (as E139's and
    E141's reads do), a form does not."""
    from experiments import E139_normalization_ladder as E139
    from experiments import E141_kckc_rise_forms as E141
    monkeypatch.setattr(F, 'require_e135', lambda: dict(mode='search', rung=None, outcome='e'))
    m = E.setting_model('B')
    assert m['arm'] == 'A1' and m['z'] == E139.point_z('B', 1000.0) and m['form_arm'] is None
    assert m['source'] == ('E139', 'B_inhadd1000') and m['aplpn_factor'] == 0.155 and m['kckc_factor'] == 1.0
    for s in ('D1.8', 'D5.8'):
        m = E.setting_model(s)
        assert m['arm'] == 'A1' and m['z'] == E141.arm_z(s) and m['form'] == 'dose' and m['form_arm'] == s
    for s in FORMS:
        m = E.setting_model(s)
        assert m['arm'] == E141.variant(s) == f'{s}_inhadd1000' and m['z'] == E141.arm_z(s)
        assert m['source'] == ('E141', f'{s}_inhadd1000') and m['form'] == E141.ARMS[s].form
    assert E.setting_model('N')['kckc_off_factor'] == 1.0 and E.setting_model('N')['kckc_factor'] == 3.24
    assert all(E.setting_model(s)['p0'] is None and E.setting_model(s)['start'] == E.START for s in SETTINGS)
    # D1.8 differs from B in the KC-KC factor alone
    zb, zd = E.setting_model('B')['z'], E.setting_model('D1.8')['z']
    assert {k: v for k, v in zd.items() if k != 'kckc'} == pytest.approx({k: v for k, v in zb.items() if k != 'kckc'})
    monkeypatch.setattr(F, 'require_e135', lambda: dict(mode='table', rung='R1', outcome='a'))
    for s in ('B', 'D1.8', 'D5.8'):
        with pytest.raises(RuntimeError, match='table'):
            E.setting_model(s)
    assert E.setting_model('S')['arm'] == 'S_inhadd1000'
    with pytest.raises(ValueError):
        E.setting_model('F1000')


def test_model_context_is_e141s(monkeypatch):
    """Inside `model_context` a form's arm is E141's `arm_def` (S with E122's shuffled matrix, N with its APL-off
    factor, G with E136's A2 kwargs and the divisive claw reader), removed after; an A1-arm setting adds nothing."""
    from experiments import E141_kckc_rise_forms as E141
    mats = _plant_matrix(monkeypatch)
    monkeypatch.setattr(F, 'require_e135', lambda: dict(mode='search', rung=None, outcome='e'))
    before = set(F.ARMS)
    with E.model_context('S'):
        a = F.ARMS['S_inhadd1000']
        assert a.kws['_wKCKC'] is mats['SH'] and a.kws['pn_inhadd'] == pytest.approx(1000.0)
        assert a == E141.arm_def('S')
    with E.model_context('N'):
        assert F.off_extra_of('N_inhadd1000', dict(wKCKC_scale=32.4)) == pytest.approx(dict(wKCKC_scale=10.0))
        assert F.claw_reader_of('N_inhadd1000') is None
    with E.model_context('G'):
        assert F.ARMS['G_inhadd1000'].kws['apl_inh_divisive'] is True
        assert F.claw_reader_of('G_inhadd1000') is F.claw_inputs_divisive
    for s in ('B', 'D1.8', 'D5.8'):
        with E.model_context(s):
            assert set(F.ARMS) == before
    assert set(F.ARMS) == before
    with pytest.raises(RuntimeError):
        with E.model_context('S'):
            raise RuntimeError('inside')
    assert set(F.ARMS) == before


def _recording(monkeypatch, tmp_path):
    """E147's recording hold (E136's fake read pipeline, E77's hold and E83's simulator recorded), E122's matrices and
    E139's and E141's folders planted, and E134's build and run recorded: returns (hold calls, builds, runs)."""
    from experiments import E134_population_baseline as B
    from experiments import E139_normalization_ladder as E139
    from experiments import E141_kckc_rise_forms as E141
    from test_e147_reads import _recording_hold
    seen = _recording_hold(monkeypatch)
    _plant_matrix(monkeypatch)
    for mod, name in ((E139, 'e139'), (E141, 'e141')):
        monkeypatch.setattr(mod, 'out_dir', lambda name=name: tmp_path / name / 'res')
        monkeypatch.setattr(mod, 'read_dirs', lambda name=name: [tmp_path / name / 'loc'])
    out, built = _out_and_built()
    built.info = {'model': 'C2'}
    builds, runs = [], []

    def build_family(w, panel, params, orn=None, extra_kws=None):
        builds.append(dict(wiring=w, panel=panel, params=dict(params), orn=orn, extra_kws=dict(extra_kws or {})))
        return built
    monkeypatch.setattr(B, 'build_family', build_family)

    def run_stages(pt, b, p, poff, claw_reader=None):
        runs.append(dict(pt=pt, p=dict(p), poff=dict(poff), claw_reader=claw_reader))
        return out
    monkeypatch.setattr(B, 'run_stages', run_stages)
    return seen, builds, runs


def _pop_matrix(d):
    m = d.pop('_wKCKC', None)
    return None if m is None else float(m.to_numpy().sum())


@pytest.mark.parametrize('setting', SETTINGS)
def test_simulate_is_e139s_and_e141s_read(monkeypatch, tmp_path, setting):
    """For each setting on validation2's input from the held megamat point, `simulate` hands E77's hold, E83's simulator,
    E134's build and run exactly what E139's or E141's own `read_point` does (the same start and factors, targets,
    bracket, APL-off parameters, model kwargs with S's matrix, claw reader and parameters), so that the zero-deviation
    input fly can reproduce their saved reads; E136's ARMS is left as it was."""
    from experiments import E134_population_baseline as B
    from experiments import E139_normalization_ladder as E139
    from experiments import E141_kckc_rise_forms as E141
    seen, builds, runs = _recording(monkeypatch, tmp_path)
    before = set(F.ARMS)
    if setting == 'B':
        E139.read_point(E139.Point('B', 1000.0, 'validation2', 'P3'), 'x')
    else:
        E141.read_point(E141.Point(setting, 'validation2', 'P3'), 'x')
    s = E.simulate(setting, 'P3', B.panel_input('validation2'), {}, label='x')
    assert set(F.ARMS) == before
    assert len(seen) == len(builds) == len(runs) == 2
    ka, kb = (dict(k) for k in seen)
    assert ka.pop('label').startswith('E1') and kb.pop('label') == 'x'
    ba, bb = dict(ka.pop('built')[1]), dict(kb.pop('built')[1])
    assert ba.pop('orn') is bb.pop('orn')
    ea, eb = dict(ba.pop('extra_kws') or {}), dict(bb.pop('extra_kws') or {})
    assert _pop_matrix(ea) == _pop_matrix(eb) == (9.0 * 3.0 if setting == 'S' else None)
    assert ka == kb and ba == bb and ea == eb, setting
    fa, fb = (dict(b) for b in builds)
    assert fa.pop('orn') is fb.pop('orn')
    xa, xb = fa.pop('extra_kws'), fb.pop('extra_kws')
    assert _pop_matrix(xa) == _pop_matrix(xb) and xa == xb and fa == fb
    assert runs[0] == runs[1]
    # what the shared path gives, by setting
    p0 = kb['params']
    assert p0['wAPLPN_scale'] == pytest.approx(0.4 * 0.155) and eb['pn_inhadd'] == pytest.approx(1000.0)
    assert p0['wKCKC_scale'] == pytest.approx(26.0 * dict(B=1.0, G=1.0, S=3.24, N=3.24)
                                              .get(setting, 1.8 if setting == 'D1.8' else 5.832))
    assert kb['off_extra'] == (pytest.approx(dict(wKCKC_scale=26.0)) if setting == 'N' else None)
    assert kb['apl_bracket'] == (F.HOLD_RANGE_DIVISIVE_APL if setting == 'G' else F.HOLD_RANGE)
    assert runs[1]['claw_reader'] is (F.claw_inputs_divisive if setting == 'G' else None)
    assert ('apl_inh_divisive' in eb) == (setting == 'G') and ('kckc_off_factor' not in eb)
    assert s['arm'] == E.setting_model(setting)['arm'] and s['start'] == E.START and s['off_extra'] == kb['off_extra']
    assert s['pn']['pn_inhadd'] == pytest.approx(1000.0) and (s['e135'] is not None) == (setting in ('B', 'D1.8', 'D5.8'))


def test_simulate_refuses_a_run_that_differs(monkeypatch, tmp_path):
    from experiments import E134_population_baseline as B
    _recording(monkeypatch, tmp_path)
    out, _ = _out_and_built()
    bad = {c: dict(v) for c, v in out.items()}
    bad['off']['responses'] = bad['off']['responses'] * 0.0
    monkeypatch.setattr(B, 'run_stages', lambda pt, b, p, poff, claw_reader=None: bad)
    with pytest.raises(RuntimeError, match="hold's outputs"):
        E.simulate('N', 'P3', B.panel_input('validation2'), {})
    assert 'N_inhadd1000' not in F.ARMS


def test_lab_reading_sources(monkeypatch):
    """The reference of B is E139's read of B_inhadd1000, of the five others E141's read of <name>_inhadd1000, on
    validation2 and the wiring; FileNotFoundError where none is saved; `own_params` caches it (None where missing)."""
    from experiments import E139_normalization_ladder as E139
    from experiments import E141_kckc_rise_forms as E141
    asked = []

    def loader(exp):
        def load(pt, claw_after=False):
            asked.append((exp, pt.arm, pt.panel, pt.wiring))
            if pt.wiring == 'M3':
                return None
            out, _ = _out_and_built()
            return types.SimpleNamespace(info=dict(params=dict(P), params_off=dict(P, wAPLKC_scale=0.0)),
                                         conditions={c: dict(out[c]) for c in R.CONDITIONS})
        return load
    monkeypatch.setattr(E139, 'load_variant_run', loader('E139'))
    monkeypatch.setattr(E141, 'load_variant_run', loader('E141'))
    monkeypatch.setattr(E, '_OWN', {})
    r = E.lab_reading('B', 'P3')
    assert r['source'] == 'E139 B_inhadd1000_validation2_P3' and r['params'] == P and set(r['outputs']) == {'on', 'off'}
    assert E.lab_reading('S', 'P4')['source'] == 'E141 S_inhadd1000_validation2_P4'
    assert asked == [('E139', 'B_inhadd1000', 'validation2', 'P3'), ('E141', 'S_inhadd1000', 'validation2', 'P4')]
    with pytest.raises(FileNotFoundError):
        E.lab_reading('G', 'M3')
    assert E.own_params('G', 'M3') is None and E.own_params('N', 'P3')['source'] == 'E141 N_inhadd1000_validation2_P3'
    n = len(asked)
    E.own_params('N', 'P3')
    assert len(asked) == n


def test_saved_references_are_there():
    """The six settings' saved validation2 reads on P3 (the identity's references) load, locally or from the archive,
    with both conditions' outputs and the stage matrices (shared data; skipped where it is not reachable)."""
    from experiments import E141_kckc_rise_forms as E141
    if not (E141.archive_dir() / 'read').is_dir():
        pytest.skip('the model-output archive is not reachable')
    for s in SETTINGS:
        r = E.lab_reading(s, 'P3')
        assert r['run'].info['panel'] == 'validation2' and r['run'].info['wiring'] == 'P3'
        assert len(set(r['run'].conditions['on']) - {'responses', 'spike_counts'}) > 0
        assert r['params']['fixed_thr'] > 0 and r['outputs']['on'][1].shape == r['outputs']['off'][1].shape


def test_read_one_row_run_and_provenance(planted):
    pt = _pt()
    root, d = planted.res, M.run_dirs(pt.step, pt.setting, pt.input, pt.wiring, pt.fly)
    row = E.read_one(pt, 'hal', root, d)
    tag = 'D1.8_validation2_f3_P4'
    assert row['tag'] == tag and list(row)[:len(M.READ_COLUMNS)] == list(M.READ_COLUMNS)
    assert row['held'] and row['held'] == M.is_held(row) and row['held_counts'] and row['held_exact']
    assert (row['step'], row['setting'], row['input'], row['fly'], row['input_variant']) == (7, 'D1.8', 'validation2',
                                                                                              'f3', 'repro')
    assert row['thr_factor'] == 0.9 and row['hold_n_sims'] == 7 and row['pn_inhadd'] == 1000.0
    assert row['thr_vs_own'] == pytest.approx(40.0 / 50.0) and row['own_source'] == 'planted'
    assert row['arm'] == 'A1' and row['pn_mode'] == 'search' and row['queue_commit'] == 'q'
    assert (row['source_experiment'], row['source_variant'], row['form'], row['kckc_factor']) == (
        'E141', 'D1.8_inhadd1000', 'dose', pytest.approx(1.8))
    tab = pd.read_csv(root / 'reads_hal_hal.csv')
    assert list(tab.tag) == [tag] and list(tab.columns)[:len(M.READ_COLUMNS)] == list(M.READ_COLUMNS)
    assert list(M.reads_table().tag) == [tag]
    for dd in d:                                                        # local and the archive's twin
        run = R.load_step3_run(tag, dirs=[dd])
        assert (run.info['step'], run.info['setting'], run.info['input'], run.info['fly']) == (7, 'D1.8', 'validation2',
                                                                                               'f3')
        assert run.info['input_sha256'] == row['input_sha256'] and run.info['experiment'] == E.EXPERIMENT
        assert run.info['source_variant'] == 'D1.8_inhadd1000'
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


def test_form_row(planted):
    row = E.read_one(_pt(setting='N', fly='f0', wiring='M3'), 'hal', planted.res, E.dirs_of(_pt(setting='N')))
    assert row['arm'] == 'N_inhadd1000' and 'pn_mode' not in row and row['form'] == 'on_only'
    assert row['kckc_off_factor'] == 1.0 and row['source_experiment'] == 'E141' and row['form_arm'] == 'N'


def test_unheld_read_is_kept(planted, monkeypatch):
    monkeypatch.setattr(E, 'simulate', lambda s, w, orn, l, label='': _planted_sim(orn, miss=1, setting=s))
    pt = _pt(setting='G', fly='f5', wiring='M2')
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


def _all_identities(monkeypatch, failed=()):
    monkeypatch.setattr(E, 'require_identity', lambda: {s: s not in failed for s in SETTINGS})


def test_lanes_share_the_step_and_resume(planted, monkeypatch):
    _all_identities(monkeypatch)
    monkeypatch.setattr(R, 'save_step3_run', lambda *a, **k: [])         # the runs are not what this test reads
    s = E.part_reads(7, 'hal', max_reads=3)
    assert s['made_here'] == 3 and s['done_of_step'] == 3 and s['planned'] == 144
    assert planted.checked and all(lk['part'] == 'B' for lk in planted.checked)
    s = E.part_reads(7, 'hal-2', reverse=True, max_reads=2)
    assert s['made_here'] == 2
    pts = E.planned(7)
    tags = [E.tag_of(p) for p in pts]
    tab = M.reads_table()
    assert set(tab.tag) == set(tags[:3]) | set(tags[-2:]) and set(tab[tab.lane == 'hal-2'].tag) == set(tags[-2:])
    assert E.claim(tags[10], 'hal-3', planted.res)                     # a read held by a lane still running
    s = E.part_reads(7, 'hal', archive=False)
    assert s['made_here'] == 144 - 5 - 1 and s['unheld_here'] == [] and s['not_exact_here'] == []
    assert s['not_read_identity_failed'] == []
    assert len(planted.calls) == len(set(planted.calls)) == 143        # no read simulated twice
    assert set(M.reads_table().tag) == set(tags) - {tags[10]}
    key = [(p.setting, p.wiring, p.fly) for p in pts]
    assert planted.calls[:3] == key[:3] and planted.calls[3:5] == key[::-1][:2]
    assert [c[0] for c in planted.calls[:3]] == ['B'] * 3 and [c[0] for c in planted.calls[3:5]] == ['G'] * 2


def test_rows_are_what_the_score_reads(planted, monkeypatch):
    """disco's readers on the rows and runs this runner writes: every READ_COLUMNS column in every row and none empty
    (but the threads), the tags parsed (disco's `parse_tag`) into the rows' setting, input, fly and wiring, 'held'
    disco's `is_held`, every run found in disco's `run_dirs`, and every input_sha256 that of the input the read was
    given."""
    from experiments.E77_input_screen import frame_sha256
    _all_identities(monkeypatch)
    E.part_reads(7, 'hal', max_reads=4)
    E.part_reads(7, 'hal-2', reverse=True, max_reads=3)
    rows = M.reads_table()
    assert len(rows) == 7 and set(M.READ_COLUMNS) <= set(rows.columns)
    assert not rows[list(M.READ_COLUMNS)].drop(columns=['threads']).isna().any().any()
    assert {int(s) for s in rows.step} == {7} and set(rows.setting) == {'B', 'G'}
    for r in rows.to_dict('records'):
        assert M.parse_tag(r['tag']) == (r['setting'], r['input'], r['fly'], r['wiring'])
        assert bool(r['held']) == M.is_held(r)
        run = R.load_step3_run(r['tag'], dirs=M.run_dirs(int(r['step']), r['setting'], r['input'], r['wiring'], r['fly']))
        assert run.info['input_sha256'] == r['input_sha256'] == frame_sha256(planted.orn_of(r['fly']))
        assert r['source_variant'] == M.setting_source(r['setting'])[1]
    assert set(rows[rows.setting == 'G'].arm) == {'G_inhadd1000'} and set(rows[rows.setting == 'B'].arm) == {'A1'}


def test_points_are_the_locks():
    lock = _lock()
    E.check_lock_points(6, E.identity_points(), lock)
    E.check_lock_points(7, E.planned(7), lock)
    with pytest.raises(RuntimeError, match="lock's part_b"):
        E.check_lock_points(7, E.planned(7)[1:], lock)
    with pytest.raises(RuntimeError, match="lock's part_b"):
        E.check_lock_points(7, E.planned(7, reverse=True), lock)
    with pytest.raises(RuntimeError, match='no part_b points'):
        E.check_lock_points(7, E.planned(7), dict(part_b=dict(points={'6': _tags(6)})))


def test_lock_input_section():
    sec = _section()
    for lock in (dict(part_b=dict(input_flies=sec)), dict(part_b=dict(input_flies={'validation2': sec})),
                 dict(input_flies={'validation2': sec})):
        assert E.lock_input_section(lock) == sec
    with pytest.raises(RuntimeError, match="input frames"):
        E.lock_input_section(dict(part_b=dict(points={})))


def _plant_inputs(monkeypatch, labels=None):
    """atlas's validation2 input flies planted: a lab input, six flies whose deviations sum to 0, the zero-deviation
    input the lab's, atlas's identities passing."""
    from experiments import E150_input_flies as I
    from experiments.E77_input_screen import frame_sha256
    _, built = _out_and_built()
    lab = built.orn.astype(float)
    rng = np.random.default_rng(0)
    dev = rng.standard_normal((6,) + lab.shape)
    dev -= dev.mean(axis=0)
    labels = list(labels or M.input_fly_labels())
    flies = {f: lab + dev[i] for i, f in enumerate(M.input_fly_labels())}
    monkeypatch.setattr(I, 'lab_input', lambda panel: lab.copy())
    monkeypatch.setattr(I, 'zero_deviation_input', lambda panel: lab.copy())
    monkeypatch.setattr(I, 'input_flies', lambda panel: list(labels))
    monkeypatch.setattr(I, 'input_fly', lambda f, panel, variant='repro', F=None: flies[f].copy())
    monkeypatch.setattr(I, 'identities', lambda panels: {p: {'passed': True} for p in panels})
    return dict(inputs_sha256={f: frame_sha256(x) for f, x in flies.items()}, lab_input_sha256=frame_sha256(lab),
                zero_deviation_sha256=frame_sha256(lab))


def test_inputs_check_on_planted_flies(monkeypatch):
    """E150's runner's input checks on validation2, against the lock's frames in either place; a frame whose sha256 is
    not the lock's, or input flies that are not disco's, are refused; `input_of` gives atlas's frames."""
    from experiments.E77_input_screen import frame_sha256
    sec = _plant_inputs(monkeypatch)
    c = E.inputs_check()
    assert c['lab_sha256'] == c['zero_sha256'] and list(c['flies']) == list(M.input_fly_labels())
    for lock in (dict(part_b=dict(input_flies=sec)), dict(input_flies={'validation2': sec})):
        assert E.inputs_check(lock)['as_lock']
    bad = json.loads(json.dumps(sec))
    bad['inputs_sha256']['f2'] = '0' * 64
    with pytest.raises(RuntimeError, match="lock's 'input_flies'"):
        E.inputs_check(dict(part_b=dict(input_flies=bad)))
    assert frame_sha256(E.input_of('f2')) == sec['inputs_sha256']['f2']
    assert frame_sha256(E.input_of(M.IDENTITY_FLY)) == sec['lab_input_sha256']
    _plant_inputs(monkeypatch, labels=['f0', 'f1'])
    with pytest.raises(RuntimeError, match="disco's"):
        E.inputs_check()


def test_frozen_frames_are_e150s_locked_ones():
    """The real input flies (atlas's frozen frames of validation2) pass the input checks against E150's committed lock
    section of validation2 (shared data; skipped where the frames are not reachable)."""
    from experiments import E150_heldout_panels_calyx as E150
    from experiments import E150_input_flies as I
    if not (I.saved_inputs_path('validation2') / 'manifest.json').exists():
        pytest.skip("E150's frozen input frames are not reachable")
    sec = json.loads(E150.LOCK_COPY.read_text())['input_flies']['validation2']
    c = E.inputs_check(dict(part_b=dict(input_flies=sec)))
    assert c['as_lock'] and c['identities']['passed'] and len(c['flies']) == 6


# ---------------------------------------------------------------------------
# the identity

def _planted_reference(planted, monkeypatch, bad=None, bad_setting='S'):
    """The identities' reference: a planted saved run (as E139's and E141's reads are loaded), with `bad` 'count' a
    one-count difference in `bad_setting`'s APL-on spike counts or 'frame' a stage matrix its identity run lacks."""
    out, built = _out_and_built()
    R.save_step3_run('ref', out, built.meta, built.orn, dict(model='C2', wiring='P3', panel='validation2',
                                                            reading='read', params=dict(P), params_off=dict(P)),
                     [planted.loc / 'ref'])
    outputs = {c: (out[c]['responses'], out[c]['spike_counts']) for c in R.CONDITIONS}

    def ref_of(setting, wiring):
        run = R.load_step3_run('ref', dirs=[planted.loc / 'ref'])
        o = dict(outputs)
        if setting == bad_setting and bad == 'count':
            x = out['on']['spike_counts'].copy()
            x.iloc[0, 0] += 1
            o['on'] = (out['on']['responses'], x)
        if setting == bad_setting and bad == 'frame':
            run.conditions['on'] = dict(run.conditions['on'], extra_stage=run.conditions['on']['spike_counts'])
        return dict(params=dict(P), params_off=dict(P, wAPLKC_scale=0.0, wAPLPN_scale=0.0), run=run, outputs=o,
                    source=f'planted reference of {setting}')
    monkeypatch.setattr(E, 'lab_reading', ref_of)


def test_identity_on_planted_runs(planted, monkeypatch):
    """The six identity runs reproduce the planted references exactly (responses, spike counts and every stage matrix),
    are recorded and not read again; the reads then find every setting's identity exact."""
    _planted_reference(planted, monkeypatch)
    rec = E.part_identity('hal')
    assert list(rec) == [f'{s}_validation2_zero_P3' for s in SETTINGS]
    for r in rec.values():
        assert r['exact'] and set(r['counts'].values()) == {0} and r['n_frames'] > 0
        assert set(r['frames'].values()) == {0} and r['frames_missing'] == [] and r['params_max_rel_diff'] == 0.0
    assert planted.calls == [(s, 'P3', 'zero') for s in SETTINGS] and planted.checked
    assert E.require_identity() == {s: True for s in SETTINGS}
    assert (planted.res / 'identity' / 'identity_hal.json').exists()
    tab = M.reads_table()                                               # in the reads' table, step 6
    assert list(tab.input_variant) == ['zero'] * 6 and list(tab.step) == [6] * 6 and list(tab.fly) == ['zero'] * 6
    assert [M.parse_tag(t)[0] for t in tab.tag] == list(SETTINGS)
    assert all((planted.loc / 'step6' / s / 'validation2' / 'P3' / 'zero').is_dir() for s in SETTINGS)
    assert E.part_identity('hal') and len(planted.calls) == 6           # recorded: not read again


def test_identity_lanes_from_both_ends(planted, monkeypatch):
    _planted_reference(planted, monkeypatch)
    E.claim('B_validation2_zero_P3', 'hal-2', planted.res)              # another lane holds B
    rec = E.part_identity('hal', reverse=True)
    assert list(rec) == [f'{s}_validation2_zero_P3' for s in SETTINGS[::-1] if s != 'B']
    with pytest.raises(RuntimeError, match='no identity record'):
        E.require_identity()


@pytest.mark.parametrize('bad', ['count', 'frame'])
def test_identity_fails_for_one_setting(planted, monkeypatch, bad):
    """A failed identity is recorded and raised after every identity has run; the reads then leave that setting out (no
    class, the entry's (j)) and read the others."""
    _planted_reference(planted, monkeypatch, bad)
    with pytest.raises(RuntimeError, match='identity fails'):
        E.part_identity('hal')
    assert len(planted.calls) == 6
    ok = E.require_identity()
    assert ok == {s: s != 'S' for s in SETTINGS}
    monkeypatch.setattr(R, 'save_step3_run', lambda *a, **k: [])
    s = E.part_reads(7, 'hal', archive=False, max_reads=80)             # B, D1.8 and D5.8 (72), S left out, N's first 8
    assert s['not_read_identity_failed'] == ['S'] and s['made_here'] == 80
    assert [c[0] for c in planted.calls[6:]] == ['B'] * 24 + ['D1.8'] * 24 + ['D5.8'] * 24 + ['N'] * 8
    with pytest.raises(RuntimeError, match='identity fails'):            # recorded: compared again, not read again
        E.part_identity('hal')
    assert len(planted.calls) == 6 + 80


def test_reads_wait_for_the_identity(planted):
    with pytest.raises(RuntimeError, match='no identity record'):
        E.part_reads(7, 'hal', max_reads=1)
    assert planted.calls == []


def test_cli(monkeypatch):
    got = []
    monkeypatch.setattr(E, 'part_reads', lambda *a, **k: got.append(('reads', a)))
    monkeypatch.setattr(E, 'part_identity', lambda *a, **k: got.append(('identity', a)) or {})
    monkeypatch.setenv('OMP_NUM_THREADS', '1')
    monkeypatch.setenv('OMP_THREAD_LIMIT', '1')
    E.main(['--part', 'reads', '--step', '7', '--lane', 'hal', '--reverse', '--max-reads', '2'])
    E.main(['--part', 'reads', '--step', '7', '--lane', 'hal-2', '--no-archive'])
    E.main(['--part', 'identity', '--lane', 'hal', '--reverse'])
    assert got == [('reads', ('7', 'hal', True, False, 2, True)), ('reads', ('7', 'hal-2', False, False, None, False)),
                   ('identity', ('hal', False, True, True))]
    for bad in (['--part', 'reads', '--step', '6'], ['--part', 'reads']):
        with pytest.raises(SystemExit):
            E.main(bad)
