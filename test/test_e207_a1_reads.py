"""Tests of experiments/E207_a1_reads.py (step 2 of E207's amendment a1) on planted fits: a read's table is the kept fits'
rates, the permuted arm moves gains and weights together and leaves the others, E207's read path works in a1's folders and
is put back, lanes resume, the gate and the letters on planted errors, and the archive's rows. No model is built (its build,
hold and run are stand-ins) and nothing in the shared directory is read or written."""
import contextlib
import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from experiments import E135_antennal_lobe_dendrites as AL
from experiments import E207_a1_orn_ln_weights as A1
from experiments import E207_a1_reads as M
from experiments import E207_antennal_lobe_sensitivity as E207
from experiments import E208_antennal_lobe_terms as L8

SIZE = dict(n_glomeruli=12, n_input=9, n_shared=6, n_odors=17, n_pn_flies=7, n_trials=3)
FITTED = E207.NORMS['fitted']
CHOICE = dict(norm='family', rung='Wa', error=0.9, others=[], crosses_normalizations=True)
ARM = 'family-Wa'
SPREAD = dict(pn_dendrite=0.045, pn_bouton=0.015, kc_claw=0.017, kc_soma=0.057)


@pytest.fixture(scope='module')
def case():
    """A planted stage at the fitted model's normalization, and a1's record of a kept Wa on it: fits by fold and to all."""
    c = AL.planted_step1(SIZE, seed=3)
    st = c['stage']
    st = AL.PNStage(st.delta, pd.Series(st.spont, index=st.glomeruli), AL.StageParams(dt=0.0025))
    pop, gl, odors = c['pop'], list(c['lock']['glomeruli']), list(st.odors)
    c['lock']['folds'] = [odors[i::3] for i in range(3)]
    rng = np.random.default_rng(4)
    profile = {g: float(x) for g, x in zip(A1.input_names(st), np.exp(rng.normal(8.0, 0.8, 9)))}
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(A1, 'N_P', 9)
        mp.setattr(A1, 'N_V', 9)
        ctx = AL.Step1(st, pop, c['orn'], c['orn_partners'], c['partner_names'], c['lock'], n_boot=3,
                       readings=E207.READINGS, verbose=False)
        fits = json.loads(json.dumps(E207._js(A1.run_all_flies(A1.Fits(ctx, profile), 'family', 'Wa'))))
    at = AL.PNStage(st.delta, pd.Series(st.spont, index=st.glomeruli), st.sp.with_global(FITTED))
    return SimpleNamespace(stage=at, fits=fits, gl=gl, own=st, profile=profile)


def _row(arm, wiring='real'):
    return E207._row(2, arm, 'megamat', wiring)


# the table

def test_a_reads_table_is_the_kept_fits_rates(case, monkeypatch):
    st, gl, fits = case.stage, case.gl, case.fits
    monkeypatch.setattr(AL, 'clip_table', lambda tab, *a: (tab, dict(n_clipped=0)))
    tab, rec = M.read_table(st, CHOICE, fits, _row(ARM), gl)
    bare, seen = st.run(reading='preset'), []
    for k, f in fits.items():
        if k == 'all':
            continue
        # from the record's numbers alone, by E208's weights at the fitted power, on the stage the rung was fitted on
        w = dict(zip(st.glomeruli, L8.power_weights(case.profile, f['a'], st.glomeruli)))
        x = A1.run_pool(case.own, 'family', f['gains'], f['factor'], w, reading='preset') * f['scale']
        np.testing.assert_allclose(tab.loc[gl, f['held_out']], x.loc[gl, f['held_out']], rtol=1e-12)
        assert not np.allclose(tab.loc[gl, f['held_out']], bare.loc[gl, f['held_out']])
        seen += f['held_out']
        t = rec['terms'][k]
        assert (t['ln_inhsc'], t['pn_inhsc']) == (st.sp.ln_inhsc * f['factor'], E207.NORMS['family']['pn_inhsc'])
        assert t['gains'] == f['gains'] and t['weights'] == f['weights'] and t['a'] == f['a']
    assert sorted(seen) == sorted(st.odors) and set(rec['terms']) == {'0', '1', '2'}
    others = [g for g in st.glomeruli if g not in gl]
    pd.testing.assert_frame_equal(tab.loc[others], bare.loc[others], check_exact=True)
    assert rec['set_glomeruli'] == gl and rec['permuted'] is None and 'permuted_rule' not in rec


def test_a_reads_table_stays_in_the_stages_reach(case):
    st, gl = case.stage, case.gl
    fits = {k: dict(f, scale=50.0) for k, f in case.fits.items()}
    tab, rec = M.read_table(st, CHOICE, fits, _row(ARM), gl)
    lo, hi = st.rate_bounds()
    assert rec['clip']['n_clipped'] > 0 and (tab.loc[gl] < hi.loc[gl]).all().all() and (tab.loc[gl] > lo.loc[gl]).all().all()
    with pytest.raises(ValueError, match='megamat alone'):
        M.read_table(st, CHOICE, case.fits, dict(_row(ARM), panel='validation2'), gl)


def test_the_permuted_arm_moves_gains_and_weights_together(case, monkeypatch):
    st, gl, fits = case.stage, case.gl, case.fits
    tab, rec = M.read_table(st, CHOICE, fits, _row(f'{ARM}_perm'), gl)
    names = E207.permuted_names('real', gl)
    assert rec['permuted'] == names and not np.allclose(tab.loc[gl], M.read_table(st, CHOICE, fits, _row(ARM), gl)[0].loc[gl])
    f, t = fits['0'], rec['terms']['0']
    weighted = list(f['weights'])
    for g in gl:
        assert t['gains'][names[g]] == f['gains'][g] and t['weights'][names[g]] == f['weights'].get(g, 1.0)
    stay = [g for g in weighted if g not in gl]
    assert stay and all(t['weights'][g] == f['weights'][g] for g in stay)
    r = rec['permuted_rule']
    assert r['keep_their_weights'] == stay and 'before any read' in r['reason']
    kept = {g for g in st.glomeruli if names.get(g, g) == g}
    w = {g: fits['all']['weights'].get(g, 1.0) for g in st.glomeruli}
    share = r['share_of_weight_in_place']['all']
    assert np.isclose(share['of_the_pool'], sum(w[g] for g in kept) / sum(w.values()))
    assert np.isclose(share['of_the_weighted'], sum(w[g] for g in kept & set(weighted)) / sum(w[g] for g in weighted))
    monkeypatch.setattr(E207, 'permuted_names', lambda wiring, g: {x: x for x in g})
    same, one = M.read_table(st, CHOICE, fits, _row(f'{ARM}_perm'), gl)
    pd.testing.assert_frame_equal(same, M.read_table(st, CHOICE, fits, _row(ARM), gl)[0], check_exact=True)
    assert one['permuted_rule']['share_of_weight_in_place']['1'] == dict(of_the_weighted=1.0, of_the_pool=1.0)


# the lanes

@pytest.fixture
def dirs(tmp_path, monkeypatch):
    for k in ('results', 'local', 'shared'):
        monkeypatch.setitem(E207.DIRS, k, tmp_path / k)
    return tmp_path


@pytest.fixture
def ready(dirs, case, monkeypatch):
    """a1's records up to its score, with Wa kept, and both locks' stand-ins."""
    from experiments import E134_population_baseline as E134R
    from experiments import E142_imposed_calyx_runs as E142
    lock, e = dict(sha256='a1'), dict(sha256='e207', glomeruli=case.gl, stage_spreads=SPREAD, mixtures_panel={},
                                     panel_spreads={'/'.join(k): 0.05 for k in E207.PANEL_KEYS})
    monkeypatch.setattr(A1, 'require_lock', lambda check_git=True: (lock, e))
    monkeypatch.setattr(A1, 'require_ready', lambda part: (lock, e))
    monkeypatch.setattr(E207, 'dirty_files', lambda files: '')
    monkeypatch.setattr(E207, 'load_stage', lambda x: case.stage)
    monkeypatch.setattr(AL, 'require_e134_gate', lambda: None)
    monkeypatch.setattr(E134R, 'check_wirings', lambda: None)
    monkeypatch.setattr(E142, 'a1_point', lambda: dict(pn_kws=dict(FITTED), z={}))
    E207._write_json(A1.a1_dir() / 'score.json', dict(lock_sha256='a1', step2_choice=CHOICE, rules_differ=[],
                                                     readings_differ=['family_Wb'], outcome=dict(letter='step 2')))
    E207._write_json(A1.piece_path(E207.Piece('family', 'Wa', 'all')), dict(lock_sha256='a1', fits=case.fits))
    return dirs


@pytest.fixture
def stand_ins(case, monkeypatch):
    """The model's build, hold and run replaced, as in E207's own test; what each read was given, by its label."""
    from experiments import E142_imposed_calyx_runs as E142
    from kcq import stage_readings as R
    st, orn = case.stage, case.stage.delta.copy()
    given = {}
    p0 = dict(fixed_thr=1.0, **{n: 2.0 for n in E142.FACTOR_PARAMS.values()})
    x = pd.DataFrame(np.eye(17), columns=st.odors)

    def hold(wiring, panel, extra, point, label):
        given[label] = extra
        h = dict(params=p0, params_off=p0, thr_factor=1.0, apl_factor=1.0, at_bound_thr=False, at_bound_apl=False, n_sims=3)
        return dict(hold=h, p0=p0, kws=dict(point['pn_kws'], **extra), targets=(9, 5, 0.2, 0.1))

    def save(tag, *a, dirs=None):
        info = next(d for d in a if isinstance(d, dict) and 'lock_sha256' in d)
        for d in dirs or a[-1]:
            E207._write_json(d / f'{tag}_run.json', info)
    for mod, name, f in (
            (E142, 'a1_stage', lambda *a: (st, dict(sim=None, identity=dict(ok=True)))),
            (E142, 'a1_identity', lambda *a: dict(exact=True)), (E142, 'hold_a1', hold), (AL, 'panel_orn', lambda p: orn),
            (AL, '_build', lambda *a: SimpleNamespace(stages=['pn'], orn=orn, meta={})),
            (AL, '_run', lambda *a: {c: dict(responses=x, spike_counts=x) for c in ('on', 'off')}),
            (AL, '_hold_identity', lambda *a: dict(exact=True)),
            (AL, 'run_pn_check', lambda *a, **k: dict(max_abs_diff_set=0.0, max_abs_diff_unset=0.0)),
            (AL, 'e134_pn_rates', lambda c: None), (AL, 'imposed_run_check', lambda *a: dict(max_abs_diff_hz=0.0)),
            (AL, 'save_point', save), (R, 'save_step3_run', save), (E207.H, 'model_provenance', lambda **k: {})):
        monkeypatch.setattr(mod, name, f)
    return given


def test_e207_is_put_back(dirs):
    before = {k: getattr(E207, k) for k in ('LABEL', 'SCRIPT', 'read_table', 'read_dirs')}
    own = E207.out_dir()
    with pytest.raises(KeyError):
        with M.as_a1():
            assert E207.out_dir() == own / 'a1' and E207.read_table is M.read_table and E207.SCRIPT == M.SCRIPT
            assert E207.read_dirs() == [dirs / 'local' / M.READS]
            raise KeyError
    assert {k: getattr(E207, k) for k in before} == before and E207.out_dir() == own


def test_lanes_read_resume_and_record(ready, case, stand_ins, monkeypatch, capsys):
    from experiments import E142_imposed_calyx_runs as E142
    tags = [f'megamat_{a}_{w}' for w in ('real', 'M1') for a in ('base', ARM, f'{ARM}_perm')]
    assert [r['read'] for r in M.part_list()] == tags
    assert M.part_read('h-1', tags=tags[:2]) == 2
    # a read that fails gives its claim back, and another lane's claim is left alone
    good = E142.hold_a1
    monkeypatch.setattr(E142, 'hold_a1', lambda *a: 1 / 0)
    with pytest.raises(ZeroDivisionError):
        M.part_read('h-1')
    monkeypatch.setattr(E142, 'hold_a1', good)
    with M.as_a1():
        assert E207._claim(tags[3], 'h-9')
    assert [r['state'] for r in M.part_list()] == ['done', 'done', 'open', 'claimed', 'open', 'open']
    assert M.part_read('h-2') == 3 and M.part_read('h-1') == 0
    assert M.part_read('h-1', reclaim=True) == 1 and {r['state'] for r in M.part_list()} == {'done'}
    a1 = E207.out_dir() / 'a1'
    assert A1.a1_dir() == a1 and not (a1 / 'a1').exists() and not list(E207.out_dir().glob('runs_*'))
    runs = pd.concat([pd.read_csv(p) for p in a1.glob('runs_*.csv')]).set_index('tag')
    assert sorted(runs.index) == sorted(tags) and (runs.lock_core_sha256 == E207.lock_core_sha(A1.require_lock()[1])).all()
    for t in tags:
        lane = runs.lane[t]
        prov = json.loads((a1 / f'provenance_reads_{E207._host()}_{lane}.json').read_text())
        r = prov['reads'][t]
        assert prov['script'] == M.SCRIPT and r['info']['lock_sha256'] == 'a1'
        assert (ready / 'local' / M.READS / f'{t}_run.json').exists()
        imposed = stand_ins[f'E207 a1 {t}'].get('pn_rates')
        if '_base_' in t:
            assert imposed is None
            continue
        want, _ = M.read_table(case.stage, CHOICE, case.fits, _row(runs.arm[t], runs.wiring[t]), case.gl)
        assert sorted(imposed.index[imposed.notna().any(axis=1)]) == sorted(case.gl)
        np.testing.assert_allclose(imposed.loc[case.gl], want.loc[case.gl])
        assert ('before any read' in json.dumps(r['table'])) == t.split('_')[-2].startswith('perm')
    v = M.part_variants()
    assert list(pd.read_csv(a1 / 'variants.csv').subdir.unique()) == [M.READS] and 'fixed_thr' in v and len(v) == 6
    terms = json.loads(v.set_index('tag').pn_terms[tags[1]])
    assert terms['0']['gains'] == case.fits['0']['gains'] and v.pn_terms.isna().sum() == 2


def test_no_read_without_a_kept_weighting(ready, stand_ins):
    p = A1.a1_dir() / 'score.json'
    s = json.loads(p.read_text())
    for change in (dict(step2_choice=None), dict(lock_sha256='another')):
        E207._write_json(p, dict(s, **change))
        assert M.part_read('h-1') == 0 and M.part_list() == [] and not stand_ins
    with pytest.raises(RuntimeError, match='no step 2'):
        M.part_score2()
    E207._write_json(p, dict(s, step2_choice=dict(CHOICE, rung='G1')))
    with pytest.raises(RuntimeError, match='not a kept weighting'):
        M.part_read('h-1')


# the gate

@pytest.mark.parametrize('fall, rise, read, letter, passes', [
    ((0.07, 0.07), 0.0, True, None, True), ((0.10, 0.03), 0.0, True, None, True), ((0.05, 0.05), 0.0, True, 'c', False),
    ((0.07, 0.07), 0.016, True, 'c', False), ((0.07, 0.07), 0.0, False, None, None)])
def test_the_gate_on_planted_errors(ready, monkeypatch, fall, rise, read, letter, passes):
    """The arm's stage error lower than the base's by `fall` on the two wirings and its boutons' higher by `rise`; the
    permuted arm lower by 0.02. Where `read` is False a read of the arm is missing."""
    from experiments import E139_normalization_ladder as E139
    base = dict(stage=0.9, **{s: 0.8 for s in E207.STAGES})

    def errors(F, names, wirings, half):
        x = {'base': {w: dict(base) for w in wirings}, f'{ARM}_perm': {w: dict(base, stage=0.88) for w in wirings}}
        if read:
            x[ARM] = {w: dict(base, stage=0.9 - f, pn_bouton=0.8 + rise) for w, f in zip(wirings, fall)}
        return x if tuple(wirings) == E207.STEP2_WIRINGS else {}
    F = SimpleNamespace(VARIANT_LOADERS={}, paths=lambda out: contextlib.nullcontext(),
                        score_panels=lambda *a, **k: [], load_read=lambda pt: None, ReadPoint=lambda *a: a)
    F.register_variant = F.VARIANT_LOADERS.__setitem__
    monkeypatch.setattr(E139, 'e136', lambda: contextlib.nullcontext(F))
    monkeypatch.setattr(E207, 'megamat_errors', errors)
    rec = M.part_score2()
    gate = rec['step2']['held']['gate']
    assert gate['passes'] is passes and rec['outcome']['letter'] == letter and not F.VARIANT_LOADERS
    if letter is None:
        assert rec['outcome']['waits_for'] == ('step 3' if read else 'step 2')
    if read:
        assert np.isclose(gate['change'], -np.mean(fall)) and gate['stages_worse'] == (['pn_bouton'] if rise else [])
        assert np.isclose(rec['step2']['held']['permuted']['change'], -0.02) and gate['near_tie'] == (fall[0] != fall[1])
    saved = json.loads((A1.a1_dir() / 'score2.json').read_text())
    assert saved['to_name']['crosses_normalizations'] is True and saved['lock_sha256'] == 'a1' and saved['script'] == M.SCRIPT
    assert set(saved['permuted_arm']) == {'real', 'M1'} and saved['permuted_arm']['M1']['reason'] == M.PERMUTED_RULE['reason']
    assert 0 < saved['permuted_arm']['real']['share_of_weight_in_place']['all']['of_the_weighted'] < 1


def test_a_run_of_another_lock_is_not_scored(monkeypatch):
    run = SimpleNamespace(tag='t', info=dict(lock_sha256='another'))
    monkeypatch.setattr(E207, 'loader', lambda arm, e: lambda pt, claw_after=False: run if pt == 'there' else None)
    load = M.loader(ARM, dict(sha256='a1'), {})
    assert load('missing') is None
    with pytest.raises(RuntimeError, match='another lock'):
        load('there')
    run.info['lock_sha256'] = 'a1'
    assert load('there') is run


def test_archive_and_command_line():
    from archive_tools import archive_model_outputs as A
    assert A.PARAMS_TABLES[E207.EXPERIMENT] == ('a1/variants.csv',) and f'{M.READS}/' in A.IN_PLACE[E207.EXPERIMENT]
    for c in ('tag', 'variant', 'part', 'subdir', 'panel', 'arm', 'wiring', 'model', 'kind', 'pn_inhadd', 'pn_inhsc',
              'pn_terms', 'fixed_thr', 'wAPLKC_scale', 'off_fixed_thr', 'table_sha256'):
        assert c in A.PARAM_COLS, c
    with pytest.raises(SystemExit):
        M.main(['--part', 'read'])
