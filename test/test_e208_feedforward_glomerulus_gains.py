"""Tests of experiments/E208_feedforward_glomerulus_gains.py (E208, parameters by glomerulus along the feedforward path),
on planted wirings, PN stages, maps and files: the two feedforward sites (factors of 1 leave the wiring and the table of PN
rates as they are, a factor moves its own glomerulus alone), the registry (an antennal-lobe term joins it and is fitted with
no other change), any APL units with any map, the design read from the lock (its checks, the sites taken out, amendments),
the draft lock that no read runs under, the committed-code check, the read list (budgets, cap), the lanes, the folds, the
deals, the settings of a map, the breadth weighting and the changed bases (whose defaults are the present fits), the
gates and the stop rule, the classes and the order of the outcomes, and the whole advance on a planted linear
model. No model is run."""
import json
import subprocess

import numpy as np
import pandas as pd
import pytest

from experiments import E190_glomerulus_apl_site_fits as M
from experiments import E191_apl_output_maps as N
from experiments import E208_feedforward_glomerulus_gains as E

FREE = ['A', 'B', 'C', 'D', 'E', 'F']
MEGAMAT = ['2h', 'IaA', 'pa', '2-but', 'eb', 'ep', '6al', 't2h', '1-8ol', '1-5ol', '1-6ol', 'benz', 'ms', 'aa', 'va', 'Lin',
           'B-cit']


@pytest.fixture(autouse=True)
def no_simulation(monkeypatch, tmp_path):
    """No test here runs the model (the simulator builders raise); the results folders are temporary ones, the registry
    and the caches are put back."""
    from experiments import E134_population_baseline as B
    from experiments import E163_claw_forms as E163
    from experiments import E83_cross_wiring_fit as E83
    from pyolfsysm import mb_model as PM

    def refuse(*a, **k):
        raise RuntimeError('a test reached a model simulation')
    for mod, name in ((E83, 'build_simulator'), (E83, 'wiring_parts'), (B, 'build_family'), (E163, 'build_model'),
                      (PM, 'make_fixed_param_kc_simulator')):
        monkeypatch.setattr(mod, name, refuse)
    for mod in (M, E):
        monkeypatch.setitem(mod.DIRS, 'results', tmp_path / mod.__name__ / 'results')
        monkeypatch.setitem(mod.DIRS, 'local', tmp_path / mod.__name__ / 'local')
    monkeypatch.setattr(M, 'free_glomeruli', lambda: list(FREE))
    monkeypatch.setattr(E, '_FRAMES', {})
    monkeypatch.setattr(E, '_STAGES', {})
    monkeypatch.setattr(E, 'SITES', dict(E.SITES))


APL5 = ['aplbouton', 'boutonapl', 'aplkc', 'aplclaw', 'kcapl']
MAPS12 = [f'A1-{m}-{s}' for m in ('P2', 'P4', 'S', 'D') for s in ('c', 'b', 'cb')]
# the entry of 2026-12-31 10:42 as a design (the lock's own may be another)
DESIGN = dict(
    spec={'note': 'n', 'from': 'a', 'to': 'b'}, read_cap=3600, sites_off=[],
    cells=dict(K=['pnkc'], P=['ornpn'], KP=['pnkc', 'ornpn'], KP5=['pnkc', 'ornpn', *APL5]),
    steps=[dict(id='0', kind='identities', sites=['pnkc', 'ornpn', 'own'], budget=6),
           dict(id='1', kind='maps', sites=['pnkc', 'ornpn'], form='A1', budget=300),
           dict(id='2', kind='fits', fits=[dict(cell=c, form='A1') for c in ('K', 'P', 'KP')], tests='3', budget=600),
           dict(id='3', kind='tests', budget=700),
           dict(id='4', kind='fits', fits=[dict(cell='KP5', form='A1')], tests='4', budget=1200,
                when=dict(step='2', fall_at_least=0.043)),
           dict(id='5', kind='cross', of='2', forms=['A1L0', 'A1G', 'A1ZQ4', *MAPS12], budget=80),
           dict(id='6', kind='panels', of=['2', '4'], panels=['validation2', 'apl16', 'mixtures'], budget=120)],
    stop=dict(step='2', fall_over=0.063, closes=['3', '4', '5', '6']))


def _design(**kw):
    return dict(json.loads(json.dumps(DESIGN)), **kw)


# ---------------------------------------------------------------------------
# the feedforward sites

def _wiring():
    cols = pd.MultiIndex.from_arrays([['A', 'A', 'B', 'B', 'C', 'D'], list(range(10, 16)), list(range(6))],
                                     names=['glomerulus', 'pn_id', 'bouton_id'])
    idx = pd.MultiIndex.from_arrays([[1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6], list(range(12))], names=['kc_id', 'claw_id'])
    a = np.zeros((12, 6))
    a[np.arange(12), [0, 2, 4, 1, 3, 5, 0, 2, 2, 3, 4, 5]] = np.linspace(0.3, 2.0, 12)
    return pd.DataFrame(a, index=idx, columns=cols)


def _stage(seed=3):
    from experiments import E135_antennal_lobe_dendrites as E135
    rng = np.random.default_rng(seed)
    gl, od = [*FREE, 'Z'], [f'o{i}' for i in range(5)]
    delta = pd.DataFrame(rng.uniform(-3, 90, (7, 5)), index=gl, columns=od)
    delta.loc['Z'] = 0.0
    return E135.PNStage(delta, pd.Series(rng.uniform(2, 12, 7), index=gl))


def test_factors_of_one_leave_both_inputs_unchanged():
    W = _wiring()
    ones = E.SITES['pnkc'].values({g: 0.0 for g in FREE})
    assert set(ones.values()) == {1.0}
    pd.testing.assert_frame_equal(E.scale_wiring(W, ones), W, check_exact=True)
    st = _stage()
    own, rec = E.pn_table(st)
    pd.testing.assert_frame_equal(own, st.run(reading='preset'), check_exact=True)
    assert rec['clip'] is None
    t, rec = E.pn_table(st, {'ornpn': ones})
    pd.testing.assert_frame_equal(t, own, check_exact=True)
    assert rec['n_at_own'] == t.size


def test_a_factor_moves_its_own_glomerulus_alone():
    W = _wiring()
    out = E.SITES['pnkc'].apply(W, E.SITES['pnkc'].values({'B': np.log(2.0)}))
    b = W.columns.get_level_values('glomerulus') == 'B'
    np.testing.assert_allclose(out.to_numpy()[:, b], 2 * W.to_numpy()[:, b], rtol=1e-12)
    np.testing.assert_array_equal(out.to_numpy()[:, ~b], W.to_numpy()[:, ~b])
    st = _stage()
    own = E.pn_table(st)[0]
    up, down = (E.pn_table(st, {'ornpn': {'B': f}})[0] for f in (2.0, 0.5))
    rest = [g for g in own.index if g != 'B']
    for t in (up, down):
        pd.testing.assert_frame_equal(t.loc[rest], own.loc[rest], check_exact=True)
    strong = st.delta.loc['B'] > 20
    assert (up.loc['B'][strong] > own.loc['B'][strong]).all() and (down.loc['B'][strong] < own.loc['B'][strong]).all()


def test_a_table_stays_inside_what_the_pn_reaches():
    st = _stage()
    t, rec = E.pn_table(st, {'ornpn': {g: 4.0 for g in FREE}})
    lo, hi = st.rate_bounds()
    assert (t.to_numpy() <= hi.to_numpy()).all() and (t.to_numpy() >= lo.to_numpy()).all()
    assert set(rec['clip']) >= {'n_clipped', 'share_clipped'}


# ---------------------------------------------------------------------------
# the registry and the forms

def _lateral_site(**kw):
    """A made-up antennal-lobe term with two parameters: a value on the stage's global normalization."""
    def apply(terms, values, stage):
        terms.params['pn_inhsc'] = stage.sp.pn_inhsc * (1 + values['early'] + 2 * values['late'])
    d = dict(name='testal', words='a made-up term', enters='pn', params=lambda: ('early', 'late'), link='value',
             bounds=(0.0, 0.5), doses=(0.2,), by_glomerulus=False, apply=apply)
    return E.Site(**dict(d, **kw))


def test_the_registry_holds_the_sites_and_refuses_a_bad_one():
    glom = [s for s in E.SITES.values() if s.by_glomerulus]
    assert {s.name for s in glom} == {'pnkc', 'ornpn', *M.SITES}
    assert {s.name: s.enters for s in E.SITES.values() if s not in glom} == dict(mapn='map', mapcap='map', mapthr='map',
                                                                              breadthk='breadth')
    assert {E.SITES[s].enters for s in M.SITES} == {'apl'} and E.SITES['ornpn'].enters == 'pn'
    for s in glom:
        r = s.record()
        assert r['n_params'] == len(FREE) and s.scale == 1.0 and s.value(0.0) == 1.0
    for bad in (dict(name='test al'), dict(enters='soma'), dict(bounds=(0.1, 0.5)), dict(doses=()), dict(apply=None),
                dict(enters='apl', apply=None), dict(link='power')):
        with pytest.raises(ValueError):
            E.register_site(_lateral_site(**bad))
    s = E.register_site(_lateral_site())
    assert s.value(0.0) == 0.0 and s.scale == pytest.approx(0.5 / np.log(4)) and s.record()['n_params'] == 2


def test_antennal_lobe_sites_share_one_run_of_the_stage():
    E.register_site(_lateral_site())
    st = _stage()
    own = E.pn_table(st)[0]
    pd.testing.assert_frame_equal(E.pn_table(st, {'testal': {'early': 0.0, 'late': 0.0}})[0], own, check_exact=True)
    both = E.pn_table(st, {'ornpn': {'A': 2.0}, 'testal': {'early': 0.1, 'late': 0.1}})[0]
    from experiments import E135_antennal_lobe_dendrites as E135
    want = st.run(params={'pn_inhsc': st.sp.pn_inhsc * 1.3}, terms=E135.Terms(gains={'A': 2.0}), reading='preset')
    lo, hi = st.rate_bounds()
    ok = (want > lo + 1) & (want < hi - 1)
    np.testing.assert_allclose(both.to_numpy()[ok.to_numpy()], want.to_numpy()[ok.to_numpy()], atol=1e-8)
    with pytest.raises(ValueError):
        E.pn_table(st, {'pnkc': {'A': 2.0}})


def test_a_layer_of_its_own_takes_the_runner():
    seen = {}

    def apply(terms, values, stage):
        terms.extra['sens'] = dict(values)
        terms.runner = lambda stage, t: (seen.update(t.extra, gains=t.gains), stage.run(reading='preset') + 1.0)[1]
    E.register_site(E.Site('sens', 'made up', 'pn', lambda: list(FREE), apply=apply))
    st = _stage()
    t = E.pn_table(st, {'ornpn': {'A': 2.0}, 'sens': {'B': 3.0}})[0]
    assert seen == dict(sens={'B': 3.0}, gains={'A': 2.0})
    assert (t.to_numpy() >= E.pn_table(st)[0].to_numpy()).all()


def test_any_units_take_any_map():
    n = 0
    for u in E.APL_UNITS:
        for arm in (N.LINEAR, *N.ARMS):
            f = E.Form(u, arm)
            assert E.form_of(f.name) == f and f.name.isascii() and f.words
            assert (f.reference_form is not None) == (arm in N.CURVE_ARMS)
            n += 1
    assert n == 4 * 16 and E.form_of('A1') == E.Form() and E.form_of('A1G-D-cb') == E.Form('G', 'D-cb')
    assert E.form_of('A1L0-P4-c').reference_form == 'A1L0'
    for bad in ('F', 'A1X', 'A1-P9-c', 'A1-base', 'A1-', 'L0'):
        with pytest.raises(ValueError):
            E.form_of(bad)


def test_tags_labels_and_the_box():
    assert E.read_tag('A1', E.map_label('pnkc', 'DM2', 0.5), 'megamat', 'real') == 'A1-E208m-pnkc-DM2-x0p5_megamat_real'
    with pytest.raises(ValueError):
        E.read_tag('A1', 'E208_x', 'megamat', 'real')
    E.register_site(_lateral_site())
    names = ['pnkc:A', 'pnkc:B', 'testal:early', 'testal:late']
    CM = _cm(names)
    u = E.inside_box(CM, [9.0, -0.5, -1.0, 9.0])
    np.testing.assert_allclose(u, [E.S_MAX, -0.5, 0.0, E.S_MAX])
    co = E.split_coords(names, u)
    assert co['pnkc'] == {'A': E.S_MAX, 'B': -0.5} and co['testal'] == {'late': pytest.approx(0.5)}
    assert E.at_ends(names, u).tolist() == [True, False, False, True]


def _cm(names, A=None, r0=None, odors=None, stages=('kc_soma',)):
    n = len(r0) if r0 is not None else 4
    return M.CellMap(cell='X', context='A1', names=list(names), to_gains=np.eye(len(names)),
                     A=np.zeros((n, len(names))) if A is None else A, r0=np.ones(n) if r0 is None else r0, r0_perm={},
                     odors=odors or [(f'o{i}',) for i in range(n)], stage=np.array(['kc_soma'] * n), stages=stages)


# ---------------------------------------------------------------------------
# the design and the lock

def test_the_committed_locks_design_holds_and_its_reads_follow_from_it():
    lock = json.loads(E.LOCK_COPY.read_text())
    d = E.design_of(lock)
    assert lock['status'] in ('draft', 'final') and lock['bars']['megamat'] == E.BAR
    assert [f['fit'] for f in lock['planned']['fits']] == [f.fit for f in E.planned_fits(E.check_design(lock['design']))]
    assert set(lock['sites']) <= set(E.SITES) and int(d['read_cap']) > 0


def test_nothing_runs_under_a_draft(monkeypatch, tmp_path):
    p = tmp_path / 'lock.json'
    p.write_text(json.dumps(dict(status='draft', design=_design())))
    monkeypatch.setattr(E, 'LOCK_COPY', p)
    for f in (E.part_advance, E.part_identity, lambda: E.part_read('t-1'), lambda: E.copy_lock(check_git=False),
              lambda: E.require_lock(check_git=False), E.part_score):
        with pytest.raises(PermissionError):
            f()
    with pytest.raises(PermissionError, match='draft'):
        E.require_lock(check_git=False)
    with pytest.raises(RuntimeError, match='draft'):
        E.main(['--part', 'amend', '--changes', '{"sites_off": ["ornpn"]}', '--why', 'x'])
    with pytest.raises(SystemExit):
        E.main(['--part', 'read'])
    assert not list(E.out_dir().glob('*.json'))


def test_the_designs_fits_maps_and_identities():
    d = E.check_design(_design())
    assert [(f.fit, f.step, f.tests) for f in E.planned_fits(d)] == [('K', '2', '3'), ('P', '2', '3'), ('KP', '2', '3'),
                                                                     ('KP5', '4', '4')]
    assert len(E.planned_maps(d)) == 2 * len(FREE) * 2 * 2
    assert E.identities_wanted(d) == ('pnkc@real', 'ornpn@real', 'own@real', 'pnkc@M1', 'ornpn@M1', 'own@M1')
    assert int(d['read_cap']) == 3600


def test_the_orn_pn_site_comes_out_by_the_locks_setting():
    d = E.check_design(_design(sites_off=['ornpn']))
    fits = E.planned_fits(d)
    assert [(f.fit, f.sites) for f in fits] == [('K', ('pnkc',)), ('KP5-without-ornpn', ('pnkc', *M.SITES))]
    assert {r['site'] for r in E.planned_maps(d)} == {'pnkc'}
    assert E.identities_wanted(d) == ('pnkc@real', 'pnkc@M1')
    assert not E.row_open(dict(sites='pnkc ornpn'), d)[0] and E.row_open(dict(sites='pnkc'), d)[0]
    d = E.check_design(_design(sites_off=['pnkc']))
    assert [f.sites for f in E.planned_fits(d)][0] == ('ornpn',) and 'own@real' in E.identities_wanted(d)


def test_a_wrong_design_is_refused():
    E.register_site(_lateral_site())
    ok = _design()
    steps = {s['id']: s for s in ok['steps']}

    def with_step(i, **kw):
        return _design(steps=[dict(s, **kw) if s['id'] == i else s for s in ok['steps']])
    bad = [_design(cells=dict(ok['cells'], X=['nosite'])), _design(cells=dict(ok['cells'], X=[])),
           with_step('2', fits=[dict(cell='nocell')]), with_step('2', fits=[dict(cell='K', form='A1-P9-c')]),
           with_step('4', when=dict(step='6', fall_over=0.1)), with_step('6', panels=['megamat2']),
           with_step('5', of='1'), with_step('3', kind='nokind'), with_step('2', tests='9'),
           _design(sites_off=['nosite']), _design(stop=dict(step='2', closes=['3'])),
           _design(steps=ok['steps'] + [steps['3']])]
    for d in bad:
        with pytest.raises((ValueError, KeyError)):
            E.check_design(d)
    E.check_design(_design(cells=dict(ok['cells'], X=['pnkc', 'testal'])))


def _final_lock(monkeypatch, tmp_path, design=None):
    """A final lock in temporary files, its derived parts planted."""
    monkeypatch.setattr(E, 'entry_text', lambda spec: 'the entry\n')
    monkeypatch.setattr(E, 'standing_bars', lambda: dict(megamat=E.BAR, stages_all_views={}, stages={}))
    monkeypatch.setattr(M, 'e184_lock', lambda: dict(sha256='x'))
    monkeypatch.setattr(M, '_megamat_odors', lambda: list(MEGAMAT))
    p = tmp_path / 'E208_lock.json'
    p.write_text(json.dumps(dict(status='draft', design=design or _design())))
    monkeypatch.setattr(E, 'LOCK_COPY', p)
    E.write_lock(final=True)
    return p


def test_a_final_lock_amendments_and_the_second_copy(monkeypatch, tmp_path):
    p = _final_lock(monkeypatch, tmp_path)
    with pytest.raises(PermissionError, match='copy-lock'):
        E.require_lock(check_git=False)
    E.copy_lock(check_git=False)
    lock = E.require_lock(check_git=False)
    assert lock['design']['sites_off'] == [] and len(lock['reads']['maps']) == 48
    with pytest.raises(RuntimeError, match='final'):
        E.write_lock()
    before = json.loads(p.read_text())
    with pytest.raises(ValueError):
        E.write_amendment({'sites_off': ['ornpn']}, ' ')
    with pytest.raises(ValueError):
        E.write_amendment({'stop': {}}, 'not a thing an amendment changes')
    E.write_amendment({'sites_off': ['ornpn']}, 'Tom took it out')
    after = json.loads(p.read_text())
    assert {k: after[k] for k in before} == before and len(M.amendments_of(after)) == 1
    with pytest.raises(PermissionError, match='copy-lock'):
        E.require_lock(check_git=False)                                 # the shared copy is behind
    E.copy_lock(check_git=False)
    assert E.require_lock(check_git=False)['design']['sites_off'] == ['ornpn']
    p.write_text(json.dumps(before, indent=1) + '\n')
    assert E.require_lock(check_git=False)['design']['sites_off'] == ['ornpn']      # a lane at the older commit
    p.write_text(E.lock_path().read_text())
    E.write_amendment({'steps': [dict(id='7', kind='fits', fits=[dict(cell='K', form='A1G')], tests='7', budget=300)]},
                      'a fit in a form')
    E.copy_lock(check_git=False)
    d = E.require_lock(check_git=False)['design']
    assert [f.fit for f in E.planned_fits(d)] == ['K', 'KP5-without-ornpn', 'A1G-K']
    with pytest.raises(ValueError):
        E.write_amendment({'steps': [dict(id='2', kind='tests', budget=1)]}, 'a step changed')
    p.write_text(json.dumps(dict(json.loads(p.read_text()), base='another')))
    with pytest.raises(PermissionError):
        E.require_lock(check_git=False)


def test_a_site_changed_in_the_code_is_refused_under_the_lock(monkeypatch, tmp_path):
    import dataclasses
    _final_lock(monkeypatch, tmp_path)
    E.copy_lock(check_git=False)
    E.SITES['pnkc'] = dataclasses.replace(E.SITES['pnkc'], doses=(3.0, 0.5))
    with pytest.raises(PermissionError, match='pnkc'):
        E.require_lock(check_git=False)
    E.SITES['pnkc'] = dataclasses.replace(E.SITES['pnkc'], doses=(2.0, 0.5))
    E.register_site(_lateral_site())
    E.write_amendment(dict(cells=dict(KL=['pnkc', 'testal'])), 'a term joins')          # a site that an amendment brings
    E.copy_lock(check_git=False)
    assert E.require_lock(check_git=False)['design']['cells']['KL'] == ['pnkc', 'testal']
    E.register_site(_lateral_site(bounds=(0.0, 0.7)))
    with pytest.raises(PermissionError, match='testal'):
        E.require_lock(check_git=False)


def test_the_identities_state_follows_the_lock_and_the_design():
    lock = dict(sha256='s', design=_design())
    want = E.identities_wanted(lock['design'])
    rec = {k: dict(exact=True, lock_sha256='s') for k in want}
    assert E.identity_state(lock, rec) == 'exact'
    assert E.identity_state(lock, dict(rec, **{'pnkc@M1': dict(exact=False, lock_sha256='s')})) == 'failed'
    assert E.identity_state(lock, dict(rec, **{'pnkc@M1': dict(exact=True, lock_sha256='old')})) == 'missing'
    assert E.identity_state(dict(lock, design=_design(sites_off=['ornpn'])),
                            {k: v for k, v in rec.items() if k.startswith('pnkc')}) == 'exact'


def test_uncommitted_code_is_refused_and_a_file_not_loaded_is_not(tmp_path, monkeypatch):
    import sys
    import types

    def git(*a):
        subprocess.run(['git', '-C', str(tmp_path), '-c', 'user.name=t', '-c', 'user.email=t@t', *a], check=True,
                       capture_output=True)
    git('init', '-q')
    (tmp_path / 'used.py').write_text('a = 1\n')
    (tmp_path / 'other.py').write_text('a = 1\n')
    git('add', '.')
    git('commit', '-qm', 'x')
    m = types.ModuleType('e208_used')
    m.__file__ = str(tmp_path / 'used.py')
    monkeypatch.setitem(sys.modules, 'e208_used', m)
    (tmp_path / 'other.py').write_text('a = 2\n')
    assert E.dirty_modules([tmp_path]) == []
    (tmp_path / 'used.py').write_text('a = 2\n')
    assert [x.split('/')[-1] for x in E.dirty_modules([tmp_path])] == ['used.py']
    new = types.ModuleType('e208_new')
    new.__file__ = str(tmp_path / 'new.py')
    (tmp_path / 'new.py').write_text('')
    monkeypatch.setitem(sys.modules, 'e208_new', new)
    assert len(E.dirty_modules([tmp_path])) == 2
    monkeypatch.setattr(E, 'dirty_modules', lambda roots=None: ['x/used.py'])
    with pytest.raises(RuntimeError, match='uncommitted'):
        E.require_clean()


# ---------------------------------------------------------------------------
# the read list and the lanes

def test_profiles_keep_every_digit_and_are_never_rewritten():
    co = {'B': 0.1 + 0.2, 'A': -1.2345678901234567, 'C': 0.0}
    name, sha = E.write_profile('p', co)
    assert E.load_profile(name, sha) == {'A': co['A'], 'B': co['B']}
    E.write_profile('p', co)
    with pytest.raises(RuntimeError):
        E.write_profile('p', dict(co, A=0.5))
    with pytest.raises(RuntimeError):
        E.load_profile(name, 'f' * 64)


def test_budgets_and_the_cap_refuse_and_leave_the_list_alone():
    d = _design()
    rows = E.map_rows('pnkc', '1')
    assert len(E.append_reads(rows, d)) == 24 == len(E.append_reads(rows, d))
    tight = _design(steps=[dict(s, budget=30) if s['id'] == '1' else s for s in d['steps']])
    with pytest.raises(RuntimeError, match='budget'):
        E.append_reads(E.map_rows('ornpn', '1'), tight)
    assert len(E.read_list()) == 24
    assert E.over_budget({'1': 300, '2': 600}, d) == {}
    assert E.over_budget({'1': 301}, d) == {'1': 301} and E.over_budget({'nostep': 1}, d) == {'nostep': 1}
    n = {'1': 300, '2': 600, '3': 700, '4': 1200, '5': 80, '6': 120}
    assert E.over_budget(n, dict(d, read_cap=3006)) == {} and E.over_budget(n, dict(d, read_cap=3005)) == {'cap': 3006}


def test_a_listed_map_read_must_be_the_locks():
    d = _design()
    lock = dict(design=d, reads=dict(maps=[{k: r[k] for k in ('tag', 'step', 'profiles')} for r in E.planned_maps(d)]))
    rl = E.append_reads(E.planned_maps(d, write=True), d)
    E.check_listed(rl, lock)
    rl.loc[3, 'profiles'] = rl.loc[4, 'profiles'].replace('x', 'y')
    with pytest.raises(RuntimeError, match='not the lock'):
        E.check_listed(rl, lock)


def test_a_curve_in_a_local_form_waits_for_its_reference(monkeypatch):
    monkeypatch.setattr(E, 'e191_base_tag', lambda form, wiring: None)
    row = dict(form='A1G-P4-c', wiring='real', panel='megamat')
    assert E.row_waits(row) == "A1G's base" and not E.row_waits(dict(row, form='A1G-D-c'))
    assert not E.row_waits(dict(row, form='A1-P4-c')) and not E.row_waits(dict(row, form='A1G'))
    assert [r['form'] for r in E.base_rows('A1G-P4-c', '5', ['real'])] == ['A1G', 'A1G-P4-c']
    d = E.read_dirs()[0]
    (d / f"{E.read_tag('A1G', 'base', 'megamat', 'real')}_run.json").write_text('{}')
    assert not E.row_waits(row) and [r['form'] for r in E.base_rows('A1G-P4-c', '5', ['real'])] == ['A1G-P4-c']


def test_a_lane_takes_what_is_open_once_and_resumes(monkeypatch):
    d = _design(sites_off=['ornpn'])
    rows = E.planned_maps(_design(), write=True)
    E.append_reads(rows, _design())
    lock = dict(design=d, reads=dict(maps=rows), sha256='s')
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: dict(lock))
    monkeypatch.setattr(E, 'require_clean', lambda: None)
    monkeypatch.setattr(E, 'identity_state', lambda lock: 'exact')
    monkeypatch.setattr(E, 'identities_of_record', lambda row: {'E171': 'exact'})
    ran = []

    def save(row, rr, lane, lock):
        ran.append(row['tag'])
        rec = dict(tag=row['tag'], seconds=1.0, peak_rss_gb=1.0, rate_on=0.09, rate_off=0.2, thr_factor=1.0,
                   apl_factor=1.0, hold_n_sims=2)
        f = E.out_dir() / f'reads_h_{lane}.csv'
        old = pd.read_csv(f) if f.exists() else pd.DataFrame()
        pd.concat([old, pd.DataFrame([rec])]).to_csv(f, index=False)
        return rec
    monkeypatch.setattr(E, 'run_read', lambda row, lock: {})
    monkeypatch.setattr(E, 'save_read', save)
    first = rows[0]['tag']
    (E.out_dir() / 'reads_h_0.csv').write_text(f'tag\n{first}\n')
    assert E.part_read('t-1', reverse=True, max_rss_gb=None, log=lambda *a: None) == 23
    assert first not in ran and all('pnkc' in t for t in ran) and ran[0] == rows[23]['tag']
    assert E.part_read('t-2', max_rss_gb=None, log=lambda *a: None) == 0

    def fail(row, lock):
        raise RuntimeError('a failed read')
    monkeypatch.setattr(E, 'run_read', fail)
    monkeypatch.setattr(E, 'row_open', lambda row, design: (True, ''))
    with pytest.raises(RuntimeError, match='a failed read'):
        E.part_read('t-3', max_rss_gb=None, log=lambda *a: None)
    assert not (E.out_dir() / 'claims' / rows[24]['tag']).exists()          # the claim of a failed read is released
    monkeypatch.setattr(E, 'identity_state', lambda lock: 'failed')
    with pytest.raises(RuntimeError, match='outcome'):
        E.part_read('t-4')
    monkeypatch.setattr(E, 'identity_state', lambda lock: 'missing')
    assert E.part_read('t-5', log=lambda *a: None) == 0


# ---------------------------------------------------------------------------
# a read's glue, the simulator stubbed

@pytest.fixture
def stubbed(monkeypatch):
    """`hold_and_run` with every simulation replaced: what reaches the model's build is in `seen`."""
    import contextlib
    from types import SimpleNamespace as NS
    from experiments import E134_population_baseline as B
    from experiments import E135_antennal_lobe_dendrites as E135
    from experiments import E163_claw_forms as E163
    from kcq import stage_readings as R
    seen = dict(builds=[], checks=[])
    st, W = _stage(), _wiring()
    orn = pd.DataFrame(st.delta.to_numpy(), index=st.glomeruli, columns=st.odors)
    counts = pd.DataFrame(np.arange(30).reshape(6, 5) % 4, columns=st.odors, index=pd.Index(range(6), name='kc_id'))
    cond = {c: dict(spike_counts=counts, responses=(counts > 1).astype(float),
                    apl=pd.DataFrame({'win': np.ones(5)}, index=st.odors)) for c in R.CONDITIONS}
    start = NS(tag='start_run', conditions=cond)
    p0 = dict(fixed_thr=100.0, wAPLKC_scale=2.0)
    mp = NS()
    rv = NS(kc=NS(thr=np.ones(6)))
    bw = {c: pd.Series(np.ones(12)) for c in M._e183().CELLS}

    def build(wiring, panel, params, kws=None, W=None, **k):
        b = NS(info=dict(e163_W_sha256='w'), vars=lambda: (mp, rv, None), orn=orn, meta={}, W=W)
        seen['builds'].append(dict(wiring=wiring, panel=panel, kws=dict(kws), W=W))
        return b

    def hold(built, params, targets, size, label, gain):
        seen.update(targets=targets, gain=gain)
        return dict(on=(cond['on']['responses'], counts), off=(cond['off']['responses'], counts), params=dict(p0),
                    params_off=dict(p0, wAPLKC_scale=0.0), thr_factor=1.0, apl_factor=1.0, at_bound_thr=False,
                    at_bound_apl=False, n_sims=2)
    F = NS(read_targets=lambda *a: (10, 5, 0.3, 0.1))
    monkeypatch.setattr(E, 'start_of', lambda wiring, panel: (dict(p0), start))
    monkeypatch.setattr(E, 'panel_orn', lambda panel: orn)
    monkeypatch.setattr(E, 'fitted_stage', lambda *a: (st, dict(port='ok')))
    monkeypatch.setattr(E, 'set_form_units', lambda built, form, wiring, W: ('reader', dict(n_units=3)) if form.units else
                        (None, None))
    for mod, name, f in ((M, '_family_module', lambda: contextlib.nullcontext(F)), (R, 'require_lock', lambda: {}),
                         (M._e171(), 'base_kws', lambda *a: dict(pn_inhadd=7.0)),
                         (M._e161(), 'family_counts', lambda run: (10, 5)),
                         (M, 'point_weights', lambda c, w, prof: (seen.update(apl={k: dict(v) for k, v in prof.items()}),
                                                                  (bw, bw, W, dict(parts=[])))[1]),
                         (E163, 'build_model', build), (N, 'apply_arm', lambda b, arm, ref: dict(arm=arm)),
                         (M._e187(), '_set_cells', lambda b, w: b.info.update(
                             base='F', e183_weights_sha256={c: 's' for c in M._e183().CELLS})),
                         (N, 'hold', hold), (N, 'check_form', lambda b, f: seen.update(form=f)),
                         (B, 'run_stages', lambda pt, b, p, po, claw_reader=None: (seen.update(reader=claw_reader),
                                                                                   cond)[1]),
                         (E135, 'run_pn_check', lambda *a, **k: (seen['checks'].append(a[2]), dict(ok=True))[1]),
                         (M._e162(), 'apl_off_check', lambda h, s: dict(against=s.tag)),
                         (M._e162(), 'potentials_table', lambda r, n: pd.DataFrame({'u': range(n)}))):
        monkeypatch.setattr(mod, name, f)
    return dict(seen=seen, W=W, stage=st, orn=orn, start=start)


def test_the_identities_take_each_sites_path_with_nothing_changed(stubbed):
    seen = stubbed['seen']
    own = E.pn_table(stubbed['stage'])[0]
    r = E.identity('pnkc@real')
    assert r['exact'] and r['params_equal_start'] and seen['targets'] == (10, 5)
    pd.testing.assert_frame_equal(seen['builds'][-1]['W'], stubbed['W'], check_exact=True)
    assert seen['builds'][-1]['kws'] == dict(pn_inhadd=7.0) and not seen['checks']
    for k in ('ornpn@M1', 'own@M1'):
        assert E.identity(k)['exact'] and seen['builds'][-1]['W'] is stubbed['W']
        np.testing.assert_array_equal(seen['builds'][-1]['kws']['pn_rates'].to_numpy(), own.to_numpy())
    assert len(seen['checks']) == 2 and seen['builds'][-1]['wiring'] == 'M1'


def test_an_identity_that_differs_is_not_exact(stubbed, monkeypatch):
    c = stubbed['start'].conditions
    stubbed['start'].conditions = {k: dict(v, spike_counts=v['spike_counts'] + 1) for k, v in c.items()}
    r = E.identity('pnkc@real')
    assert r['exact'] is False and any(v for v in r['differ'].values())


def test_a_read_takes_every_site_and_form_at_once(stubbed):
    seen = stubbed['seen']
    co = dict(pnkc={'A': np.log(2)}, ornpn={'B': np.log(0.5)}, aplkc={'C': 0.3})
    from types import SimpleNamespace as NS
    same = NS(tag='same', conditions=stubbed['start'].conditions)
    rr = E.hold_and_run(E.form_of('A1L0-D-c'), 'P3', 'megamat', co, 'x', same_gains=same)
    b = seen['builds'][-1]
    np.testing.assert_allclose(b['W'].to_numpy()[:, :2], 2 * stubbed['W'].to_numpy()[:, :2])
    pd.testing.assert_frame_equal(rr['pn_table'], E.pn_table(stubbed['stage'], dict(ornpn={'B': 0.5}))[0])
    assert seen['apl'] == {'aplkc': {'C': 0.3}} and seen['gain'] is True and seen['reader'] == 'reader'
    assert rr['apl_off']['against'] == 'same' and rr['form']['units'] == 'L0' and rr['built'].info['base'] == 'A1'
    assert E.hold_and_run(E.form_of('A1L0'), 'P3', 'megamat', co, 'x')['apl_off']['against'] is None
    rr = E.hold_and_run(E.form_of('A1L0'), 'P3', 'megamat', dict(aplkc={'C': 0.3}), 'x')
    assert rr['apl_off']['against'] == 'start_run'                      # nothing upstream of APL is changed
    same.conditions = {k: dict(v, spike_counts=v['spike_counts'] + 1) for k, v in same.conditions.items()}
    with pytest.raises(RuntimeError, match='APL-off'):
        E.hold_and_run(E.form_of('A1L0'), 'P3', 'megamat', co, 'x', same_gains=same)


def test_a_curves_reference_is_its_own_units_base(stubbed, monkeypatch):
    monkeypatch.setattr(N, 'reference', lambda c, w, p: 2.5)
    monkeypatch.setattr(E, 'load_run', lambda tag: stubbed['start'] if tag.startswith('A1G-base') else None)
    assert E.form_reference(E.form_of('A1-P4-c'), 'real', 'megamat') == 2.5
    assert E.form_reference(E.form_of('A1G-P4-c'), 'real', 'megamat') == 1.0
    assert E.form_reference(E.form_of('A1G-D-c'), 'real', 'megamat') is None
    with pytest.raises(FileNotFoundError):
        E.form_reference(E.form_of('A1L0-P4-c'), 'real', 'megamat')


def test_a_saved_read_and_its_variants_row(stubbed, monkeypatch, tmp_path):
    from experiments import E183_glomerulus_apl_screen as E183
    from kcq import stage_readings as R
    saved = {}
    monkeypatch.setattr(R, 'save_step3_run', lambda tag, out, meta, orn, info, dirs: saved.update({tag: info}))
    monkeypatch.setattr(E183, 'factors_tables', lambda w, rr: (pd.DataFrame({'a': [1]}), pd.DataFrame({'b': [1]})))
    monkeypatch.setattr(E183, 'read_coresponse', lambda *a: dict(co_value=0.5))
    monkeypatch.setattr(E.H, 'model_provenance', lambda orn_deltas=None: dict(p=1))
    d = _design()
    fit = dict(fit='KP', cell='KP', sites=['pnkc', 'ornpn'], names=['pnkc:A', 'ornpn:B'], context='A1')
    row = E.append_reads(E.point_rows(fit, 'E208f-KP-s1-ridge-x1', [0.2, -0.1], 'fit', '2', ['real'], size=1.0), d
                         ).to_dict('records')[0]
    rec = E.save_read(row, E.run_read(row), 't-1', dict(sha256='s'))
    assert rec['value_max'] == pytest.approx(np.exp(0.2)) and rec['value_min'] == pytest.approx(np.exp(-0.1))
    assert rec['fixed_thr'] == 100.0 and rec['off_wAPLKC_scale'] == 0.0 and rec['pn_rates_set'] is True
    info = saved[row['tag']]
    assert info['coords'] == dict(pnkc={'A': 0.2}, ornpn={'B': -0.1}) and info['apl_form'] == 'A1'
    json.dumps(info)
    got = pd.read_csv(E.read_dirs()[0] / f"{row['tag']}_params.csv")
    assert got['site'].tolist() == ['pnkc', 'ornpn'] and E.done_tags() == {row['tag']}
    arch = tmp_path / 'arch' / 'read'
    arch.mkdir(parents=True)
    (arch / f"{row['tag']}_run.json").write_text(json.dumps(info))
    v = E.write_variants(tmp_path / 'arch')
    assert v.loc[0, 'variant'] == row['tag'] and v.loc[0, 'apl_units'] == 'one' and v.loc[0, 'fit'] == 'KP'
    (arch / 'other_run.json').write_text('{}')
    with pytest.raises(ValueError):
        E.write_variants(tmp_path / 'arch')


# ---------------------------------------------------------------------------
# a map's settings, the breadth weighting and the changed bases

def test_a_maps_settings_move_from_the_forms_own():
    f = E.form_of('A1-LIN-cb')
    assert f.settings == dict(n=1.0, ceiling=np.inf, thr=0.0) and f.reference_form == 'A1' == E.base_form(f.name)
    assert E.base_form('A1L0-LIN-c') == 'A1L0' and E.base_form('A1-P4-c') == 'A1-P4-c' and E.base_form('A1') == 'A1'
    neutral = {s: E.SITES[s].values({p: 0.0 for p in E.SITES[s].params()}) for s in ('mapn', 'mapcap', 'mapthr')}
    for name in ('A1-LIN-b', 'A1-P2-cb', 'A1G-H-c', 'A1L0-S-b', 'A1-T67-c', 'A1-P1p5-cb'):
        g = E.form_of(name)
        assert E.map_settings(g) == g.settings == E.map_settings(g, neutral)
        if g.map in N.ALL_CURVES:
            assert g.settings == {k: N.ALL_CURVES[g.map][k] for k in ('n', 'ceiling', 'thr')}
    v = {s: E.SITES[s].values(c) for s, c in dict(mapn={'n': np.log(3)}, mapcap={'invceiling': 0.25},
                                                  mapthr={'thr': 0.1}).items()}
    c = E.map_settings(f, v)
    assert c['n'] == pytest.approx(3) and c['ceiling'] == 4.0 and c['thr'] == 0.1
    assert E.map_settings(E.form_of('A1-S-c'), {'mapcap': {'invceiling': 0.25}})['ceiling'] == pytest.approx(4 / 3)
    for form, val in (('A1', dict(mapn={'n': 2.0})), ('A1-D-c', dict(mapn={'n': 2.0})),
                      ('A1-S-c', dict(mapcap={'invceiling': 0.6})), ('A1-T67-c', dict(mapthr={'thr': 0.4}))):
        with pytest.raises(ValueError):
            E.map_settings(E.form_of(form), val)
    for bad in ('A1-LIN', 'A1-LIN-x', 'A1-FZP4-c', 'A1Weak', 'A1L0weak'):
        with pytest.raises(ValueError):
            E.form_of(bad)


def test_a_map_is_e191s_unless_its_settings_move(monkeypatch):
    from types import SimpleNamespace as NS
    from pyolfsysm import mb_model as PM
    seen = []
    monkeypatch.setattr(N, 'apply_arm', lambda b, arm, ref: dict(arm=arm, ref=ref))
    monkeypatch.setattr(N, 'require_option', lambda: None)
    monkeypatch.setattr(PM, 'set_apl_curve_params', lambda mp, p: seen.append(p))
    mp = NS(pn=NS(preset_wAPLPN=True))
    built = NS(vars=lambda: (mp, None, None))
    for name in ('A1', 'A1-P4-c', 'A1-D-cb', 'A1G-H-b'):
        f = E.form_of(name)
        assert E.set_map(built, f, 2.0, f.settings) == dict(arm=f.arm, ref=2.0)
    assert not seen
    f = E.form_of('A1-P4-cb')
    rec = E.set_map(built, f, 2.0, dict(f.settings, n=3.0))
    want = dict(N.curve_params('P4-cb', 2.0), apl_curve_n=3.0)
    assert seen == [want] and rec == dict(want, arm='P4-cb')             # E191's own but for the power
    rec = E.set_map(built, E.form_of('A1-LIN-cb'), 2.0, E.form_of('A1-LIN-cb').settings)
    assert {k: rec[k] for k in N.curve_params('LIN-cb', 2.0)} == N.curve_params('LIN-cb', 2.0)
    assert rec['apl_curve_n'] == 1.0 and rec['apl_curve_thr'] == 0.0 and 'apl_curve_ceiling' not in rec
    assert 'apl_curve_boutons' not in E.set_map(built, E.form_of('A1-LIN-c'), 2.0, dict(n=2.0, ceiling=np.inf, thr=0.0))
    mp.pn.preset_wAPLPN = False
    with pytest.raises(RuntimeError, match='boutons'):
        E.set_map(built, f, 2.0, dict(f.settings, n=3.0))


def test_the_linear_setting_is_the_linear_map():
    from pyolfsysm.mb_model import apl_curve
    A = np.linspace(0, 9, 50)
    c = E.form_of('A1-LIN-c').settings
    np.testing.assert_allclose(apl_curve(A, ref=2.0, **c), A, rtol=1e-14)
    import olfsysm
    mp = olfsysm.ModelParams()
    mp.kc.apl_curve_ref, mp.kc.apl_curve_n, mp.kc.apl_curve_thr = 2.0, c['n'], c['thr']
    np.testing.assert_array_equal(np.asarray(olfsysm.apl_curve(mp, A)), A)       # the simulation's own, exactly


@pytest.fixture
def planted_breadth(monkeypatch):
    """Four stimuli of two inputs on three KCs, the family's breadth their APL16 sum, and planted APL weights."""
    from types import SimpleNamespace as NS
    from experiments import E83_cross_wiring_fit as E83
    E161, E183 = M._e161(), M._e183()
    kc = pd.Index([1, 2, 3], name='kc_id')
    keys = ['m|ms @ -3', 'm|aa @ -3', 'v|paa @ -4', 'm|eb @ -3']
    counts = pd.DataFrame([[1, 5, 2, 0], [0, 9, 4, 3], [7, 0, 0, 0]], index=kc, columns=keys, dtype=float)
    st = pd.DataFrame(dict(key=keys, abbrev=['ms', 'aa', 'paa', 'eb'], inputs=['megamat+apl16', 'megamat', 'validation2+apl16',
                                                                              'megamat+apl16']))
    fam = pd.Series([3.0, 7.0, 7.0], index=kc)
    claws = pd.MultiIndex.from_arrays([[1, 1, 2, 3], [0, 1, 2, 3]], names=['kc_id', 'claw_id'])
    wn = {k: pd.Series(x, index=claws) for k, x in dict(wAPLKC=[0.3, 0.7, 1.1, 1.9], wKCAPL=[1.0, 2.0, 3.0, 4.0]).items()}
    wn.update({k: pd.Series([1.0, 2.0]) for k in ('wAPLPN', 'wPNAPL')})
    monkeypatch.setattr(E83, 'wiring_parts', lambda w: dict(wnorm=wn, breadth=fam, W=_wiring()))
    monkeypatch.setattr(E161, 'on_hand_counts', lambda w: counts)
    monkeypatch.setattr(E161, 'on_hand', lambda: (None, st))
    own = pd.DataFrame([[4, 1], [2, 2], [0, 8]], index=pd.MultiIndex.from_arrays([[1, 2, 3], ['ab'] * 3],
                                                                               names=['kc_id', 'kc_type']),
                       columns=['ms @ -3', 'eb @ -3'])
    monkeypatch.setattr(E, 'start_of', lambda w, p: ({}, NS(conditions=dict(off=dict(spike_counts=own)))))
    monkeypatch.setattr(E183, 'arm_weights', lambda spec, bw, W, prof: ({c: bw[c] * np.exp(sum(
        float(v.sum()) for v in prof.values())) for c in E183.CELLS}, dict(parts=[p.__dict__ for p in spec.parts])))
    return dict(fam=fam, wn=wn, E183=E183)


def test_the_default_breadth_is_the_present_fits(planted_breadth):
    fam, cells = planted_breadth['fam'], planted_breadth['E183'].CELLS
    assert E.Breadth() == E.Breadth('family', 'apl16', (), M._e171().BASES['A1'].apl_exp) and E.Breadth().is_family
    assert E.breadth_series(E.Breadth(), 'real') is fam
    kept = E.breadth_series(E.Breadth(without=('va',)), 'real')          # the same sum taken from the counts by odor
    pd.testing.assert_series_equal(kept, fam, check_exact=True, check_names=False)
    for gains in ({}, dict(aplkc={'A': 0.3}, kcapl={'B': -0.2})):
        w0, b0, W0, r0 = E.apl_weights('real', gains)
        w1, b1, W1, r1 = E.apl_weights('real', gains, E.Breadth())
        for c in cells:
            pd.testing.assert_series_equal(w1[c], w0[c], check_exact=True, check_names=False)
            pd.testing.assert_series_equal(b1[c], b0[c], check_exact=True, check_names=False)
        assert r0['parts'] == r1['parts'] and W0.equals(W1)


def test_a_breadth_by_odors_lobe_and_exponent(planted_breadth, monkeypatch):
    wn = planted_breadth['wn']

    def series(**kw):
        return E.breadth_series(E.Breadth(**kw), 'real').tolist()
    assert series(without=('ms',)) == [2.0, 7.0, 0.0] and series(panel='megamat') == [6.0, 12.0, 7.0]
    assert series(lobe='fitted') == [5.0, 4.0, 8.0] and series(lobe='fitted', without=('eb', 'pa')) == [4.0, 2.0, 0.0]
    w = E.apl_weights('real', {}, E.Breadth(exponent=0.0))[0]['wAPLKC_unscaled']
    np.testing.assert_array_equal(w.to_numpy(), wn['wAPLKC'].to_numpy())          # no weighting at all
    w = E.apl_weights('real', {}, E.Breadth(without=('ms',), exponent=1.0))[0]['wAPLKC_unscaled']
    np.testing.assert_allclose(w.to_numpy(), wn['wAPLKC'].to_numpy() * np.array([3, 3, 8, 1]) / 4.0)
    with pytest.raises(ValueError):
        series(lobe='fitted', without=('ms', 'eb'))
    from pyolfsysm import mb_model as PM
    E161, made = M._e161(), []
    monkeypatch.setattr(E161, '_base', lambda w: (dict(fixed_thr=1.0), dict(claws=1), None))
    monkeypatch.setattr(E161, '_stim_columns', lambda c: list(c.columns))
    monkeypatch.setattr(M._e171(), 'base_kws', lambda *a: dict(pn_inhadd=7.0))
    counts = E161.on_hand_counts('real') * 2

    def simulator(X, initial_params, **kws):
        made.append(kws)
        return (lambda p: (None, counts)), None
    monkeypatch.setattr(PM, 'make_fixed_param_kc_simulator', simulator)
    for _ in range(2):                                                  # one simulation, then the cached counts
        assert series(lobe='fittedpn') == [6.0, 14.0, 14.0] and made == [dict(claws=1, pn_inhadd=7.0)]
    for bad in (dict(lobe='nolobe'), dict(panel='mixtures'), dict(exponent=-0.1)):
        with pytest.raises(ValueError):
            E.Breadth(**bad)


BASES = dict(weak=dict(words='a weaker normalization', kws=dict(pn_inhadd=3.5, pn_inhsc=2.0),
                       breadth=dict(lobe='fitted', exponent=1.0), fold_breadth=True, coords=dict(kcapl={'A': 0.2})))


def test_a_changed_base_in_the_design():
    fits = [dict(cell='N', form='A1weak-LIN-cb'), dict(cell='K', form='A1weakL0')]
    steps = [dict(s, fits=fits) if s['id'] == '2' else s for s in _design()['steps'] if s['id'] in '0123']
    kw = dict(bases=BASES, steps=steps, stop=None)
    cells = dict(K=['pnkc'], N=['pnkc', 'mapn', 'mapthr', 'breadthk'])
    base1 = dict(BASES, weak=dict(BASES['weak'], breadth=dict(lobe='fitted')))
    d = E.check_design(_design(cells=cells, **dict(kw, bases=base1)))
    assert [f.fit for f in E.planned_fits(d)] == ['A1weak-LIN-cb-N', 'A1weakL0-K']
    f = E.form_of('A1weakL0-P4-c')
    assert (f.base, f.units, f.linear, f.reference_form) == ('weak', 'L0', 'A1weakL0', 'A1weakL0') and 'weak' in f.words
    assert E.e191_base_tag('A1weak-P4-c', 'real') is None and E.e191_base_tag('A1-P4-c', 'real')
    ch = E.change_of(d, 'A1weak')
    assert ch.kws['pn_inhadd'] == 3.5 and ch.breadth == E.Breadth('fitted') and ch.fold_breadth
    folds = [['ms', 'pa'], ['eb']]
    assert E.change_of(d, 'A1weak', 1, folds).breadth == E.Breadth('fitted', without=('eb',))
    assert E.change_of(d, 'A1', 1, folds) is E.NO_CHANGE
    r = E.form_records(d)
    assert r['A1weak-LIN-cb']['map'] == dict(n=1.0, ceiling=None, thr=0.0) and r['A1weakL0']['map'] is None
    json.dumps(r, allow_nan=False)

    def one(**x):
        return dict(kw, bases=dict(weak=dict(BASES['weak'], **x)))
    for bad in (dict(kw), one(breadth=None, coords=dict(pnkc={'A': 0.1})), one(breadth=None, words=''),
                one(breadth=None, kws=dict(pn_rates=1)), one(breadth=None, kws=dict(x='text')),
                one(breadth=dict(lobe='nolobe')), one(breadth=None, coords=dict(mapn={'n': 0.1})), one(unknown=1),
                dict(kw, bases={}), dict(kw, bases=dict(Weak=BASES['weak'])),
                dict(kw, bases=base1, steps=[dict(s, fits=[dict(cell='N', form='A1')]) if s['id'] == '2' else s
                                             for s in steps])):
        with pytest.raises(ValueError):                                 # the first: the exponent would reach -1
            E.check_design(_design(cells=cells, **bad))


def test_a_read_on_a_changed_base(stubbed, monkeypatch):
    seen = stubbed['seen']
    lock = dict(design=dict(bases=BASES), fit_rules=dict(folds=[['ms'], ['eb', 'pa']]))
    monkeypatch.setattr(E, 'breadth_series', lambda b, w: pd.Series([1.0]))
    got = {}
    monkeypatch.setattr(E, 'apl_weights', lambda w, gains, br=None: (got.update(gains=gains, breadth=br),
                                                                    M.point_weights('A1', w, {}))[1])
    rows = {k: dict(tag=k, form=f, label='x', panel='megamat', wiring='P3', profiles='{}', fold=fo)
            for k, f, fo in (('plain', 'A1', ''), ('weak', 'A1weak', ''), ('fold0', 'A1weak', 0), ('fold1', 'A1weak', '1'))}
    r = E.run_read(rows['plain'], lock)
    assert got == dict(gains={}, breadth=None) and r['change'] is None and r['breadth'] is None
    assert seen['builds'][-1]['kws'] == dict(pn_inhadd=7.0)
    r = E.run_read(rows['weak'], lock)
    assert seen['builds'][-1]['kws'] == dict(pn_inhadd=3.5, pn_inhsc=2.0)
    assert got == dict(gains=dict(kcapl={'A': 0.2}), breadth=E.Breadth('fitted', exponent=1.0))
    assert r['coords'] == dict(kcapl={'A': 0.2}) and r['change']['kws']['pn_inhsc'] == 2.0
    for k, odors in (('fold0', ('ms',)), ('fold1', ('eb', 'pa'))):
        E.run_read(rows[k], lock)
        assert got['breadth'] == E.Breadth('fitted', without=odors, exponent=1.0)
    ch = E.change_of(lock['design'], 'A1weak')
    E.hold_and_run(E.form_of('A1weak'), 'P3', 'megamat', dict(breadthk={'k': -1.0}), 'x', change=ch)
    assert got['breadth'].exponent == 0.0
    with pytest.raises(ValueError, match='fixed'):
        E.hold_and_run(E.form_of('A1weak'), 'P3', 'megamat', dict(kcapl={'B': 0.1}), 'x', change=ch)
    off = E.hold_and_run(E.form_of('A1weakL0'), 'P3', 'megamat', {}, 'x', change=ch)['apl_off']
    assert off['against'] is None                                       # another antennal lobe: not the start's APL-off run


def test_the_identities_of_a_maps_settings_and_the_breadth(stubbed, monkeypatch):
    seen, got = stubbed['seen'], {}
    monkeypatch.setattr(E, 'breadth_series', lambda b, w: pd.Series([1.0]))
    monkeypatch.setattr(E, 'apl_weights', lambda w, gains, br=None: (got.update(br=br), M.point_weights('A1', w, {}))[1])
    monkeypatch.setattr(E, 'form_reference', lambda f, w, p: 2.0 if f.reference_form else None)
    monkeypatch.setattr(E, 'set_map', lambda b, f, ref, c: dict(arm=f.arm, ref=ref, c=c))
    monkeypatch.setattr(N, 'one_apl_reader', lambda arm, mp=None: arm)
    assert E.identity('mapn@real')['exact'] and seen['form']['arm'] == 'LIN-cb' and seen['reader'] == 'P2-cb'
    assert seen['form']['c'] == dict(n=1.0, ceiling=np.inf, thr=0.0) and seen['form']['ref'] == 2.0
    assert E.identity('breadthk@M1')['exact'] and got['br'] == E.Breadth() and seen['form']['arm'] == N.LINEAR


# ---------------------------------------------------------------------------
# maps, solves, folds and deals

def test_map_columns_per_unit_coordinate():
    b, s = np.array([1.0, 2.0]), np.array([0.5, -1.0])
    ln2 = np.log(2)
    np.testing.assert_allclose(E.map_column([b + s * ln2, b - s * ln2], [ln2, -ln2], b), s)
    np.testing.assert_allclose(E.map_column([b + s * ln2], [ln2], b), s)


def test_the_free_steps_dose_and_a_site_without_one(monkeypatch):
    monkeypatch.setattr(E, 'claw_glomeruli', lambda: ['A'] * 5 + ['B'] * 5)
    E.register_site(_lateral_site())
    names = [f'pnkc:{g}' for g in FREE] + ['ornpn:A', 'testal:early', 'testal:late']
    step = np.array([0.1, -0.1, 0, 0, 0, 0, 0.3, 0.2, 0.1])
    out, rec = E.free_step(names, step)
    f = np.exp(out[:2])
    assert f[0] / f[1] == pytest.approx(M.FREE_RATIO)
    assert np.exp(out[6]) == pytest.approx(M.FREE_RATIO)                # one glomerulus of six, against the rest's 1
    np.testing.assert_allclose(out[7:], step[7:])
    assert rec['testal'] == dict(multiplier=1.0)
    monkeypatch.setattr(E, 'claw_glomeruli', lambda: ['C'] * 10)        # no claw reads a glomerulus that moves
    out, rec = E.free_step(names, step)
    assert not out[:6].any() and rec['pnkc']['multiplier'] == 0.0 and out[6] != 0


def test_the_deals_move_every_glomerulus_site_together_and_keep_the_rest():
    E.register_site(_lateral_site())
    names = [f'{s}:{g}' for s in ('pnkc', 'ornpn') for g in FREE] + ['testal:early', 'testal:late']
    x = np.concatenate([np.arange(6) * 0.2 - 0.5, np.arange(6)[::-1] * 0.1, [0.3, 0.7]])
    ds = E.deals(names, x)
    assert len(ds) == M.N_LABEL_DRAWS and len({d['seed'] for d in ds}) == len(ds)
    for d in ds:
        y = d['x']
        assert abs(d['r']) <= M.DRAW_BAND and sorted(y[:6]) == sorted(x[:6]) and y[12:].tolist() == [0.3, 0.7]
        perm = [int(np.flatnonzero(x[:6] == v)[0]) for v in y[:6]]
        np.testing.assert_array_equal(y[6:12], x[6:12][perm])           # the same permutation at both sites
    assert [d['seed'] for d in E.deals(names, x)] == [d['seed'] for d in ds]
    with pytest.raises(ValueError):
        E.deals(['testal:early', 'testal:late'], [0.1, 0.2])


def test_the_folds_leave_their_odors_out_and_the_share_is_theirs(monkeypatch):
    rng = np.random.default_rng(5)
    odors = [(o,) for o in MEGAMAT]
    J = rng.normal(size=(17, 6))
    names = [f'ornpn:{g}' for g in FREE]
    CM = _cm(names, A=J, r0=-J @ np.linspace(-0.6, 0.6, 6), odors=odors)
    folds = [MEGAMAT[:5], MEGAMAT[5:9], MEGAMAT[9:13], MEGAMAT[13:]]
    full = E.solve_candidates(CM, np.zeros(6), CM.r0, CM.A, 'true')
    assert set(full) == {'ridge', 'free'} and set(E.solve_candidates(CM, np.zeros(6), CM.r0, CM.A, 'perm')) == {'free'}
    np.testing.assert_allclose(full['ridge']['x'], np.linspace(-0.6, 0.6, 6), atol=0.02)
    r_changed = CM.r0.copy()
    r_changed[:5] += 100.0                                              # the fold's own odors
    CM2 = _cm(names, A=J, r0=r_changed, odors=odors)
    a, b = (E.solve_candidates(c, np.zeros(6), c.r0, c.A, 'true', folds[0])['ridge']['x'] for c in (CM, CM2))
    np.testing.assert_allclose(a, b)
    one = CM.r0 * 0.2
    k = E.fold_keep(CM, folds, {i: CM.r0 * 0.5 for i in range(4)}, one)
    assert k['keep_share'] == pytest.approx(0.5 / 0.8) and k['holds']
    k = E.fold_keep(CM, folds, {i: CM.r0 * 0.9 for i in range(4)}, one)
    assert k['keep_share'] == pytest.approx(0.125) and not k['holds']
    k = E.fold_keep(CM, folds, {i: CM.r0 * 0.9 for i in range(4)}, one, {i: CM.r0 * 1.4 for i in range(4)})
    assert k['keep_share'] == pytest.approx(0.5 / 0.8) and k['holds']    # each fold's fall from its own base


# ---------------------------------------------------------------------------
# the gates, the classes and the outcome

def test_the_stop_rule_and_the_gates():
    d = E.check_design(_design())

    def states(falls, **kw):
        return E.step_states(E.check_design(_design(**kw)), {'2': falls, '4': {'KP5': None}})
    s = states(dict(K=0.1, P=None, KP=0.0))
    assert s['1'] == s['2'] == 'runs' and {s[i] for i in '3456'} == {'waits'}
    s = states(dict(K=0.0631, P=0.0, KP=0.02))
    assert set(s.values()) == {'runs'}
    s = states(dict(K=0.063, P=0.0, KP=0.02))                            # not beyond the bar: (d), nothing after
    assert {s[i] for i in '3456'} == {'closed'}
    s = states(dict(K=0.05, P=0.0, KP=0.0), stop=dict(d['stop'], closes=['3', '5', '6']))
    assert s['4'] == 'runs' and s['3'] == 'closed'                       # the other reading of the entry
    s = states(dict(K=0.0429, P=0.0, KP=0.0), stop=dict(d['stop'], closes=['3', '5', '6']))
    assert s['4'] == 'closed'
    assert E.gate_met(dict(fall_at_least=0.043), 0.043) and not E.gate_met(dict(fall_over=0.043), 0.043)


def _change(m, n=4, spread=0.0):
    w = [f'w{i}' for i in range(n)]
    d = np.linspace(-spread, spread, n)
    return E.change_record({x: dict(stage=1.0 + m + e) for x, e in zip(w, d)}, {x: dict(stage=1.0) for x in w})


def _point(**kw):
    p = dict(fall_fitted=0.2, T_b=_change(-0.15), T_a=_change(-0.12), all8=_change(-0.1, 8), folds=dict(holds=True),
             deals=[0.0, 0.01, -0.02, 0.0, -0.14], permuted=[0.0, -0.05], worse=[], panels=dict(holds=True))
    p.update(kw)
    return dict(label='x', **E.classes_of(p))


def test_change_records():
    r = _change(-0.1)
    assert r['falls'] and r['change'] == pytest.approx(-0.1)
    assert not _change(-0.06)['falls'] and not _change(-0.1, spread=0.2)['falls'] and _change(-0.063, spread=0.05)['near_tie']
    assert E.change_record(None, {'w': dict(stage=1.0)})['falls'] is None
    d = E.difference_record(_change(-0.2), _change(-0.1))
    assert d['changes'] and not d['lead'] and E.difference_record(_change(-0.12), _change(-0.1))['lead']


def test_the_classes():
    p = _point()
    assert p['n_deals_beaten'] == 4 and p['passes_megamat'] is True and p['holds'] is True and p['fails'] == []
    assert _point(deals=[0.0, 0.0, 0.0, -0.1, -0.14])['fails'] == ['beyond_deals']
    assert _point(permuted=[0.0, -0.1])['fails'] == ['beyond_permuted']
    assert _point(T_a=_change(-0.05))['fails'] == ['holds_on_T']
    assert _point(worse=['kc_claw'])['fails'] == ['holds_all_views']
    assert _point(folds=dict(holds=False))['passes_megamat'] is False
    assert _point(deals=None)['passes_megamat'] is None and _point(panels=None)['holds'] is None
    assert _point(panels=None)['passes_megamat'] is True
    assert _point(deals=None, dealt=False)['passes_megamat'] is True     # no parameter a glomerulus: no deal to beat


def test_the_panels_verdict():
    from experiments import E192_fitted_gains_panels as Q
    ch = {Q.key_name(k): dict(change=0.0, bar=b) for k, b in N.PANEL_HOLD_BARS.items()}
    assert E.panel_verdict(ch)['holds'] is True
    v2 = next(k for k in ch if k.startswith('validation2'))
    assert E.panel_verdict(dict(ch, **{v2: dict(change=0.039, bar=0.038)})) == dict(holds=False, pays_on=[v2], missing=[],
                                                                                  flags=[])
    assert E.panel_verdict(dict(ch, **{v2: None}))['holds'] is None
    assert E.panel_verdict(ch, ['P3: response rate'])['holds'] is False


def test_the_order_of_the_outcomes():
    def letter(points, identity='exact', **kw):
        return E.outcome_of(identity, points, **kw)['letter']
    good, fails_b, fails_c = _point(), _point(folds=dict(holds=False)), _point(T_b=_change(0.0))
    assert letter([good], identity='failed') == 'z' and letter([good], identity='missing') is None
    assert letter([]) == 'd' and letter([], waiting=['the fit K']) is None
    assert letter([fails_c]) == 'c' and letter([fails_c, fails_b]) == 'b' and letter([fails_c, fails_b, good]) == 'a'
    assert letter([fails_b], waiting=['a read']) is None and letter([good], waiting=['a read']) == 'a'
    r = E.outcome_of('exact', [_point(panels=None)])
    assert r['letter'] is None and r['provisional'] == 'a'
    r = E.outcome_of('exact', [fails_b], cross=[dict(form='A1G', changes=True), dict(form='A1L0', changes=False, lead=True)],
                     follows=[dict(site='pnkc', follows=False)])
    assert r['letter'] == 'b' and r['beside']['e']['forms'] == ['A1G'] and r['beside']['e']['leads'] == ['A1L0']
    assert r['beside']['f']['follows'][0]['site'] == 'pnkc'


def test_gains_against_a_measured_quantity():
    g = {f'g{i}': float(i) for i in range(12)}
    r = E.follow_record(g, {k: v ** 3 for k, v in g.items()}, n=500)
    assert r['rho'] == pytest.approx(1.0) and r['follows'] and r['n'] == 12
    rng = np.random.default_rng(1)
    r = E.follow_record(g, dict(zip(g, rng.permutation(12).astype(float))), n=500)
    assert 0 < r['p'] <= 1 and r['follows'] == (r['p'] < 0.05)
    assert E.follow_record(g, {k: 1.0 for k in g})['rho'] is None


# ---------------------------------------------------------------------------
# the whole advance on a planted linear model

class World:
    """Reads whose entries are linear in their parameters: `gain` scales what the sites can do, `target` is the point (by
    site and glomerulus) that the flies are. Every listed read is 'made' at once by `make`."""

    def __init__(self, monkeypatch, design, target, noise=0.0, seed=2, extra_sites=()):
        from experiments import E184_glomerulus_apl_fit as E184
        rng = np.random.default_rng(seed)
        self.stages = tuple(M._e136().LOSS_STAGES)
        rows = [dict(stage=s, part='strength/rate', entry=o, view='strength', odors=o, unit=1.0, n_views=1, n_parts=1)
                for s in self.stages for o in MEGAMAT]
        f = pd.DataFrame(rows).set_index(['stage', 'part', 'entry'])
        n = len(f)
        self.J = {(s, str(p)): rng.normal(size=n) for s in E.SITES for p in E.SITES[s].params()}
        base = rng.normal(size=n) * 0.1
        mean = base + sum((self.J[(s, p)] * c for s, v in target.items() for p, c in v.items()), np.zeros(n))
        f.insert(3, 'mean', mean + noise * rng.normal(size=n))
        for w in E.FIT_WIRINGS:
            f[w] = base
        self.base = base
        perms = {i: base + noise * rng.normal(size=n) + 0.3 * rng.normal(size=n) for i in range(20)}
        self.E = E184.Entries(frame=f, stages=self.stages, perm_means=perms)
        self.held, self.passes = {}, False
        self.lock = dict(design=E.check_design(design), sha256='s', bars=dict(stages_all_views={s: 5.0 for s in self.stages}),
                         fit_rules=dict(folds=E184.fold_odors(MEGAMAT)))
        for name, f in dict(frame=lambda kind: self.E, entry_values=self.values, reads_held=lambda: dict(self.held),
                            base_missing=self.base_missing, require_lock=lambda check_git=True: self.lock,
                            require_clean=lambda: None, identity_state=lambda lock: 'exact',
                            claw_glomeruli=lambda: list(FREE), apl_multiplier=lambda s, c: 1.0,
                            point_classes=self.classes).items():
            monkeypatch.setattr(E, name, f)

    def values(self, form, label, wiring, kind):
        if label == E.BASE_LABEL:
            return self.base
        r = self.rl.loc[E.read_tag(form, label, 'megamat', wiring)]
        return self.base + sum((self.J[(s, p)] * c for s, v in E.row_coords(r).items() for p, c in v.items()),
                               np.zeros(len(self.base)))

    def base_missing(self, form, wirings, panel='megamat'):
        form = E.base_form(form)
        return [w for w in wirings if form != 'A1' and E.read_tag(form, 'base', panel, w) not in self.held]

    def classes(self, lock, fits, specs, held, **kw):
        return [dict(label=M.fit_points(fits['fits'][s.fit])['record']['label'], passes_megamat=self.passes) for s in specs]

    def make(self, limit=40):
        """Advances and makes every listed read until nothing is listed."""
        for _ in range(limit):
            r = E.part_advance(log=lambda *a: None)
            self.rl = E.read_list().set_index('tag', drop=False)
            todo = [t for t in self.rl['tag'] if t not in self.held]
            if not todo:
                return r
            self.held.update({t: True for t in todo})
        raise AssertionError('the advance does not end')

    def n(self):
        return self.rl.groupby('step').size().to_dict()


def _small_design(**kw):
    """The design with room for six glomeruli's reads and a short cross."""
    d = _design(**kw)
    d['steps'] = [dict(s, forms=['A1G', 'A1-P4-c', 'A1L0-S-c']) if s['kind'] == 'cross' else s for s in d['steps']]
    return d


TARGET = dict(pnkc={g: v for g, v in zip(FREE, (0.5, -0.4, 0.3, 0.6, -0.5, 0.2))})


def test_the_advance_goes_through_the_design(monkeypatch):
    w = World(monkeypatch, _small_design(), TARGET, noise=0.02)
    w.passes = True
    w.make()
    fits, gates = E.load_fits()['fits'], E.load_gates()
    falls = gates['falls']
    assert falls['2']['K'] > 0.063 and falls['2']['KP'] > 0.063 and falls['4']['KP5'] is not None
    assert set(gates['states'].values()) == {'runs'}
    got = E.split_coords(fits['K']['names'], E.label_x(fits['K'], M.fit_points(fits['K'])['record']['label']))['pnkc']
    assert max(abs(got[g] - TARGET['pnkc'][g]) for g in FREE) < 0.1     # the planted gains are found again
    n = w.n()
    assert n['1'] == 48 and n['4'] >= 5 * 6 * 2 and n['6'] % 24 == 0 and n['6'] > 0
    assert set(w.rl['panel']) == {'megamat', 'validation2', 'apl16', 'mixtures'}
    held_out = w.rl[w.rl['what'].isin(['map', 'fit', 'guarded', 'fold', 'perm'])]
    assert set(held_out['wiring']) == set(E.FIT_WIRINGS)               # nothing is fitted on the held-out wirings
    k = w.rl[w.rl['fit'] == 'K'].groupby('what').size()
    assert k['fold'] == 8 and k['onT'] % 4 == 0 and k['deal'] % 20 == 0
    assert set(fits) >= {'K', 'K-pA', 'K-pB', 'KP', 'KP5'} and len(fits['K-pA']['steps']) <= 2
    assert set(w.rl[w.rl['fit'] == 'K-pA']['step']) == {'3'}
    c = w.rl[w.rl['step'] == '5']
    assert set(c[c['what'] == 'cross']['form']) == {'A1G', 'A1-P4-c', 'A1L0-S-c'}
    assert set(c[c['what'] == 'base']['form']) == {'A1G', 'A1L0', 'A1-P4-c', 'A1L0-S-c'}
    assert set(c['wiring']) == set(E.T_WIRINGS)
    n0 = len(w.rl)
    w.make()
    assert len(w.rl) == n0                                             # advancing again lists nothing


def test_nothing_follows_fits_that_do_not_fall(monkeypatch):
    w = World(monkeypatch, _small_design(), {}, noise=0.004)
    w.make()
    gates = E.load_gates()
    assert max(gates['falls']['2'].values()) <= 0.063
    assert {gates['states'][i] for i in '3456'} == {'closed'} and set(w.n()) == {'1', '2'}
    assert not E.waiting_on(w.lock['design'], E.load_fits(), gates['states'], w.rl, w.held)


def test_the_advance_without_the_orn_pn_site(monkeypatch):
    w = World(monkeypatch, _small_design(sites_off=['ornpn']), TARGET, noise=0.02)
    w.make()
    assert not any('ornpn' in s.split() for s in w.rl['sites']) and w.n()['1'] == 24
    assert {f for f in E.load_fits()['fits'] if '-p' not in f} == {'K', 'KP5-without-ornpn'}


def test_a_new_term_is_fitted_in_a_form_with_the_design_alone(monkeypatch):
    E.register_site(_lateral_site())
    d = _small_design()
    d['cells'] = dict(d['cells'], KL=['pnkc', 'testal', 'boutonapl'])
    d['steps'] = [dict(s, fits=[dict(cell='KL', form='A1L0-P4-c')]) if s['id'] == '2' else s for s in d['steps']
                  if s['id'] not in ('4',)]
    d['steps'] = [dict(s, of=['2']) if s['kind'] == 'panels' else s for s in d['steps']]
    d['stop'] = dict(d['stop'], closes=['3', '5', '6'])
    w = World(monkeypatch, d, dict(TARGET, testal={'late': 0.3}), noise=0.02)
    w.make()
    fits = E.load_fits()['fits']
    f = fits['A1L0-P4-c-KL']
    assert len(f['names']) == 6 + 2 + 6 and E.fall_of(f) > 0.063
    late = E.split_coords(f['names'], E.label_x(f, M.fit_points(f)['record']['label']))['testal']
    assert late['late'] == pytest.approx(0.3, abs=0.08) and all(0 <= v <= 0.5 for v in late.values())
    maps = w.rl[(w.rl['step'] == '2') & (w.rl['what'] == 'map')]
    assert set(maps['form']) == {'A1L0-P4-c'} and maps.groupby('site').size().to_dict() == dict(pnkc=24, testal=4,
                                                                                               boutonapl=12)
    b = w.rl[(w.rl['step'] == '2') & (w.rl['what'] == 'base')]
    assert set(zip(b['form'], b['wiring'])) == {(f, x) for f in ('A1L0', 'A1L0-P4-c') for x in E.FIT_WIRINGS}


def test_an_advance_refused_by_a_budget_leaves_no_trace(monkeypatch):
    d = _small_design()
    d['steps'] = [dict(s, budget=10) if s['id'] == '2' else s for s in d['steps']]
    w = World(monkeypatch, d, TARGET, noise=0.02)
    with pytest.raises(RuntimeError, match='budget'):
        w.make()
    assert set(w.rl['step']) == {'1'} and not E.load_fits()['fits'] and not (E.out_dir() / E.ADVANCE_LOCK).exists()


def test_a_maps_power_is_fitted_with_the_gains_and_each_fold_has_its_own_base(monkeypatch):
    d = _small_design()
    d['bases'] = dict(own=dict(words='the breadth without each fold', fold_breadth=True))
    d['cells'] = dict(d['cells'], KN=['pnkc', 'mapn'])
    d['steps'] = [dict(s, fits=[dict(cell='KN', form='A1own-LIN-cb')]) if s['id'] == '2' else s for s in d['steps']
                  if s['id'] in ('0', '1', '2', '3')]
    d['stop'] = dict(d['stop'], closes=['3'])
    w = World(monkeypatch, d, dict(TARGET, mapn={'n': 0.5}), noise=0.02)
    w.make()
    f = E.load_fits()['fits']['A1own-LIN-cb-KN']
    assert len(f['names']) == 6 + 1 and E.fall_of(f) > 0.063 and f['fold_bases'] is True
    n = E.split_coords(f['names'], E.label_x(f, M.fit_points(f)['record']['label']))['mapn']['n']
    assert n == pytest.approx(0.5, abs=0.15)
    b = w.rl[w.rl['what'] == 'base']
    assert set(b['form']) == {'A1own'}                                  # the linear setting's base is the linear one's
    fo = b[b['label'] != 'base']
    assert set(zip(fo['label'], fo['fold'])) == {(f'base-o{i}', str(i)) for i in range(4)} and len(fo) == 8
