"""Tests of experiments/E208_feedforward_glomerulus_gains.py (E208: the feedforward gains by glomerulus fitted from the fitted
model with the antennal lobe's connections with LNs and APL's gains, forms and output curve), on planted wirings, PN stages,
maps and files: every term at its start (the wiring, the table of PN rates, APL's weights, the curve, the breadth), a gain
that moves its own glomerulus alone, the ranges and doses of each form's numbers, the powers of profiles and the deals, the
breadth by source, odors and exponent, the lock (its draft, its counted table, its amendments), the budgets and the cap, the
lanes, the solves inside one-sided ranges, the folds (whose odors never enter), the choices on odors left out, the verdicts
and the order of the outcomes, the readings beside, and the whole flow on a planted linear and a planted saturating model. No
model is run."""
import dataclasses
import json
import subprocess

import numpy as np
import pandas as pd
import pytest

from experiments import E190_glomerulus_apl_site_fits as M
from experiments import E191_apl_output_maps as N
from experiments import E208_antennal_lobe_terms as L8
from experiments import E208_feedforward_glomerulus_gains as E

FREE = ['A', 'B', 'C', 'D', 'E', 'F']
MEGAMAT = ['2h', 'IaA', 'pa', '2-but', 'eb', 'ep', '6al', 't2h', '1-8ol', '1-5ol', '1-6ol', 'benz', 'ms', 'aa', 'va', 'Lin',
           'B-cit']
FEW16 = ['ornlna', 'pnlnshare', 'lnsc', 'lnadd', 'normadd', 'normsc', 'lnornb', 'lnpnq0', 'lnpnq1', 'latexc', 'aplboutonsc',
         'kckcsc', 'breadthk', 'mapn', 'mapcap', 'mapthr']
GAINS = ['pnkc', 'ornpn', 'aplbouton', 'boutonapl', 'aplkc', 'aplclaw', 'kcapl']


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
                      (PM, 'make_fixed_param_kc_simulator'), (PM, 'fit_mb_model')):
        monkeypatch.setattr(mod, name, refuse)
    for mod in (M, E):
        monkeypatch.setitem(mod.DIRS, 'results', tmp_path / mod.__name__ / 'results')
        monkeypatch.setitem(mod.DIRS, 'local', tmp_path / mod.__name__ / 'local')
    monkeypatch.setattr(M, 'free_glomeruli', lambda: list(FREE))
    monkeypatch.setattr(E, '_FRAMES', {})
    monkeypatch.setattr(E, '_STAGES', {})
    monkeypatch.setattr(E, 'SITES', dict(E.SITES))


def _design(**kw):
    """The committed lock's design, with changes."""
    return dict(json.loads(E.LOCK_COPY.read_text())['design'], **kw)


PROFILE = {g: float(np.log(v / 2.0)) for g, v in zip(FREE, (1, 2, 3, 1, 4, 1))}
COUNTED = {k: {g: v for g, v in zip(FREE, x)} for k, x in dict(
    orn_ln=(1, 2, 3, 1, 4, 1), pn_ln=(2, 1, 1, 3, 1, 1), ln_orn=(3, 1, 2, 1, 1, 1), ln_pn=(1, 1, 1, 2, 2, 5)).items()}


def _context(**kw):
    d = dict(profiles={t: dict(PROFILE) for t in E.GAIN_SITES}, lobe=L8.LobeContext(COUNTED, 1.3, 0.005))
    return E.ReadContext(**dict(d, **kw))


# ---------------------------------------------------------------------------
# every term at its start, and what a gain moves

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


def _at_start(sites):
    return {s: E.SITES[s].values({p: 0.0 for p in E.SITES[s].params()}) for s in sites}


def test_every_number_at_its_start_leaves_the_wiring_and_the_table_as_they_are():
    W, st, cx = _wiring(), _stage(), _context()
    pd.testing.assert_frame_equal(E.scale_wiring(W, _at_start(['pnkc'])['pnkc']), W, check_exact=True)
    own, rec = E.pn_table(st)
    pd.testing.assert_frame_equal(own, st.run(reading='preset'), check_exact=True)
    assert rec['clip'] is None
    pn = [s for s in E.SITES if E.SITES[s].enters == 'pn']
    assert set(pn) == {'ornpn', 'ornlna', 'pnlnshare', 'lnornb', 'lnpnq0', 'lnpnq1', 'latexc'}
    for sites in ([s] for s in pn), [pn]:
        for ss in sites:
            t, rec = E.pn_table(st, E.lobe_terms(_at_start(ss)), cx)
            pd.testing.assert_frame_equal(t, own, check_exact=True)
            assert rec['n_at_own'] == t.size and rec['kind'] == 'antennal-lobe terms'
    zero = {f'pow{t}': {'power': 0.0} for t in E.GAIN_SITES}
    act = E.acting(zero, cx)
    assert set(act) == set(E.GAIN_SITES) and not any(any(v.values()) for v in act.values())
    for s in ('lnsc', 'lnadd', 'normadd', 'normsc', 'aplboutonsc', 'kckcsc', 'mapn'):
        assert E.SITES[s].value(0.0) == 1.0
    for s in ('breadthk', 'mapcap', 'mapthr'):
        assert E.SITES[s].value(0.0) == 0.0


def test_a_gain_moves_its_own_glomerulus_against_the_rest():
    W = _wiring()
    out = E.scale_wiring(W, E.SITES['pnkc'].values({'B': np.log(2.0)}))
    from experiments import E75_glomerulus_apl_profile as E75
    g = E75.claw_glomeruli(W).astype(str).to_numpy()
    f = np.where(g == 'B', 2.0, 1.0)
    np.testing.assert_allclose(out.to_numpy(), W.to_numpy() * (f / f.mean())[:, None], rtol=1e-12)     # over the claws' mean
    st = _stage()
    own = E.pn_table(st)[0]
    t = E.lobe_terms({'ornpn': {'B': 2.0}})
    assert t.gains == pytest.approx({x: (2.0 if x == 'B' else 1.0) / (7 / 6) for x in FREE})
    up = E.pn_table(st, L8.LobeTerms(gains={'B': 2.0}))[0]
    rest = [x for x in own.index if x != 'B']
    pd.testing.assert_frame_equal(up.loc[rest], own.loc[rest], check_exact=True)
    strong = st.delta.loc['B'] > 20
    assert (up.loc['B'][strong] > own.loc['B'][strong]).all()
    with pytest.raises(ValueError):
        E.lobe_terms({'pnkc': {'A': 2.0}})


def test_a_table_stays_inside_what_the_pn_reaches():
    st = _stage()
    t, rec = E.pn_table(st, L8.LobeTerms(gains={g: 4.0 for g in FREE}))
    lo, hi = st.rate_bounds()
    assert (t.to_numpy() <= hi.to_numpy()).all() and (t.to_numpy() >= lo.to_numpy()).all()
    assert set(rec['clip']) >= {'n_clipped', 'share_clipped'}


def test_a_profiles_power_is_its_sites_gains_and_a_deal_moves_all_of_them():
    cx = _context()
    act = E.acting(dict(powpnkc={'power': 0.5}, normadd={'x': 0.2}), cx)
    assert act['pnkc'] == pytest.approx({g: 0.5 * PROFILE[g] for g in FREE}) and act['normadd'] == {'x': 0.2}
    both = E.acting(dict(powpnkc={'power': 0.5}, pnkc={'A': 0.1}), cx)['pnkc']
    assert both['A'] == pytest.approx(0.5 * PROFILE['A'] + 0.1)
    d = dict(zip(FREE, FREE[1:] + FREE[:1]))
    act = E.acting(dict(powpnkc={'power': 0.5}, ornpn={'B': 0.7}, normadd={'x': 0.2}), dataclasses.replace(cx, deal=d))
    assert act['pnkc'] == pytest.approx({g: 0.5 * PROFILE[d[g]] for g in FREE}) and act['ornpn']['A'] == 0.7
    assert act['ornpn']['B'] == 0.0 and act['normadd'] == {'x': 0.2}


def test_the_context_of_a_read_has_its_folds_profiles_and_its_deal():
    fold = [{g: float(i) for g in FREE} for i in range(4)]
    lock = dict(profiles={t: dict(all=PROFILE, folds=fold) if t == 'ornpn' else dict(all=PROFILE) for t in E.GAIN_SITES},
                lobe=dict(counted=COUNTED, kappa=1.3, q_max=0.005))
    c = E.context_of(lock, 2)
    assert c.profiles['ornpn'] == fold[2] and c.profiles['pnkc'] == PROFILE and not c.deal
    c = E.context_of(lock, None, 7)
    assert c.deal == E.deal_of(7) and sorted(c.deal.values()) == FREE and c.profiles['ornpn'] == PROFILE
    assert c.lobe.profiles['orn_ln'] == {g: COUNTED['orn_ln'][c.deal[g]] for g in FREE}         # the counted ones are dealt too


# ---------------------------------------------------------------------------
# the registry, the forms and their numbers

def test_the_registry_holds_the_designs_sites_and_refuses_a_bad_one():
    d = E.check_design(_design())
    assert set(d['cells']['FEW']) == {*FEW16, *(f'pow{s}' for s in GAINS)} and len(d['cells']['FEW']) == 23
    assert d['cells']['FF'] == GAINS[:2] and set(d['cells']['ALL']) == {*GAINS, *FEW16}
    assert {s for s in E.SITES if not E.SITES[s].by_glomerulus} == {*FEW16, *(f'pow{s}' for s in GAINS)}
    for s in GAINS:
        r = E.SITES[s].record()
        assert r['n_params'] == len(FREE) and r['bounds'] == [-E.S_MAX, E.S_MAX]
    ok = E.SITES['normsc']
    for bad in (dict(name='nor msc'), dict(enters='soma'), dict(bounds=(0.1, 0.5)), dict(link='power'),
                dict(enters='map', key='nokey'), dict(enters='power', key='nosite'), dict(enters='apl', key='')):
        with pytest.raises(ValueError):
            E.register_site(dataclasses.replace(ok, **bad))


def test_ranges_doses_and_scales_of_every_start():
    d = E.check_design(_design())
    for u, ss in d['starts'].items():
        for s in ss:
            f = E.Form(E.units_of(u), E.STARTS[s], 'bf')
            for x in d['cells']['FEW']:
                S = E.SITES[x]
                lo, hi = S.bounds_in(f.name)
                assert lo <= 1e-12 and hi >= -1e-12 and lo <= S.dose_in(f.name) <= hi and S.dose_in(f.name) != 0.0
                assert max(-lo, hi) == pytest.approx(E.S_MAX * S.scale_in(f.name))
    steep, sat = 'A1-P4-c', 'A1-S-b'
    np.testing.assert_allclose(np.exp(E.SITES['mapn'].bounds_in(steep)) * 4, [0.5, 6.0])
    assert E.SITES['mapn'].value(E.SITES['mapn'].dose_in(steep)) == pytest.approx(0.5)              # twice leaves the range
    np.testing.assert_allclose(np.array(E.SITES['mapcap'].bounds_in(sat)) + 0.5, [0.0, 0.75])
    np.testing.assert_allclose(np.exp(E.SITES['normadd'].bounds_in(steep)) * E.NORM_START, [10, 10000])
    kws = M._e171().base_kws('A1', 'real', 'megamat')
    assert kws['pn_inhadd'] == E.NORM_START
    with pytest.raises(ValueError):
        E.SITES['mapn'].bounds_in('A1')                                 # no curve, no exponent


def test_any_units_take_any_map():
    n = 0
    for u in E.APL_UNITS:
        for arm in (N.LINEAR, *N.ARMS, *E.LIN_ARMS, E.GAIN_LIN):
            f = E.Form(u, arm, 'bf')
            assert E.form_of(f.name) == f and f.name.isascii() and f.words and f.linear == f'A1bf{u}'
            n += 1
    assert n == 5 * 20 and E.form_of('A1') == E.Form() and E.form_of('A1G-D-cb') == E.Form('G', 'D-cb')
    f = E.form_of('A1L0-DLIN-b')
    assert f.gain and f.where == 'b' and E.base_form(f.name) == 'A1L0-D-c' and f.settings['n'] == 1.0
    assert E.base_form('A1L0-LIN-cb') == 'A1L0' and E.base_form('A1-P4-c') == 'A1-P4-c'
    for bad in ('F', 'A1X', 'A1-P9-c', 'A1-base', 'A1-', 'L0', 'A1-FZP4-c', 'A1Weak', 'A1L0weak'):
        with pytest.raises(ValueError):
            E.form_of(bad)


def test_tags_labels_and_the_box():
    f = 'A1bf-LIN-cb'
    assert E.read_tag(f, E.map_label('pnkc', 'DM2', f), 'megamat', 'real') == 'A1bf-LIN-cb-E208m-pnkc-DM2-x2_megamat_real'
    assert E.map_label('breadthk', 'k', f) == 'E208m-breadthk-k-xm1'
    with pytest.raises(ValueError):
        E.read_tag('A1', 'E208_x', 'megamat', 'real')
    names = ['pnkc:A', 'pnkc:B', 'lnpnq0:share', 'breadthk:k']
    CM = _cm(names, context=f)
    u = E.inside_box(CM, [9.0, -0.5, -1.0, 9.0])
    np.testing.assert_allclose(u, [E.S_MAX, -0.5, 0.0, 0.0])            # one-sided numbers stay on their side
    u = E.inside_box(CM, [0.0, -0.5, 9.0, -9.0])
    co = E.split_coords(names, u, f)
    assert co['pnkc'] == {'B': -0.5} and co['lnpnq0'] == {'share': pytest.approx(1.0)}
    assert co['breadthk'] == {'k': pytest.approx(-2.0)} and E.at_ends(names, u, f).tolist() == [False, False, True, True]


def _cm(names, A=None, r0=None, odors=None, stages=('kc_soma',), context='A1'):
    n = len(r0) if r0 is not None else 4
    return M.CellMap(cell='X', context=context, names=list(names), to_gains=np.eye(len(names)),
                     A=np.zeros((n, len(names))) if A is None else A, r0=np.ones(n) if r0 is None else r0, r0_perm={},
                     odors=odors or [(f'o{i}',) for i in range(n)], stage=np.array(['kc_soma'] * n), stages=stages)


# ---------------------------------------------------------------------------
# the design and the lock

def test_the_committed_lock_is_the_codes():
    lock = json.loads(E.LOCK_COPY.read_text())
    d = E.design_of(lock)
    assert lock['status'] in ('draft', 'final') and lock['bars']['megamat'] == E.BAR and d['read_cap'] == 3300
    assert lock['sites'] == {s: r for s, r in ((s, E._js(dict(E.SITES[s].record(), **_params(lock, s)))) for s in lock['sites'])}
    assert lock['lobe']['sha256'] == L8.COUNTED_SHA256 and lock['lobe']['dataset'] == 'malecns'
    assert len(lock['free_glomeruli']) == 36 and set(lock['profiles']) == set(GAINS)
    assert all(set(p['all']) == set(lock['free_glomeruli']) for p in lock['profiles'].values())
    assert len(lock['profiles']['ornpn']['folds']) == 4 and set(lock['lobe']['counted']) == set(L8.COUNTED)
    assert d['bases']['bf']['breadth']['source'] == 'fitted' and set(lock['breadth']['bf']) == set(E.ALL_WIRINGS)
    assert len(lock['spontaneous']['rates']) == 16
    assert E._sha_of(lock['entry_text']) == lock['entry_sha256'] and '3,300' in lock['entry_text']
    assert [c['id'] for c in lock['choices']] == [c['id'] for c in E.CHOICES]


def _params(lock, s):
    """The 36 glomeruli in place of the test's six."""
    return {k: lock['sites'][s][k] for k in ('params', 'n_params')} if E.SITES[s].by_glomerulus else {}


def test_the_reads_that_a_step_can_ask_for_are_the_entrys(monkeypatch):
    monkeypatch.setattr(M, 'free_glomeruli', lambda: [f'g{i}' for i in range(36)])
    d = E.check_design(_design())
    r = E.reads_per_step(d)
    assert {k: r[k] for k in '12345'} == {'1': 830, '2': 828, '3': 936, '4': 320, '5': 240}
    assert r['0'] == 44 and r['refs'] == 12 and sum(r.values()) == 3210 <= d['read_cap'] == 3300
    assert {c: E.n_params(E.cell_sites(d, c)) for c in ('FEW', 'FF', 'FFLN', 'ALL')} == dict(FEW=23, FF=72, FFLN=88, ALL=268)
    assert len(E.identities_wanted(d)) == 10
    tight = [dict(s, budget=829) if s['id'] == '1' else s for s in d['steps']]
    with pytest.raises(ValueError, match='budgets'):
        E.check_design(_design(steps=tight))


def test_the_orn_pn_site_comes_out_by_the_locks_setting():
    d = E.check_design(_design(sites_off=['ornpn']))
    assert E.cell_sites(d, 'FF') == ['pnkc'] and E.cell_sites(d, 'Sornpn') == []
    assert 'powornpn' not in E.cell_sites(d, 'FEW') and len(E.cell_sites(d, 'FEW')) == 22
    assert not E.row_open(dict(sites='pnkc ornpn'), d)[0] and not E.row_open(dict(sites='powornpn'), d)[0]
    assert E.row_open(dict(sites='pnkc ornlna'), d)[0]
    assert E.fit_id('one', 'lin', 'FF', d['sites_off']) == 'one-lin-FF-noornpn'
    assert E.cell_sites(E.check_design(_design(sites_off=['pnkc'])), 'FF') == ['ornpn']


def test_a_wrong_design_is_refused():
    ok = _design()
    bad = [dict(cells=dict(ok['cells'], FF=['nosite'])), dict(cells=dict(ok['cells'], FF=[])),
           dict(cells={k: v for k, v in ok['cells'].items() if k != 'FF'}), dict(starts=dict(one=['steep'])),
           dict(starts=dict(one=['lin', 'nostart'])), dict(starts=dict(L0=['lin'])), dict(sites_off=['normadd']),
           dict(bases={}), dict(bases=dict(Bf=ok['bases']['bf'])), dict(base_rule=dict(ok['base_rule'], within=-1)),
           dict(bases=dict(bf=dict(ok['bases']['bf'], breadth=dict(source='nosource')))), dict(gates={}),
           dict(steps=ok['steps'][:-1]), dict(map_wirings=['M1']), dict(fold_breadth=None)]
    for b in bad:
        with pytest.raises((ValueError, KeyError)):
            E.check_design(_design(**b))


def _final_lock(monkeypatch, tmp_path, design=None):
    """A final lock in temporary files, its derived parts planted."""
    fold = [dict(PROFILE)] * 4
    for name, f in dict(entry_text=lambda spec: 'the entry\n', standing_bars=lambda: dict(megamat=E.BAR),
                        fitted_losses=lambda: dict(fit=0.9), lock_lobe=lambda: dict(sha256=L8.COUNTED_SHA256),
                        lock_profiles=lambda folds: {t: dict(all=PROFILE, folds=fold) for t in E.GAIN_SITES},
                        breadth_record=lambda b, w, rec: dict(sha256=b.source), saved_breadth=lambda w: None,
                        spontaneous_rates=lambda: dict(rates={})).items():
        monkeypatch.setattr(E, name, f)
    monkeypatch.setattr(N, 'reference', lambda c, w, p: 90.0)
    monkeypatch.setattr(M, 'e184_lock', lambda: dict(sha256='x'))
    monkeypatch.setattr(M, '_megamat_odors', lambda: list(MEGAMAT))
    p = tmp_path / 'E208_lock.json'
    p.write_text(json.dumps(dict(status='draft', design=design or _design())))
    monkeypatch.setattr(E, 'LOCK_COPY', p)
    E.write_lock(final=True)
    return p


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


def test_a_final_lock_amendments_and_the_second_copy(monkeypatch, tmp_path):
    p = _final_lock(monkeypatch, tmp_path)
    with pytest.raises(PermissionError, match='copy-lock'):
        E.require_lock(check_git=False)
    E.copy_lock(check_git=False)
    lock = E.require_lock(check_git=False)
    assert lock['design']['sites_off'] == [] and lock['breadth']['bf']['P3'] == dict(sha256='fitted')
    with pytest.raises(RuntimeError, match='final'):
        E.write_lock()
    before = json.loads(p.read_text())
    with pytest.raises(ValueError):
        E.write_amendment({'sites_off': ['ornpn']}, ' ')
    with pytest.raises(ValueError):
        E.write_amendment({'cells': {}}, 'not a thing an amendment changes')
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
    E.write_amendment({'gates': {'max_points': 3}, 'read_cap': 3400}, 'two numbers')
    E.copy_lock(check_git=False)
    d = E.require_lock(check_git=False)['design']
    assert d['gates']['max_points'] == 3 and d['gates']['tie'] == 0.005 and d['read_cap'] == 3400
    p.write_text(json.dumps(dict(json.loads(p.read_text()), base='another')))
    with pytest.raises(PermissionError):
        E.require_lock(check_git=False)


def test_a_site_or_a_counted_table_that_is_not_the_locks_is_refused(monkeypatch, tmp_path):
    _final_lock(monkeypatch, tmp_path)
    E.copy_lock(check_git=False)
    kept = E.SITES['pnkc']
    E.SITES['pnkc'] = dataclasses.replace(kept, bounds=(-1.0, 1.0))
    with pytest.raises(PermissionError, match='pnkc'):
        E.require_lock(check_git=False)
    E.SITES['pnkc'] = kept
    E.require_lock(check_git=False)
    monkeypatch.setattr(L8, 'COUNTED_SHA256', 'f' * 64)
    with pytest.raises(PermissionError):
        E.require_lock(check_git=False)
    t = tmp_path / 'class_glomeruli.csv'
    t.write_text('dataset\nx\n')
    with pytest.raises(ValueError, match='sha256'):
        L8.counted_table(t)                                             # not the table of that sha256


def test_the_identities_state_follows_the_lock_and_the_design():
    lock = dict(sha256='s', design=_design())
    want = E.identities_wanted(lock['design'])
    assert want[:5] == ('wiring@real', 'table@real', 'apl@real', 'curve@real', 'breadth@real')
    assert {s for p in E.PATHS.values() for s in p} == set(E.SITES)     # no number without its identity
    rec = {k: dict(exact=True, lock_sha256='s') for k in want}
    assert E.identity_state(lock, rec) == 'exact'
    assert E.identity_state(lock, dict(rec, **{'apl@M1': dict(exact=False, lock_sha256='s')})) == 'failed'
    assert E.identity_state(lock, dict(rec, **{'apl@M1': dict(exact=True, lock_sha256='old')})) == 'missing'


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


def test_profiles_keep_every_digit_and_are_never_rewritten():
    co = {'B': 0.1 + 0.2, 'A': -1.2345678901234567, 'C': 0.0}
    name, sha = E.write_profile('p', co)
    assert E.load_profile(name, sha) == {'A': co['A'], 'B': co['B']}
    E.write_profile('p', co)
    with pytest.raises(RuntimeError):
        E.write_profile('p', dict(co, A=0.5))
    with pytest.raises(RuntimeError):
        E.load_profile(name, 'f' * 64)


# ---------------------------------------------------------------------------
# the read list and the lanes

def _rows(n=6, form='A1bf-LIN-cb'):
    return E.map_rows('pnkc', '2', form)[:n]


def test_budgets_and_the_cap_refuse_and_leave_the_list_alone():
    d = _design()
    rows = _rows()
    assert [r['wiring'] for r in rows] == ['real'] * 6                  # the maps are read on the hemibrain alone
    assert len(E.append_reads(rows, d)) == 6 == len(E.append_reads(rows, d))
    tight = _design(steps=[dict(s, budget=8) if s['id'] == '2' else s for s in d['steps']])
    with pytest.raises(RuntimeError, match='budget'):
        E.append_reads(E.map_rows('ornpn', '2', 'A1bf-LIN-cb'), tight)
    assert len(E.read_list()) == 6
    assert E.over_budget({'0': 35, '1': 830}, d) == {} and E.over_budget({'0': 36}, d) == {'0': 46}      # ten identities
    assert E.over_budget({'1': 831}, d) == {'1': 831} and E.over_budget({'nostep': 1}, d) == {'nostep': 1}
    n = {'0': 35, '1': 830, '2': 828, '3': 936, '4': 320, '5': 240, 'refs': 12}
    assert E.over_budget(n, dict(d, read_cap=3211)) == {} and E.over_budget(n, dict(d, read_cap=3210)) == {'cap': 3211}


def test_a_listed_map_read_must_be_the_locks():
    d = _design()
    rl = E.append_reads(_rows() + E.map_rows('mapn', '1', 'A1bf-P4-c'), d)
    E.check_listed(rl, dict(design=d))
    rl.loc[3, 'profiles'] = rl.loc[4, 'profiles']
    with pytest.raises(RuntimeError, match='not the lock'):
        E.check_listed(rl, dict(design=d))


def test_a_curve_waits_for_its_units_linear_base(monkeypatch):
    monkeypatch.setattr(E, 'e191_base_tag', lambda form, wiring: None)
    row = dict(form='A1bfG-P4-c', wiring='real', panel='validation2')
    assert E.row_waits(row) == "A1bfG's base" and not E.row_waits(dict(row, form='A1bfG-D-c'))
    assert E.row_waits(dict(row, form='A1bfG-LIN-cb')) and E.row_waits(dict(row, form='A1bf-DLIN-b'))
    assert not E.row_waits(dict(row, form='A1-P4-c')) and not E.row_waits(dict(row, form='A1bfG'))
    assert [r['form'] for r in E.base_rows('A1bfG-P4-c', '0', ['real'])] == ['A1bfG', 'A1bfG-P4-c']
    assert [r['form'] for r in E.base_rows('A1bfG-LIN-cb', '0', ['real'])] == ['A1bfG']
    assert [r['form'] for r in E.base_rows('A1bf-DLIN-b', '0', ['real'])] == ['A1bf', 'A1bf-D-c']
    d = E.read_dirs()[0]
    (d / f"{E.read_tag('A1bfG', 'base', 'megamat', 'real')}_run.json").write_text('{}')
    assert not E.row_waits(row) and [r['form'] for r in E.base_rows('A1bfG-P4-c', '0', ['real'])] == ['A1bfG-P4-c']


def test_a_lane_takes_what_is_open_once_and_resumes(monkeypatch):
    d = _design(sites_off=['ornpn'])
    rows = E.map_rows('pnkc', '2', 'A1') + E.map_rows('ornpn', '2', 'A1')
    E.append_reads(rows, _design())
    lock = dict(design=d, sha256='s')
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: dict(lock))
    monkeypatch.setattr(E, 'require_clean', lambda: None)
    monkeypatch.setattr(E, 'sites_off_now', lambda lock: ['ornpn'])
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
    assert E.part_read('t-1', reverse=True, max_rss_gb=None, log=lambda *a: None) == 5
    assert first not in ran and all('pnkc' in t for t in ran) and ran[0] == rows[5]['tag']
    assert E.part_read('t-2', max_rss_gb=None, log=lambda *a: None) == 0

    def fail(row, lock):
        raise RuntimeError('a failed read')
    monkeypatch.setattr(E, 'run_read', fail)
    monkeypatch.setattr(E, 'row_open', lambda row, design: (True, ''))
    with pytest.raises(RuntimeError, match='a failed read'):
        E.part_read('t-3', max_rss_gb=None, log=lambda *a: None)
    assert not (E.out_dir() / 'claims' / rows[6]['tag']).exists()       # the claim of a failed read is released
    monkeypatch.setattr(E, 'identity_state', lambda lock: 'failed')
    with pytest.raises(RuntimeError, match='outcome'):
        E.part_read('t-4')
    monkeypatch.setattr(E, 'identity_state', lambda lock: 'missing')
    assert E.part_read('t-5', log=lambda *a: None) == 0


def test_a_rate_that_is_not_held_is_told():
    ok = dict(rate_on=0.0915, frac_on_target=0.0915, rate_off=0.2, frac_off_target=0.2, at_bound_thr=False, at_bound_apl=False)
    rows = [dict(ok, tag='a'), dict(ok, tag='b', at_bound_apl=True), dict(ok, tag='c', rate_on=0.0971), dict(ok, tag='d', rate_off=0.2049)]
    pd.DataFrame(rows).to_csv(E.out_dir() / 'reads_h_0.csv', index=False)
    assert E.reads_held() == dict(a=True, b=False, c=False, d=True)


# ---------------------------------------------------------------------------
# a read's glue, the simulator stubbed

def _by_odor(last):
    return pd.DataFrame([[1, 6], [7, 0], [4, last]], index=pd.Index([1, 2, 3], name='kc_id'))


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
    p0 = dict(fixed_thr=100.0, wAPLKC_scale=2.0, wAPLPN_scale=0.5, wKCKC_scale=0.1)
    mp = NS()
    rv = NS(kc=NS(thr=np.ones(6)))
    bw = {c: pd.Series(np.ones(12)) for c in M._e183().CELLS}

    def build(wiring, panel, params, kws=None, W=None, **k):
        b = NS(info=dict(e163_W_sha256='w'), vars=lambda: (mp, rv, None), orn=orn, meta={}, W=W)
        seen['builds'].append(dict(wiring=wiring, panel=panel, kws=dict(kws), W=W, params=dict(params)))
        return b

    def hold(built, params, targets, size, label, gain):
        seen.update(targets=targets, gain=gain, held_from=dict(params))
        return dict(on=(cond['on']['responses'], counts), off=(cond['off']['responses'], counts), params=dict(params),
                    params_off=dict(params, wAPLKC_scale=0.0), thr_factor=1.0, apl_factor=1.0, at_bound_thr=False,
                    at_bound_apl=False, n_sims=2)

    def set_curve(b, form, ref, settings):
        seen['curve'] = dict(form=form.name, ref=ref, settings=settings)
        return dict(arm=form.arm)

    def weights(w, gains, breadth=None):
        seen.update(gains={k: dict(v) for k, v in gains.items()}, breadth=breadth)
        return bw, bw, W, dict(parts=[])
    F = NS(read_targets=lambda *a: (10, 5, 0.3, 0.1))
    for mod, name, f in ((E, 'start_of', lambda wiring, panel: (dict(p0), start)), (E, 'panel_orn', lambda panel: orn),
                         (E, 'fitted_stage', lambda *a: (st, dict(port='ok'))), (E, 'apl_weights', weights),
                         (E, 'set_form_units', lambda built, form, wiring, W: ('reader', dict(n_units=3)) if form.units
                          else (None, None)), (E, 'set_map', set_curve), (E, 'one_reader', lambda form, mp: form.name),
                         (E, 'form_reference', lambda form, wiring: 2.0 if form.settings else None),
                         (E, 'breadth_series', lambda b, w: pd.Series([7.0, 7.0, 14.0], index=[1, 2, 3])),
                         (E, 'breadth_counts', lambda b, w: (_by_odor(10), 'ab')),
                         (M, '_family_module', lambda: contextlib.nullcontext(F)), (R, 'require_lock', lambda: {}),
                         (M._e171(), 'base_kws', lambda *a: dict(pn_inhadd=7.0, pn_inhsc=368.0)),
                         (M._e161(), 'family_counts', lambda run: (10, 5)), (E163, 'build_model', build),
                         (M._e187(), '_set_cells', lambda b, w: b.info.update(
                             base='F', e183_weights_sha256={c: 's' for c in M._e183().CELLS})),
                         (N, 'hold', hold), (N, 'check_form', lambda b, f: seen.update(form=f)),
                         (B, 'run_stages', lambda pt, b, p, po, claw_reader=None: (seen.update(reader=claw_reader),
                                                                                   cond)[1]),
                         (E135, 'run_pn_check', lambda *a, **k: (seen['checks'].append(a[2]), dict(ok=True))[1]),
                         (M._e162(), 'apl_off_check', lambda h, s: dict(against=s.tag)),
                         (M._e162(), 'potentials_table', lambda r, n: pd.DataFrame({'u': range(n)}))):
        monkeypatch.setattr(mod, name, f)
    return dict(seen=seen, W=W, stage=st, orn=orn, start=start, p0=p0)


def test_the_identities_take_every_number_through_its_path_with_nothing_changed(stubbed):
    seen = stubbed['seen']
    r = E.identity('wiring@real')
    assert r['exact'] and r['params_equal_start'] and seen['targets'] == (10, 5)
    pd.testing.assert_frame_equal(seen['builds'][-1]['W'], stubbed['W'], check_exact=True)
    kws = dict(pn_inhadd=7.0, pn_inhsc=368.0)
    assert seen['builds'][-1]['kws'] == kws and not seen['checks']
    assert E.identity('table@M1')['exact'] and seen['builds'][-1]['W'] is stubbed['W']
    st = L8.stage_at(stubbed['stage'], kws)
    k = dict(seen['builds'][-1]['kws'])
    np.testing.assert_array_equal(k.pop('pn_rates').to_numpy(), st.run(reading='preset').to_numpy())
    assert {x: k[x] for x in kws} == kws and k['ln_inhsc'] == 500.0 and k['ln_inhadd'] == 200.0 and len(seen['checks']) == 1
    assert E.identity('apl@real')['exact'] and set(seen['gains']) == set(E.APL_SITES)
    assert not any(any(v.values()) for v in seen['gains'].values()) and seen['builds'][-1]['params'] == stubbed['p0']
    assert E.identity('curve@real')['exact']
    assert seen['curve'] == dict(form='A1-LIN-cb', ref=2.0, settings=dict(n=1.0, ceiling=np.inf, thr=0.0))
    r = E.identity('breadth@M1')
    assert r['exact'] and r['sum_over_odors_is_the_series'] and seen['breadth'] == E.Breadth() and seen['builds'][-1]['wiring'] == 'M1'


def test_an_identity_that_differs_is_not_exact(stubbed, monkeypatch):
    monkeypatch.setattr(E, 'breadth_counts', lambda b, w: (_by_odor(9), 'ab'))
    assert E.identity('breadth@real')['exact'] is False                 # the counts are not those of the series
    c = stubbed['start'].conditions
    stubbed['start'].conditions = {k: dict(v, spike_counts=v['spike_counts'] + 1) for k, v in c.items()}
    r = E.identity('wiring@real')
    assert r['exact'] is False and any(v for v in r['differ'].values())


def test_a_read_takes_every_site_and_form_at_once(stubbed):
    seen, st = stubbed['seen'], stubbed['stage']
    co = dict(pnkc={'A': np.log(2)}, ornpn={'B': np.log(0.5)}, aplkc={'C': 0.3}, powkcapl={'power': 1.0}, lnornb={'b': 1.0},
              normadd={'x': np.log(2)}, lnsc={'x': np.log(3)}, aplboutonsc={'x': np.log(4)}, mapn={'n': np.log(1.5)},
              breadthk={'k': -0.5})
    rr = E.hold_and_run(E.form_of('A1L0-P4-c'), 'P3', 'megamat', co, 'x', _context())
    b = seen['builds'][-1]
    pd.testing.assert_frame_equal(b['W'], E.scale_wiring(stubbed['W'], {'A': 2.0}))
    assert b['kws']['pn_inhadd'] == pytest.approx(14.0) and b['kws']['ln_inhsc'] == pytest.approx(1500.0)
    assert b['params']['wAPLPN_scale'] == pytest.approx(2.0) and b['params']['wKCKC_scale'] == 0.1
    assert seen['held_from'] == b['params'] and seen['gain'] is False and seen['reader'] == 'reader'
    want = E.pn_table(L8.stage_at(st, dict(pn_inhadd=b['kws']['pn_inhadd'], pn_inhsc=368.0, ln_inhsc=b['kws']['ln_inhsc'])),
                      E.lobe_terms({'ornpn': {'B': 0.5}, 'lnornb': {'b': 1.0}}), _context())[0]
    pd.testing.assert_frame_equal(rr['pn_table'], want)
    assert seen['gains'] == {'aplkc': {'C': 0.3}, 'kcapl': PROFILE} and seen['breadth'] == E.Breadth(exponent=1.5)
    assert seen['curve']['settings']['n'] == pytest.approx(6.0)
    assert rr['apl_off']['against'] is None and rr['form']['units'] == 'L0' and rr['built'].info['base'] == 'A1'
    assert rr['coords'] == {s: dict(v) for s, v in co.items()} and 'powkcapl' not in rr['acting']
    rr = E.hold_and_run(E.form_of('A1L0'), 'P3', 'megamat', dict(aplkc={'C': 0.3}), 'x')
    assert rr['apl_off']['against'] == 'start_run' and rr['pn_table'] is None      # nothing upstream of APL is changed
    assert 'pn_rates' not in seen['builds'][-1]['kws']                  # no table where no term needs one
    E.hold_and_run(E.form_of('A1'), 'P3', 'megamat', dict(normadd={'x': 0.1}), 'x')
    assert 'pn_rates' not in seen['builds'][-1]['kws'] and seen['reader'] == 'A1'
    E.hold_and_run(E.form_of('A1-DLIN-b'), 'P3', 'megamat', {}, 'x')
    assert seen['gain'] is True


def test_a_panels_table_holds_that_panels_odors_only(stubbed, monkeypatch):
    own = stubbed['orn'].iloc[:, :3]
    from experiments import E135_antennal_lobe_dendrites as E135
    st = stubbed['stage']
    st3 = E135.PNStage(st.delta.iloc[:, :3], pd.Series(st.spont, index=st.delta.index))
    monkeypatch.setattr(E, 'panel_orn', lambda panel: own)
    monkeypatch.setattr(E, 'fitted_stage', lambda wiring, panel, p, k: (st3, dict(panel=panel)))
    rr = E.hold_and_run(E.form_of('A1'), 'P3', 'validation2', dict(ornpn={'B': 0.4}), 'x')
    assert list(rr['pn_table'].columns) == list(own.columns) == list(stubbed['seen']['builds'][-1]['kws']['pn_rates'].columns)
    assert rr['pn']['stage'] == dict(panel='validation2')


def test_a_listed_read_takes_its_folds_breadth_and_profiles_and_its_deal(stubbed, monkeypatch):
    seen = stubbed['seen']
    fold = [{g: 0.1 * i for g in FREE} for i in range(4)]
    lock = dict(design=_design(), fit_rules=dict(folds=[['ms'], ['eb', 'pa'], [], []]), sha256='s',
                breadth=dict(bf={w: dict(sha256='x') for w in E.ALL_WIRINGS}),
                profiles={t: dict(all=PROFILE, folds=fold) for t in E.GAIN_SITES}, lobe=dict(counted=COUNTED, kappa=1.3, q_max=0.1))
    monkeypatch.setattr(E, 'breadth_record', lambda b, w: dict(sha256='x'))
    fit = dict(fit='f', cell='FEW', sites=['powaplkc'], names=['powaplkc:power'], context='A1bf')
    one = 1.0 / E.SITES['powaplkc'].scale_in('A1bf')

    def run(form='A1bf', panel='megamat', **kw):
        row = E.point_rows(dict(fit, context=form), 'E208f-x', [one], 'fit', '1', ['P3'], panel=panel, **kw)[0]
        E.run_read({k: '' if v is None else str(v) for k, v in dict(dict.fromkeys(E.LIST_COLUMNS, ''), **row).items()}, lock)
        return seen['breadth'], seen['gains']['aplkc']
    assert run() == (E.Breadth('fitted'), pytest.approx(PROFILE))
    br, g = run(fold=1)
    assert br == E.Breadth('fitted', without=('eb', 'pa')) and g == pytest.approx(fold[1])
    br, g = run(deal=11)
    assert br == E.Breadth('fitted') and g == pytest.approx({x: PROFILE[y] for x, y in E.deal_of(11).items()})
    monkeypatch.setattr(E, 'panel_abbrevs', lambda p: ['paa', 'ms'])
    assert run(panel='validation2', without='validation2')[0] == E.Breadth('fitted', without=('ms', 'paa'))
    assert run(panel='apl16', without='apl16')[0] == E.Breadth('fitted', 'megamat+validation2', ('ms', 'paa'))
    assert run('A1')[0] is None                                         # the fitted model's weights as they are
    assert run('A1', fold=0)[0] == E.Breadth('record', without=('ms',))
    monkeypatch.setattr(E, 'breadth_record', lambda b, w: dict(sha256='other'))
    with pytest.raises(RuntimeError, match='breadth'):
        run()


def test_a_saved_read_and_its_variants_row(stubbed, monkeypatch, tmp_path):
    from experiments import E183_glomerulus_apl_screen as E183
    from kcq import stage_readings as R
    saved = {}
    monkeypatch.setattr(R, 'save_step3_run', lambda tag, out, meta, orn, info, dirs: saved.update({tag: info}))
    monkeypatch.setattr(E183, 'factors_tables', lambda w, rr: (pd.DataFrame({'a': [1]}), pd.DataFrame({'b': [1]})))
    monkeypatch.setattr(E183, 'read_coresponse', lambda *a: dict(co_value=0.5))
    monkeypatch.setattr(E.H, 'model_provenance', lambda orn_deltas=None: dict(p=1))
    fit = dict(fit='one-lin-FF', cell='FF', sites=['pnkc', 'ornpn'], names=['pnkc:A', 'ornpn:B'], context='A1')
    row = E.append_reads(E.point_rows(fit, 'E208f-one-lin-FF-s1-ridge-x1', [0.2, -0.1], 'fit', '2', ['real'], size=1.0),
                         _design()).to_dict('records')[0]
    lock = dict(sha256='s', design=_design(), fit_rules=dict(folds=[]), profiles={},
                lobe=dict(counted=COUNTED, kappa=1.3, q_max=0.1))
    rec = E.save_read(row, E.run_read(row, lock), 't-1', lock)
    assert rec['value_max'] == pytest.approx(np.exp(0.2)) and rec['value_min'] == pytest.approx(np.exp(-0.1))
    assert rec['fixed_thr'] == 100.0 and rec['off_wAPLKC_scale'] == 0.0 and rec['pn_rates_set'] is True
    info = saved[row['tag']]
    assert info['coords'] == dict(pnkc={'A': 0.2}, ornpn={'B': -0.1}) and info['apl_form'] == 'A1'
    assert info['model_kws']['pn_inhadd'] == 7.0
    json.dumps(info)
    got = pd.read_csv(E.read_dirs()[0] / f"{row['tag']}_params.csv")
    assert got['site'].tolist() == ['pnkc', 'ornpn'] and E.done_tags() == {row['tag']}
    arch = tmp_path / 'arch' / 'read'
    arch.mkdir(parents=True)
    (arch / f"{row['tag']}_run.json").write_text(json.dumps(info))
    v = E.write_variants(tmp_path / 'arch')
    assert v.loc[0, 'variant'] == row['tag'] and v.loc[0, 'apl_units'] == 'one' and v.loc[0, 'fit'] == 'one-lin-FF'
    (arch / 'other_run.json').write_text('{}')
    with pytest.raises(ValueError):
        E.write_variants(tmp_path / 'arch')


# ---------------------------------------------------------------------------
# the curve and the breadth

def test_a_curves_settings_move_from_the_forms_own():
    f = E.form_of('A1-LIN-cb')
    assert f.settings == dict(n=1.0, ceiling=np.inf, thr=0.0)
    neutral = {s: {p: 0.0 for p in E.SITES[s].params()} for s in ('mapn', 'mapcap', 'mapthr')}
    for name in ('A1-LIN-b', 'A1-P2-cb', 'A1G-H-c', 'A1L0-S-b', 'A1-T67-c', 'A1-P1p5-cb', 'A1-DLIN-b'):
        g = E.form_of(name)
        assert E.map_settings(g) == g.settings == E.map_settings(g, neutral)
        if g.map in N.ALL_CURVES:
            assert g.settings == {k: N.ALL_CURVES[g.map][k] for k in ('n', 'ceiling', 'thr')}
    c = E.map_settings(f, dict(mapn={'n': np.log(3)}, mapcap={'invceiling': 0.25}, mapthr={'thr': 0.1}))
    assert c['n'] == pytest.approx(3) and c['ceiling'] == 4.0 and c['thr'] == 0.1
    assert E.map_settings(E.form_of('A1-S-c'), {'mapcap': {'invceiling': 0.25}})['ceiling'] == pytest.approx(4 / 3)
    assert E.map_settings(E.form_of('A1-S-c'), {'mapcap': {'invceiling': -0.5}})['ceiling'] == np.inf
    for form, val in (('A1', dict(mapn={'n': 0.5})), ('A1-D-c', dict(mapn={'n': 0.5})),
                      ('A1-S-c', dict(mapcap={'invceiling': 0.6})), ('A1-T67-c', dict(mapthr={'thr': 0.4}))):
        with pytest.raises(ValueError):
            E.map_settings(E.form_of(form), val)


def test_a_map_is_e191s_unless_its_settings_move(monkeypatch):
    from types import SimpleNamespace as NS
    from pyolfsysm import mb_model as PM
    seen = []
    monkeypatch.setattr(N, 'apply_arm', lambda b, arm, ref=None: dict(arm=arm, ref=ref))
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
    assert seen == [want] and rec == dict(want, arm='P4-cb')             # E191's own but for the exponent
    rec = E.set_map(built, E.form_of('A1-LIN-cb'), 2.0, E.form_of('A1-LIN-cb').settings)
    assert {k: rec[k] for k in N.curve_params('LIN-cb', 2.0)} == N.curve_params('LIN-cb', 2.0)
    assert rec['apl_curve_n'] == 1.0 and rec['apl_curve_thr'] == 0.0 and 'apl_curve_ceiling' not in rec
    g = E.form_of('A1-DLIN-b')
    rec = E.set_map(built, g, 2.0, g.settings)                          # the gain at the claws, then the curve at the boutons
    assert rec['arm'] == 'DLIN-b' and rec['ref'] is None and [k for k in rec if k in N.CURVE_SWITCHES['cb']] == \
        list(N.CURVE_SWITCHES['b'])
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


def test_a_curves_reference_is_its_units_linear_base_on_megamat(monkeypatch):
    from types import SimpleNamespace as NS
    run = NS(conditions=dict(on=dict(apl=pd.DataFrame({'win': np.ones(5)}))))
    monkeypatch.setattr(N, 'reference', lambda c, w, p: {'A1megamat': 2.5}[c + p])
    monkeypatch.setattr(E, 'load_run', lambda tag: run if tag == 'A1bfG-base_megamat_real' else None)
    assert E.form_reference(E.form_of('A1-P4-c'), 'real') == 2.5
    assert E.form_reference(E.form_of('A1bfG-P4-c'), 'real') == 1.0 == E.form_reference(E.form_of('A1bfG-LIN-cb'), 'real')
    assert E.form_reference(E.form_of('A1bfG-D-c'), 'real') is None
    with pytest.raises(FileNotFoundError):
        E.form_reference(E.form_of('A1bfG-P4-c'), 'M1')


@pytest.fixture
def planted_breadth(monkeypatch):
    """Four stimuli of three inputs on three KCs, the breadth of record their APL16 sum, the fitted model's own runs on two
    panels, and planted APL weights."""
    from types import SimpleNamespace as NS
    from experiments import E83_cross_wiring_fit as E83
    E161, E183 = M._e161(), M._e183()
    kc = pd.Index([1, 2, 3], name='kc_id')
    keys = ['m|ms @ -3', 'm|aa @ -3', 'v|paa @ -4', 'm|eb @ -3']
    counts = pd.DataFrame([[1, 5, 2, 0], [0, 9, 4, 3], [7, 0, 0, 0]], index=kc, columns=keys, dtype=float)
    st = pd.DataFrame(dict(key=keys, abbrev=['ms', 'aa', 'paa', 'eb'], inputs=['megamat+apl16', 'megamat', 'validation2+apl16',
                                                                              'megamat+apl16']))
    rec = pd.Series([3.0, 7.0, 7.0], index=kc)
    claws = pd.MultiIndex.from_arrays([[1, 1, 2, 3], [0, 1, 2, 3]], names=['kc_id', 'claw_id'])
    wn = {k: pd.Series(x, index=claws) for k, x in dict(wAPLKC=[0.3, 0.7, 1.1, 1.9], wKCAPL=[1.0, 2.0, 3.0, 4.0]).items()}
    wn.update({k: pd.Series([1.0, 2.0]) for k in ('wAPLPN', 'wPNAPL')})
    monkeypatch.setattr(E83, 'wiring_parts', lambda w: dict(wnorm=wn, breadth=rec, W=_wiring()))
    monkeypatch.setattr(E161, 'on_hand_counts', lambda w: counts)
    monkeypatch.setattr(E161, 'on_hand', lambda: (None, st))
    ix = pd.MultiIndex.from_arrays([[1, 2, 3], ['ab'] * 3], names=['kc_id', 'kc_type'])
    own = dict(apl16=pd.DataFrame([[4, 1], [2, 2], [0, 8]], index=ix, columns=['ms @ -3', 'eb @ -3']),
               megamat=pd.DataFrame([[1, 5], [2, 2], [0, 3]], index=ix, columns=['ms @ -3', 'aa @ -3']),
               validation2=pd.DataFrame([[1, 9], [2, 0], [0, 1]], index=ix, columns=['ms @ -3', 'paa @ -4']))
    monkeypatch.setattr(E, 'start_of', lambda w, p: ({}, NS(conditions=dict(off=dict(spike_counts=own[p])))))
    monkeypatch.setattr(E183, 'arm_weights', lambda spec, bw, W, prof: ({c: bw[c] * np.exp(sum(
        float(v.sum()) for v in prof.values())) for c in E183.CELLS}, dict(parts=[p.__dict__ for p in spec.parts])))
    return dict(rec=rec, wn=wn, E183=E183)


def test_the_default_breadth_is_the_present_fits(planted_breadth):
    rec, cells = planted_breadth['rec'], planted_breadth['E183'].CELLS
    assert E.Breadth() == E.Breadth('record', 'apl16', (), M._e171().BASES['A1'].apl_exp) and E.Breadth().of_record
    assert E.breadth_series(E.Breadth(), 'real') is rec
    kept = E.breadth_series(E.Breadth(without=('va',)), 'real')          # the same sum taken from the counts by odor
    pd.testing.assert_series_equal(kept, rec, check_exact=True, check_names=False)
    pd.testing.assert_series_equal(E.saved_breadth('real'), rec, check_exact=True, check_names=False)
    for gains in ({}, dict(aplkc={'A': 0.3}, kcapl={'B': -0.2})):
        w0, b0, W0, r0 = E.apl_weights('real', gains)
        w1, b1, W1, r1 = E.apl_weights('real', gains, E.Breadth())
        for c in cells:
            pd.testing.assert_series_equal(w1[c], w0[c], check_exact=True, check_names=False)
            pd.testing.assert_series_equal(b1[c], b0[c], check_exact=True, check_names=False)
        assert r0['parts'] == r1['parts'] and W0.equals(W1)


def test_a_breadth_by_source_odors_and_exponent(planted_breadth):
    wn = planted_breadth['wn']

    def series(**kw):
        return E.breadth_series(E.Breadth(**kw), 'real').tolist()
    assert series(without=('ms',)) == [2.0, 7.0, 0.0] and series(panel='megamat') == [6.0, 12.0, 7.0]
    assert series(source='fitted') == [5.0, 4.0, 8.0]
    assert series(source='fitted', without=('eb', 'pa')) == [4.0, 2.0, 0.0]          # a fold's odors are never in its sum
    assert series(source='fitted', panel='megamat+validation2') == [15.0, 4.0, 4.0]  # an odor of both panels once
    w = E.apl_weights('real', {}, E.Breadth(exponent=0.0))[0]['wAPLKC_unscaled']
    np.testing.assert_array_equal(w.to_numpy(), wn['wAPLKC'].to_numpy())          # no weighting at all
    w = E.apl_weights('real', {}, E.Breadth(without=('ms',), exponent=1.0))[0]['wAPLKC_unscaled']
    np.testing.assert_allclose(w.to_numpy(), wn['wAPLKC'].to_numpy() * np.array([3, 3, 8, 1]) / 4.0)
    r = E.breadth_record(E.Breadth('fitted'), 'real')
    assert E.breadth_record(E.Breadth('fitted'), 'real', E.saved_breadth('real').iloc[::-1]) == r         # whatever the KCs' order
    assert r['share_silent'] == 0.0 and r['factor_max'] == pytest.approx((9 / 6.6667) ** 2, rel=1e-3)
    with pytest.raises(ValueError):
        series(source='fitted', without=('ms', 'eb'))
    for bad in (dict(source='fittedpn'), dict(panel='mixtures'), dict(exponent=-0.1)):
        with pytest.raises(ValueError):
            E.Breadth(**bad)


# ---------------------------------------------------------------------------
# the solves, the folds, the choices on odors left out and the deals

def test_a_solve_stays_inside_one_sided_ranges_and_puts_e184s_own_back(monkeypatch):
    monkeypatch.setattr(E, 'claw_glomeruli', lambda: list(FREE))
    E184 = M._e184()
    own, rng = E184.ridge, np.random.default_rng(3)
    names, f = ['lnpnq0:share', 'pnlnshare:share', 'normsc:x', 'pnkc:A'], 'A1-LIN-cb'
    odors = [(o,) for o in MEGAMAT]
    J = rng.normal(size=(17, 4))
    J[:, 1] = J[:, 0] + 0.3 * rng.normal(size=17)
    CM = _cm(names, A=J, r0=-J @ np.array([-0.8, 0.6, 0.3, 0.2]), odors=odors, context=f)
    c = E.solve_candidates(CM, np.zeros(4), CM.r0, CM.A)
    for k in ('ridge', 'free'):
        assert (c[k]['x'][:2] >= 0.0).all()                             # both shares want to go under their bounds
    np.testing.assert_allclose(c['free']['x'][:2], 0.0, atol=1e-9)
    want = np.linalg.lstsq(J[:, 2:], -CM.r0, rcond=None)[0]             # and the others are solved with them held there
    np.testing.assert_allclose(c['free']['x'][2:], want, atol=1e-6)
    assert E184.ridge is own


def test_the_free_steps_dose(monkeypatch):
    monkeypatch.setattr(E, 'claw_glomeruli', lambda: ['A'] * 5 + ['B'] * 5)
    names = [f'pnkc:{g}' for g in FREE] + ['ornpn:A', 'normsc:x']
    step = np.array([0.1, -0.1, 0, 0, 0, 0, 0.3, 0.2])
    out, rec = E.free_step(names, step, 'A1')
    f = np.exp(out[:2])
    assert f[0] / f[1] == pytest.approx(M.FREE_RATIO) and np.exp(out[6]) == pytest.approx(M.FREE_RATIO)
    assert out[7] == step[7] and rec['normsc'] == dict(multiplier=1.0)
    monkeypatch.setattr(E, 'claw_glomeruli', lambda: ['C'] * 10)        # no claw reads a glomerulus that moves
    out, rec = E.free_step(names, step, 'A1')
    assert not out[:6].any() and rec['pnkc']['multiplier'] == 0.0 and out[6] != 0


def test_the_doses_units_are_the_claws_the_kcs_and_the_boutons(monkeypatch):
    W, E183 = _wiring(), M._e183()
    monkeypatch.setattr(E, 'hemibrain_claws', lambda: W)
    rng = np.random.default_rng(4)
    s = {g: v for g, v in zip(FREE, (0.4, -0.3, 0.2, 0.7, 0.0, 0.0))}
    for site in E.APL_SITES:
        w = pd.Series(rng.uniform(1, 2, W.shape[1 if 'bouton' in site else 0]), index=W.columns if 'bouton' in site else W.index)
        a = E.apl_multiplier(site, s)
        assert a == E183.dose_scale(site, s, W, w, M.FREE_RATIO)[0]     # E190's, whatever the weights
        x = np.exp(a * E183.log_units(site, s, W, w))
        assert np.quantile(x, 0.9, method=E183.QUANTILE_METHOD) / np.quantile(x, 0.1, method=E183.QUANTILE_METHOD) == \
            pytest.approx(M.FREE_RATIO)
    q = E.synapses_per_claw()
    x = W.sum(axis=1).to_numpy()
    assert q['A'] == pytest.approx(np.mean([x[i] for i in (0, 3, 6)]) / x.mean()) and set(q) == {'A', 'B', 'C', 'D'}


FOLDS = [MEGAMAT[:5], MEGAMAT[5:9], MEGAMAT[9:13], MEGAMAT[13:]]


def test_a_folds_solve_never_sees_its_odors():
    rng = np.random.default_rng(5)
    J, names = rng.normal(size=(17, 6)), [f'ornpn:{g}' for g in FREE]
    odors = [(o,) for o in MEGAMAT]
    r = -J @ np.linspace(-0.6, 0.6, 6)
    other = r.copy()
    other[:5] += 100.0                                                  # the fold's own odors
    J2 = J.copy()
    J2[:5] *= -3
    a, b = (E.solve_candidates(_cm(names, A=j, r0=x, odors=odors), np.zeros(6), x, j, FOLDS[0]) for j, x in ((J, r), (J2, other)))
    for k in ('ridge', 'free'):
        np.testing.assert_allclose(a[k]['x'], b[k]['x'])
    np.testing.assert_allclose(a['ridge']['x'], np.linspace(-0.6, 0.6, 6), atol=0.03)


def _sums(cell_a, cell_b=None, base=1.0):
    n = 4
    return dict(size=[1.0] * n, cell_a=[x ** 2 for x in cell_a], cell_b=[x ** 2 for x in (cell_b or cell_a)], base_a=[base ** 2] * n,
                base_b=[base ** 2] * n)


def test_a_fold_takes_its_size_on_the_odors_kept_and_is_read_on_its_own():
    odors = [(o,) for o in MEGAMAT]
    r = np.ones(17)
    own = np.array([o in FOLDS[0] for o in MEGAMAT])
    good_kept, good_own = np.where(own, 2.0, 0.1), np.where(own, 0.1, 0.9)
    points = {i: {0.5: dict(a=r * 0.9, b=r * 0.8, held=True), 1.0: dict(a=r * 0.5, b=r * 0.4, held=False)} for i in range(4)}
    points[0] = {0.5: dict(a=good_own, b=good_own, held=True), 1.0: dict(a=good_kept, b=good_kept * 2, held=True)}
    base = {i: dict(a=r, b=r) for i in range(4)}
    s = E.fold_sums(points, base, FOLDS, odors)
    assert s['size'] == [1.0, 0.5, 0.5, 0.5]                            # not the one that is better on the odors left out
    assert s['cell_a'][0] == pytest.approx(5 * 4) and s['cell_b'][0] == pytest.approx(5 * 16) and s['base_a'][0] == 5
    assert E.left_out_fall(s) == pytest.approx(np.sqrt(17) - np.sqrt(20 + 12 * 0.81)) and E.left_out_fall(None) == 0.0
    assert E.left_out_fall(s, 'a', 0) == pytest.approx(np.sqrt(12) * 0.1)
    points[1] = {1.0: dict(points[1][1.0])}
    assert E.fold_sums(points, base, FOLDS, odors) is None              # no size held a response rate


def test_ties_go_to_the_steep_start_and_then_to_one_unit_a_glomerulus():
    f = {'one-sat': 0.030, 'one-steep': 0.026, 'one-gain': 0.02}
    assert E.ranked(f, 0.005) == ['one-steep', 'one-sat', 'one-gain'] and E.ranked(f, 0.003)[0] == 'one-sat'
    f = {'L0-steep': 0.03, 'G-steep': 0.026, 'G-sat': 0.031, 'L0-sat': 0.01}
    assert E.ranked(f, 0.005) == ['G-steep', 'L0-steep', 'G-sat', 'L0-sat']
    assert E.ranked({'L0-sat': 0.0, 'G-sat': 0.0}, 0.005)[0] == 'G-sat' and E.ranked({}, 0.005) == []


def test_the_nested_choice_reads_a_fold_that_did_not_choose():
    a = _sums([0.5, 0.9, 0.9, 0.9], [0.7, 0.7, 0.7, 0.7])               # chosen by fold 0's fall where that is not left out
    b = _sums([1.0, 0.8, 0.8, 0.8], [0.9, 0.9, 0.9, 0.9])
    r = E.nested_choice({'one-lin-FF': a, 'one-lin-ALL': b}, 0.0)
    assert r['chosen'] == ['one-lin-ALL', 'one-lin-FF', 'one-lin-FF', 'one-lin-FF']
    assert r['fall_b'] == pytest.approx(2 - np.sqrt(0.81 + 3 * 0.49)) and r['fall_a'] == pytest.approx(2 - np.sqrt(1.0 + 3 * 0.81))
    worse = _sums([1.1] * 4)
    assert E.nested_choice({'x-lin-FF': worse}, 0.0)['fall_a'] == pytest.approx(-0.2)
    r = E.nested_choice({'x-lin-FF': worse, 'x-lin-FEW': None}, 0.0)    # a cell without folds is no change at all
    assert r['chosen'] == [None] * 4 and r['fall_a'] == 0.0 and E.nested_choice({'x-lin-FEW': None}, 0.0) is None


def test_the_deals_move_every_gain_and_profile_together():
    cx = _context()
    co = dict(pnkc=dict(zip(FREE, np.arange(6) * 0.2 - 0.5)), powkcapl={'power': 0.8}, lnornb={'b': 1.0}, normadd={'x': 0.4})
    parts = E.by_glomerulus(co, cx)
    assert set(parts) == {'pnkc', 'kcapl', 'lnornb'}
    np.testing.assert_allclose(parts['lnornb'], np.log(list(COUNTED['ln_orn'].values())))
    ds = E.deals(co, cx)
    assert len(ds) == M.N_LABEL_DRAWS and len({d['seed'] for d in ds}) == len(ds) and ds == E.deals(co, cx)
    for d in ds:
        y = E.by_glomerulus(E.acting(co, dataclasses.replace(cx, deal=E.deal_of(d['seed']))), cx)
        r = np.corrcoef(np.concatenate([parts[s] for s in ('pnkc', 'kcapl')]), np.concatenate([y[s] for s in ('pnkc', 'kcapl')]))
        assert abs(d['r']) <= M.DRAW_BAND and r[0, 1] < 0.9
    assert E.deals(dict(normadd={'x': 0.4}), cx) == []                  # nothing by glomerulus


# ---------------------------------------------------------------------------
# the verdicts, the outcome and the readings beside

def _change(m, n=4, spread=0.0, **stages):
    w = [f'w{i}' for i in range(n)]
    d = np.linspace(-spread, spread, n)
    return E.change_record({x: dict(stage=1.0 + m + e, **stages) for x, e in zip(w, d)}, {x: dict(stage=1.0, **{k: 0.0 for k in stages})
                                                                                      for x in w})


BARS = dict(stages=dict(kc_claw=0.02))


def test_a_candidate():
    ok = dict(improves=True)
    assert _change(-0.064)['falls'] and not _change(-0.063)['falls'] and _change(-0.07, spread=0.05)['near_tie']
    assert E.change_record(None, {'w': dict(stage=1.0)})['falls'] is None
    assert E.candidate_of(_change(-0.1, kc_claw=0.01), ok, BARS) is True
    assert E.candidate_of(_change(-0.1, kc_claw=0.03), ok, BARS) is False          # a stage further beyond its spread
    assert E.candidate_of(_change(-0.05, kc_claw=0.0), ok, BARS) is False
    assert E.candidate_of(_change(-0.1), dict(improves=False), BARS) is False
    assert E.candidate_of(_change(-0.1), dict(improves=None), BARS) is None


def test_the_rule_that_keeps_the_base():
    rule = _design()['base_rule']
    assert E.base_rule_of(0.950, [], True, rule) and E.base_rule_of(0.915, [], True, rule)
    assert not E.base_rule_of(0.955, [], True, rule) and not E.base_rule_of(0.934, ['kc_soma, all views'], True, rule)
    assert not E.base_rule_of(0.934, [], False, rule)


def _point(**kw):
    p = dict(candidate=True, change=-0.15, keep_share=0.6, deals=[0.0, 0.01, -0.02, 0.0, -0.14], fall=0.2, permuted=[0.1, 0.15],
             panels=dict(holds=True))
    p.update(kw)
    return dict(label='x', **E.verdicts_of(p))


def test_the_verdicts():
    p = _point()
    assert p['n_deals_beaten'] == 4 and p['holds'] is True and p['fails'] == []
    assert _point(deals=[0.0, 0.0, 0.0, -0.1, -0.14])['fails'] == ['beyond_deals'] and _point(deals=[])['holds'] is True
    assert _point(permuted=[0.0, 0.2])['fails'] == ['beyond_permuted'] and _point(keep_share=0.49)['fails'] == ['keeps_on_odors']
    assert _point(panels=dict(holds=False))['fails'] == ['holds_on_panels'] and _point(candidate=False)['holds'] is False
    for kw in (dict(deals=None), dict(panels=None), dict(permuted=[0.1, None]), dict(keep_share=None), dict(deals=[None] * 5)):
        assert _point(**kw)['holds'] is None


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
    def letter(points, identity='exact', falls=True, **kw):
        return E.outcome_of(identity, points, falls=falls, **kw)['letter']
    good, no, fails = _point(), _point(candidate=False), _point(keep_share=0.1)
    assert letter([good], identity='failed') == 'z' and letter([good], identity='missing') is None
    assert letter([], falls=False) == 'd' and letter([good], waiting=['a read']) is None
    assert letter([no]) == 'c' and letter([no, fails]) == 'b' and letter([no, fails, good]) == 'a'
    assert letter([_point(panels=None)]) is None and letter([no, _point(panels=None), good]) == 'a'
    assert set(E.OUTCOMES) == set('zdcbaefghij')


def test_gains_against_a_measured_quantity():
    g = {f'g{i}': float(i) for i in range(12)}
    r = E.follow_record(g, {k: v ** 3 for k, v in g.items()}, n=500)
    assert r['rho'] == pytest.approx(1.0) and r['follows'] and r['n'] == 12
    rng = np.random.default_rng(1)
    r = E.follow_record(g, dict(zip(g, rng.permutation(12).astype(float))), n=500)
    assert 0 < r['p'] <= 1 and r['follows'] == (r['p'] < 0.05)
    assert E.follow_record(g, {k: 1.0 for k in g})['rho'] is None


def test_gains_and_a_map_against_the_spontaneous_rates():
    gl = [f'g{i}' for i in range(20)]
    rates = {g: float(v) for g, v in zip(gl[:16], np.random.default_rng(0).permutation(16) + 1)}
    gains = dict(pnkc={g: -rates.get(g, 3.0) for g in gl}, ornpn={g: float(i % 5) for i, g in enumerate(gl)}, kcapl={g: 0.0 for g in gl})
    r = E.spontaneous_gains(gains, rates, n=400)
    assert r['n'] == 16 and r['rho']['pnkc'] == pytest.approx(-1.0) and set(r['rho']) == {'pnkc', 'ornpn'}
    assert r['largest'] == pytest.approx(1.0) and r['share'] == 0.0 and 0.2 < r['largest_deals_median'] < 0.8
    rng = np.random.default_rng(2)
    J = rng.normal(size=(17, 20))
    z = np.log([rates[g] for g in gl[:16]])
    z = np.r_[(z - z.mean()) / z.std(ddof=0), np.zeros(4)]
    CM = _cm([f'pnkc:{g}' for g in gl], A=J, r0=-J @ z * 0.3, odors=[(o,) for o in MEGAMAT])
    m = E.spontaneous_map(CM, 'pnkc', rates, n=30)
    assert m['shows'] and m['share_loo'] == 0.0 and abs(m['score']) == pytest.approx(0.3, rel=0.1) and m['fall_loo'] > 0.021
    CM = _cm([f'pnkc:{g}' for g in gl], A=J, r0=rng.normal(size=17), odors=[(o,) for o in MEGAMAT])
    assert not E.spontaneous_map(CM, 'pnkc', rates, n=30)['shows']


def test_the_grids_chance_on_the_maps():
    def pred(loss0, fall, perm):
        return dict(true=dict(loss0=loss0, fall_loo=fall), perms={str(i): dict(loss0=1.0, fall_loo=x) for i, x in enumerate(perm)})
    p = {'a': pred(0.9, 0.01, [0.0, 0.05]), 'b': pred(0.92, 0.06, [0.02, 0.0])}
    r = E.grid_chance(p, ['a', 'b'], 'a')
    assert r['true'] == pytest.approx(0.04) and r['permuted_max'] == pytest.approx(0.05) and r['n_permuted_at_least'] == 1
    assert E.grid_chance(p, ['a', 'c'], 'a') is None


# ---------------------------------------------------------------------------
# the whole flow on a planted model

class World:
    """Reads whose entries are linear in their coordinates (`saturates`: up to a level): `target` is the point, by site and
    parameter, that the flies are, with a part that no number reaches (`rest`, smaller by form of APL). Every listed read is
    'made' at once by `make`."""

    def __init__(self, monkeypatch, design, target, noise=0.0, seed=2, rest=None, saturates=None, base_level=0.934, shares=1.0):
        from experiments import E184_glomerulus_apl_fit as E184
        rng = np.random.default_rng(seed)
        self.stages = tuple(M._e136().LOSS_STAGES)
        rows = [dict(stage=s, part='strength/rate', entry=o, view='strength', odors=o, unit=1.0, n_views=1, n_parts=1)
                for s in self.stages for o in MEGAMAT]
        f = pd.DataFrame(rows).set_index(['stage', 'part', 'entry'])
        n = len(f)
        self.J = {(s, str(p)): shares * rng.normal(size=n) for s in E.SITES for p in E.SITES[s].params()}
        self.base, self.rest, self.saturates = rng.normal(size=n) * 0.1, rest or {}, saturates
        q = np.linalg.qr(np.column_stack(list(self.J.values())), mode='complete')[0]
        self.away = q[:, -1] * np.sqrt(n)                               # what no number reaches
        mean = self.base + self.act(target) + noise * rng.normal(size=n)
        f.insert(3, 'mean', mean)
        for w in E.FIT_WIRINGS:
            f[w] = self.base + self.away * self.rest.get('A1', 0.0)
        perms = {i: self.base + 0.02 * rng.normal(size=n) for i in range(4)}      # four controls and two strengths, for speed
        self.E = E184.Entries(frame=f, stages=self.stages, perm_means=perms)
        self.held, self.unheld, self.n_candidates, self.base_level, self.made = {}, set(), None, base_level, {}
        fold = [dict(PROFILE)] * 4
        self.lock = dict(design=E.check_design(design), sha256='s', fit_rules=dict(folds=E184.fold_odors(MEGAMAT)),
                         bars=dict(stages_all_views={s: 5.0 for s in self.stages}, stages={s: 5.0 for s in self.stages}),
                         profiles={t: dict(all=PROFILE, folds=fold) for t in E.GAIN_SITES},
                         lobe=dict(counted=COUNTED, kappa=1.3, q_max=0.005), spontaneous=dict(rates=dict(zip(FREE, (3, 1, 2, 5, 4, 6)))))
        monkeypatch.setattr(E184, 'PERM_SETS', ((0, 1), (2, 3)))
        monkeypatch.setattr(E184, 'LAMBDA_REL', (0.01, 0.3))
        for name, f in dict(frame=lambda kind: self.E, entry_values=self.values, reads_held=lambda: dict(self.held),
                            base_missing=self.base_missing, require_lock=lambda check_git=True: self.lock,
                            require_clean=lambda: None, identity_state=lambda lock: 'exact',
                            claw_glomeruli=lambda: list(FREE), apl_multiplier=lambda s, c: 1.0, base_reading=self.base_reading,
                            megamat_verdicts=self.megamat_verdicts).items():
            monkeypatch.setattr(E, name, f)

    def act(self, coords):
        x = sum((self.J[(s, p)] * c for s, v in coords.items() for p, c in v.items()), np.zeros(len(self.base)))
        return x if self.saturates is None else self.saturates * np.tanh(x / self.saturates)

    def values(self, form, label, wiring, kind):
        if (form, label) in self.made:
            return self.made[(form, label)]
        f = E.form_of(form)
        away = self.away * next((v for k, v in self.rest.items() if k in (f'{f.units}-{f.arm}', f.units or 'A1')), 0.0)
        co = {} if label.startswith(E.BASE_LABEL) else E.row_coords(self.rl.loc[E.read_tag(form, label, 'megamat', wiring)])
        self.made[(form, label)] = self.base + away + self.act(co)
        return self.made[(form, label)]

    def base_missing(self, form, wirings, panel='megamat'):
        form = E.base_form(form)
        return [w for w in wirings if form != 'A1' and E.read_tag(form, 'base', panel, w) not in self.held]

    def base_reading(self, lock, form):
        return dict(T_b=self.base_level, T_b_fitted=0.934, T_a=1.0, T_a_fitted=1.0, guard={}, worse_all_views=[])

    def megamat_verdicts(self, lock, points):
        return [dict(candidate=i < (self.n_candidates or 0)) for i in range(len(points))]

    def make(self, limit=40):
        """Advances and makes every listed read until nothing is listed."""
        for _ in range(limit):
            r = E.part_advance(log=lambda *a: None)
            self.rl = E.read_list().set_index('tag', drop=False)
            todo = [t for t in self.rl['tag'] if t not in self.held]
            if not todo:
                return r
            self.held.update({t: not any(u in t for u in self.unheld) for t in todo})
        raise AssertionError('the flow does not end')

    def n(self):
        return self.rl.groupby('step').size().to_dict()

    def fits(self):
        return {k: v for k, v in E.load_fits()['fits'].items()}


SMALL = dict(starts=dict(one=['lin', 'steep', 'gain'], L0=['lin', 'steep', 'sat']))
TARGET = dict(pnkc={g: v for g, v in zip(FREE, (0.5, -0.4, 0.3, 0.6, -0.5, 0.2))}, normadd={'x': 0.5}, lnpnq0={'share': 0.4},
              powpnkc={'power': 0.3})


def _decisions(key='all'):
    return E.load_gates()['decisions'][key]


def test_the_flow_goes_through_the_design(monkeypatch):
    w = World(monkeypatch, _design(), TARGET, noise=0.02, rest={'A1': 0.09, 'L0': 0.0, 'G': 0.0})
    w.n_candidates = 3
    r = w.make()
    assert r['waiting'] == [] and E.load_gates()['base']['name'] == 'bf' and not _decisions()['closed']
    fits, dec, n = w.fits(), _decisions(), w.n()
    for k, v in E.reads_per_step(w.lock['design']).items():
        assert n.get(k, 0) <= v - (10 if k == '0' else 0)
    assert n['0'] == 8 + 18 + 8                                         # the base on eight wirings, nine starts, four folds
    b = w.rl[w.rl['step'] == '0']
    assert set(b[b['fold'] == '']['form']) == {'A1bf', 'A1bf-P4-c', 'A1bf-S-b', 'A1bf-D-c', *(
        f'A1bf{u}{a}' for u in ('L0', 'G') for a in ('', '-P4-c', '-S-b'))}
    assert set(b[b['fold'] != '']['label']) == {f'base-o{i}' for i in range(4)}
    few = [f for f in fits if f.endswith('-FEW')]
    assert len(few) == 10 and all(fits[f]['names'].__len__() == 23 for f in few)
    maps = w.rl[w.rl['what'] == 'map']
    assert set(maps['wiring']) == {'real'} and set(maps[maps['step'] == '1'].groupby('form').size()) == {23}
    assert {f for f in fits if f.startswith('one-lin-S')} == {f'one-lin-S{s}' for s in GAINS}
    assert all(len(fits[f'one-lin-S{s}']['steps']) == 1 for s in GAINS) and {'one-lin-FF', 'one-lin-FFLN', 'one-lin-ALL'} <= set(fits)
    got = E.split_coords(fits['one-lin-FFLN']['names'], E.label_x(fits['one-lin-FFLN'], E.record_label(fits['one-lin-FFLN'])),
                         'A1bf-LIN-cb')
    assert got['lnpnq0']['share'] >= 0.0 and E.best_loss(fits['one-lin-FFLN']) < fits['one-lin-FFLN']['loss0'] / 2
    one, loc = dec['one']['start'], dec['local']['start']
    assert one.startswith('one-') and one != 'one-lin' and loc.split('-')[1] != 'lin' and set(dec['one']['falls']) == {
        'one-steep', 'one-sat', 'one-gain'} and len(dec['local']['falls']) == 4
    assert dec['adds']['opens'] and dec['adds']['lower_by'] > 0.021      # the local forms reach what one APL cannot
    alls = {f for f in fits if f.endswith('-ALL')}
    other = 'G' if loc.startswith('L0') else 'L0'
    assert alls == {'one-lin-ALL', f'{one}-ALL', f'{loc}-ALL', f"{loc.split('-')[0]}-lin-ALL", f"{dec['other']['start']}-ALL"}
    assert dec['other']['start'].startswith(other)
    fitted = w.rl[w.rl['what'].isin(['fit', 'fold', 'perm', 'guarded', 'refit'])]
    assert set(fitted['wiring']) == set(E.FIT_WIRINGS)                  # nothing is fitted on the held-out wirings
    pts = dec['points']
    assert len(pts) == 4 and [p['fit'] for p in pts] == dec['points_order'][:4]
    for p in pts:
        k = w.rl[(w.rl['fit'] == p['fit']) & (w.rl['step'] == '4')].groupby('what').size()
        assert k['onT'] == 4 and k['onS'] == 2 and k['deal'] == 20
        pf = [fits[f"{p['fit']}-{t}"] for t in M.PERM_TARGETS]
        assert all(len(f['steps']) <= 2 and set(f['steps'][0]['labels']) == {'ridge', 'free'} for f in pf)
    cand = dec['candidates']
    assert [c['fit'] for c in cand] == [p['fit'] for p in pts[:2]]
    s5 = w.rl[w.rl['step'] == '5']
    k = s5.groupby('what').size()
    assert k['panel'] == 48 and k['panelown'] == 32 and k['carried'] == 8 and k['base'] == 8 and k['refit'] <= 144
    assert set(s5[s5['what'] == 'panel']['wiring']) == set(E.ALL_WIRINGS)
    assert {E.form_of(f).units for f in s5[s5['what'] == 'carried']['form']} == {'ZQ4', 'L1'}
    rf = s5[s5['what'] == 'refit']
    assert set(rf['fold']) == set('0123') and set(rf['fit']) == {f"{cand[0]['fit']}-f{i}" for i in range(4)}
    n0 = len(w.rl)
    w.make()
    assert len(w.rl) == n0                                              # advancing again lists nothing
    _refit_of_a_fold(w)
    _score(w, monkeypatch)


def _refit_of_a_fold(w):
    """A fold's fit never has its odors in its loss."""
    f = next(v for k, v in w.fits().items() if k.endswith('-f1'))
    assert f['drop_odors'] == w.lock['fit_rules']['folds'][1] and f['row'] == dict(fold=1)
    hit = np.array([o in f['drop_odors'] for o in w.E.frame.index.get_level_values('entry')])
    st = f['steps'][0]
    lab = next(iter(M.step_labels(st)))['label']
    r = E.point_residuals(None, w.values(f['context'], lab, 'real', 'fit'), 'true')[0]
    assert st['losses'][lab] == pytest.approx(float(np.sqrt(np.sum(r[~hit] ** 2))))


def test_nothing_follows_where_no_cell_falls(monkeypatch):
    w = World(monkeypatch, _design(), {}, noise=0.004)
    r = w.make()
    assert r['waiting'] == [] and _decisions()['closed'] and set(w.n()) == {'0', '1', '2', '3'}
    assert not _decisions()['adds']['opens'] and not (w.rl['what'] == 'deal').any()
    assert _decisions()['one']['start'] == 'one-steep' and _decisions()['local']['start'] == 'G-steep'          # the ties
    few = w.rl[(w.rl['cell'] == 'FEW') & (w.rl['what'] == 'fold')]
    assert len(few) == 0                                                # no few-number cell falls by 0.010


def test_the_flow_without_the_orn_pn_site(monkeypatch):
    w = World(monkeypatch, _design(sites_off=['ornpn'], **SMALL), TARGET, noise=0.02)
    w.make()
    assert not any({'ornpn', 'powornpn'} & set(s.split()) for s in w.rl['sites'])
    assert {'one-lin-FF-noornpn', 'one-lin-ALL-noornpn'} <= set(w.fits()) and 'one-lin-Sornpn-noornpn' not in w.fits()
    assert len(w.fits()['one-lin-FF-noornpn']['names']) == 6 and _decisions('all-noornpn')['points']


def test_a_start_that_cannot_hold_a_rate_is_dropped(monkeypatch):
    w = World(monkeypatch, _design(**SMALL), TARGET, noise=0.02)
    w.unheld = {'A1bf-D-c-base', 'A1bfL0-P4-c-base'}
    w.make()
    dec = _decisions()
    assert set(dec['dropped']) == {'one-gain', 'L0-steep'} and set(dec['one']['falls']) == {'one-steep'}
    assert not {f for f in w.fits() if f.startswith(('one-gain', 'L0-steep'))}


def test_a_base_that_the_rule_refuses_leaves_the_fitted_models(monkeypatch):
    w = World(monkeypatch, _design(), {}, noise=0.004, base_level=0.96)
    w.make()
    g = E.load_gates()['base']
    assert g['name'] == '' and not g['kept'] and g['tried'] == 'bf'
    assert {E.form_of(f).base for f in w.rl[w.rl['step'] != '0']['form']} == {''}
    fo = w.rl[(w.rl['step'] == '0') & (w.rl['fold'] != '')]
    assert set(fo['form']) == {'A1'} and len(fo) == 8                   # the folds' breadths stay the folds'


def test_a_planted_saturating_model_is_fitted_by_the_steps(monkeypatch):
    w = World(monkeypatch, _design(**SMALL), {k: TARGET[k] for k in ('pnkc', 'normadd')}, noise=0.01, saturates=0.8)
    w.make()
    f = w.fits()['one-lin-FFLN']
    assert len(f['steps']) == 3 or f['steps'][-1]['fall'] < M.MIN_STEP_FALL
    losses = [f['loss0'], *(min(s['losses'].values()) for s in f['steps'])]
    assert losses[1] < losses[0] and E.best_loss(f) < 0.35 * f['loss0'] and E.best_loss(f) <= min(losses)


def test_an_advance_refused_by_a_budget_leaves_no_trace(monkeypatch):
    w = World(monkeypatch, _design(), TARGET, noise=0.02)
    w.lock['design']['steps'] = [dict(s, budget=20) if s['id'] == '1' else s for s in w.lock['design']['steps']]
    with pytest.raises(RuntimeError, match='budget'):
        w.make()
    assert set(w.rl['step']) == {'0'} and not E.load_fits()['fits'] and not (E.out_dir() / E.ADVANCE_LOCK).exists()


def _score(w, monkeypatch):
    """The score of a finished flow, the panels' and the guard's readings planted."""
    import contextlib
    first = _decisions()['candidates'][0]['label']

    def scores(F, names, rd):
        def level(n):
            return 0.934 if n == E.BASE_NAME else 0.934 if 'E208d-' in n else 0.8
        ws = dict(T_b=E.T_WIRINGS, T_a=E.T_WIRINGS, all8=E.ALL_WIRINGS)[rd]
        return {n: {x: dict(stage=level(n), **{s: 1.0 for s in w.stages}) for x in ws} for n in names}, {}, {}
    ok = dict(improves=True, worse=[])
    for name, f in dict(registered=lambda ld: contextlib.nullcontext(ld), guard_verdict=lambda F, n, lock, base=None: dict(ok),
                        _panels_of=lambda F, n, extra, E139: dict(panel_changes={}, panels=dict(holds='E208w' not in n)),
                        measured_quantities=lambda: {s: dict(PROFILE) for s in E.GAIN_SITES},
                        dendrites_of=lambda lock, pts: [dict(point=p, error=1.0) for p, c in pts]).items():
        monkeypatch.setattr(E, name, f)
    monkeypatch.setattr(M._e189(), 'reading_scores', scores)
    (E.out_dir() / 'reads_h_0.csv').write_text('tag\n' + '\n'.join(w.held) + '\n')
    r = E.part_score(log=lambda *a: None)
    pts = pd.read_csv(E.out_dir() / 'score_points.csv')
    assert pts['candidate'].all() and pts.loc[pts['label'] == first, 'n_deals_beaten'].item() == 5
    assert r['outcome']['letter'] in ('a', 'b') and r['n_waiting'] == 0
    assert set(r['beside']) == {*'efghij', 'grid'} and r['beside']['grid']['n_cells'] == 10
    j = r['beside']['j']['readings']
    assert {x['what'] for x in j} == {'fitted gains', 'map'} and {x.get('site') for x in j} == {None, 'pnkc', 'ornpn'}
    adds = {x['what']: x for x in r['beside']['e']['adds']}
    assert adds['a local form']['adds'] is True and adds['the feedforward gains']['lower_by'] > 0
    assert len(r['beside']['e']['sites_alone']) == 7 and r['beside']['i']['base']['name'] == 'bf'
    for n in ('cells', 'adds', 'params', 'spontaneous', 'dendrites', 'stages'):
        assert (E.out_dir() / f'score_{n}.csv').exists()
    cells = pd.read_csv(E.out_dir() / 'score_cells.csv').set_index('fit')
    assert cells.loc['one-lin-ALL', 'n_params'] == 58 and cells['falls_where_fitted'].any()
