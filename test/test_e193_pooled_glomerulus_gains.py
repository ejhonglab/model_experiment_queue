"""Tests of experiments/E193_pooled_glomerulus_gains.py (E193, the per-glomerulus gains to and from APL fitted on
megamat, validation2 and the APL16 panel at once, with odors left out of all three as the test), on planted lists,
records and tables, with no model fit: the names, the planned reads (the maps' order and profile files, part G), the
folds over the 34 odors, the cap and the budgets, the lock's listed reads, part I's state, the lanes and their claims,
the three-panel loss and its terms against E158's, each odor's part of a fall and the readings of a name; and, where
the shared directory is on hand, that the committed lock is the shared copy and its planned reads are the code's."""
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from experiments import E190_glomerulus_apl_site_fits as M
from experiments import E193_pooled_glomerulus_gains as E

QUICK = bool(os.environ.get('QUICK'))
GLOMERULI = ('DA1', 'DM2', 'VA2')


@pytest.fixture(autouse=True)
def folders(monkeypatch, tmp_path):
    """The results folders are temporary ones, and the free glomeruli three planted ones."""
    monkeypatch.setitem(E.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setitem(E.DIRS, 'local', tmp_path / 'local')
    monkeypatch.setattr(M, 'free_glomeruli', lambda: list(GLOMERULI))


def _lock(rows=None):
    rows = E.planned_rows() if rows is None else rows
    return dict(sha256='L', reads=dict(planned=[{k: r.get(k, '') for k in E.LIST_KEYS} for r in rows]))


def _shared(p: Path) -> bool:
    try:
        return p.exists()
    except OSError:
        return False


# ---------------------------------------------------------------------------
# names and the planned reads

def test_tags_and_names():
    t = E.read_tag('F', E.map_label('kcapl', 'DM2'), 'apl16', 'real')
    assert t == 'F-E193m-kcapl-DM2-x2_apl16_real' and E.parse_tag(t) == ('F', 'E193m-kcapl-DM2-x2', 'apl16', 'real')
    g = E.read_tag('Fk0p5', 'D-c', 'megamat', 'P1')
    assert g == 'Fk0p5-D-c_megamat_P1' and E.parse_tag(g) == ('Fk0p5', 'D-c', 'megamat', 'P1')
    for bad in (('Fk0p5', 'E193m-kcapl-DM2-x2', 'megamat', 'P1'), ('K0', 'base', 'megamat', 'P3'),
                ('F', 'x', 'kiwi', 'P3'), ('F', 'x', 'megamat', 'Q9'), ('F', 'a_b', 'megamat', 'P3')):
        with pytest.raises(ValueError):
            E.read_tag(*bad)


def test_the_maps_rows_in_the_entrys_order_with_their_files():
    rows = E.map_rows()
    n = len(GLOMERULI)
    assert len(rows) == 2 * 2 * n * 2
    assert [r['site'] for r in rows[:4 * n]] == ['aplbouton'] * 4 * n
    assert [r['panel'] for r in rows[:2 * n]] == ['apl16'] * 2 * n
    assert [r['panel'] for r in rows[2 * n:4 * n]] == ['validation2'] * 2 * n
    assert [(r['glomerulus'], r['wiring']) for r in rows[:2 * n]] == [(g, w) for g in GLOMERULI for w in ('real', 'M1')]
    assert {r['wave'] for r in rows} == {'M'} and {r['context'] for r in rows} == {'F'}
    for r in rows:
        (nm, sha), = json.loads(r['profiles']).values()
        p = E.profiles_dir() / f'{nm}.csv'
        assert E._sha256_file(p) == sha and nm == E.map_label(r['site'], r['glomerulus'])
        s = M._e183().load_profile(nm, r['site'], root=E.profiles_dir())
        assert list(s.index) == [r['glomerulus']] and np.isclose(float(s.iloc[0]), np.log(2.0))
    # the hashes without writing are the files'
    assert [r['profiles'] for r in E.map_rows(write=False)] == [r['profiles'] for r in rows]
    # a file written with other scores is refused
    E.profiles_dir().joinpath(f"{E.map_label('kcapl', 'DM2')}.csv").write_text('glomerulus,score,site\nDM2,1.0,kcapl\n')
    with pytest.raises(RuntimeError, match='other scores'):
        E.map_rows()


def test_part_g_rows_and_the_plan():
    g = E.g_rows()
    assert [r['tag'] for r in g] == [f'Fk0p5-{a}_megamat_{w}' for a in ('base', 'D-c') for w in E.S_WIRINGS]
    assert {r['wave'] for r in g} == {'G'} and len(E.planned_rows()) == 8 * len(GLOMERULI) + 8


def test_deal_folds_deals_each_odor_once_to_the_smallest_fold():
    mega = [['a', 'b', 'c'], ['d', 'e'], ['f', 'g'], ['h', 'i']]
    others = [f'o{i}' for i in range(7)]
    f = E.deal_folds(mega, others, seed=1)
    assert sorted(o for x in f for o in x) == sorted(sum(mega, []) + others)
    assert [x[:len(m)] for x, m in zip(f, mega)] == mega
    assert sorted(len(x) for x in f) == [4, 4, 4, 4]
    assert f == E.deal_folds(mega, list(reversed(others)), seed=1)
    assert f != E.deal_folds(mega, others, seed=2)
    of = E.fold_of(f)
    assert all(o in f[of[o]] for o in of)


def test_the_cap_and_the_budgets_refuse_a_read_beyond_them():
    rows = E.planned_rows()
    E.append_reads(rows)
    assert len(E.read_list()) == len(rows)
    E.append_reads(rows)
    assert len(E.read_list()) == len(rows)
    extra = [dict(E._row('F', 'point', 'F', 'E193f-Pb-s1-ridge-x1', 'megamat', w), fit='Pb') for w in E.S_WIRINGS]
    with pytest.raises(RuntimeError, match='cap'):
        E.append_reads(extra, cap=len(rows) + 2)
    with pytest.raises(RuntimeError, match='budget'):
        E.append_reads(extra, budgets=dict({w: d['budget'] for w, d in E.WAVES.items()}, F=3))
    assert len(E.read_list()) == len(rows)
    assert E.READ_CAP + E.N_IDENTITY_READS == E.BUDGET == 1560
    assert sum(d['budget'] for d in E.WAVES.values()) + E.N_IDENTITY_READS == 1557


def test_listed_reads_must_be_the_locks():
    lock = _lock()
    rl = pd.DataFrame(E.planned_rows())
    E.check_listed(rl, lock)
    for col, val in (('wiring', 'P4'), ('profiles', '{}'), ('panel', 'mixtures')):
        bad = rl.copy()
        bad.loc[0, col] = val
        with pytest.raises(RuntimeError):
            E.check_listed(bad, lock)


def test_identity_state_by_the_lock():
    lock = dict(sha256='A')
    assert E.identity_state(lock) == 'missing'
    M._write_json(E.identity_path(), dict(lock_sha256='A', **{k: dict(exact=True) for k in E.IDENTITIES}))
    assert E.identity_state(lock) == 'exact' and E.identity_state(dict(sha256='B')) == 'missing'
    M._write_json(E.identity_path(), dict(lock_sha256='A', **{k: dict(exact=True) for k in E.IDENTITIES[:4]}))
    assert E.identity_state(lock) == 'missing'
    M._write_json(E.identity_path(), dict(lock_sha256='A', G=dict(exact=False)))
    assert E.identity_state(lock) == 'failed'


def test_reads_refuse_without_a_lock(monkeypatch, tmp_path):
    monkeypatch.setattr(E, 'LOCK_COPY', tmp_path / 'none.json')
    with pytest.raises(PermissionError):
        E.require_lock()
    E.LOCK_COPY.write_text(json.dumps(dict(a=1)) + '\n')
    with pytest.raises(PermissionError):
        E.require_lock(check_git=False)
    E.lock_path().write_text(E.LOCK_COPY.read_text())
    assert E.require_lock(check_git=False)['a'] == 1


def test_identities_of_record(monkeypatch):
    assert E.identities_of_record(dict(context='F', panel='megamat')) == {}
    seen = []
    monkeypatch.setattr(E.Q, 'identities_of_record', lambda row: seen.append(dict(row)) or {'E191 part I': 'exact'})
    assert E.identities_of_record(dict(context='Fk0p5', panel='megamat')) == {'E191 part I': 'exact'}
    assert seen == [dict(context='Fk0p5', panel='megamat')]


# ---------------------------------------------------------------------------
# the lanes

def _lane(monkeypatch, rows, fail=()):
    """A lane over planted rows with the reads replaced: run_read returns a marker, save_read records a row."""
    lock = _lock(rows)
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: lock)
    monkeypatch.setattr(E, 'identity_state', lambda lock=None, which=E.IDENTITIES: 'exact')
    monkeypatch.setattr(E, 'identities_of_record', lambda row: {})
    E.append_reads(rows)
    seen = []

    def run_read(row):
        if row['tag'] in fail:
            raise RuntimeError('planted failure')
        return dict(tag=row['tag'])

    def save_read(row, rr, lane, lock):
        seen.append(row['tag'])
        rec = dict(tag=row['tag'], seconds=1.0, peak_rss_gb=0.5, rate_on=0.09, rate_off=0.2, thr_factor=1.0,
                   apl_factor=1.0, hold_n_sims=1)
        pd.DataFrame([rec]).to_csv(E.out_dir() / f'reads_h_{lane}.csv', index=False, mode='a',
                                   header=not (E.out_dir() / f'reads_h_{lane}.csv').exists())
        return rec
    monkeypatch.setattr(E, 'run_read', run_read)
    monkeypatch.setattr(E, 'save_read', save_read)
    return lock, seen


def test_a_lane_takes_its_rows_by_claims_in_order(monkeypatch, capsys):
    rows = E.planned_rows()[:4]
    lock, seen = _lane(monkeypatch, rows)
    claim = E.out_dir() / 'claims' / rows[1]['tag']
    claim.mkdir(parents=True)
    n = E.part_read('atlas-1', max_rss_gb=None, log=lambda *_: None)
    assert n == 3 and seen == [rows[0]['tag'], rows[2]['tag'], rows[3]['tag']]
    out = capsys.readouterr().out
    assert f"E193 {rows[0]['tag']}: 1 s, peak 0.5 GB" in out and 'claimed by another process' in out
    assert E.part_read('atlas-2', max_rss_gb=None, log=lambda *_: None) == 0


def test_a_lane_releases_a_failed_claim_and_exits_for_memory(monkeypatch):
    rows = E.planned_rows()[:3]
    lock, seen = _lane(monkeypatch, rows, fail=(rows[0]['tag'],))
    with pytest.raises(RuntimeError, match='planted'):
        E.part_read('atlas-1', max_rss_gb=None, log=lambda *_: None)
    assert not (E.out_dir() / 'claims' / rows[0]['tag']).exists()
    monkeypatch.setattr(E, 'rss_gb', lambda: 99.0)
    with pytest.raises(SystemExit) as ex:
        E.part_read('atlas-1', reverse=True, max_rss_gb=8.0, log=lambda *_: None)
    assert ex.value.code == E.EXIT_RESTART and seen == [rows[2]['tag']]


def test_no_read_runs_before_part_i(monkeypatch):
    rows = E.planned_rows()[:2]
    lock, seen = _lane(monkeypatch, rows)
    monkeypatch.setattr(E, 'identity_state', lambda lock=None, which=E.IDENTITIES: 'missing')
    assert E.part_read('atlas-1', log=lambda *_: None) == 0 and not seen
    monkeypatch.setattr(E, 'identity_state', lambda lock=None, which=E.IDENTITIES: 'failed')
    with pytest.raises(RuntimeError, match=r'\(z\)'):
        E.part_read('atlas-1', log=lambda *_: None)


def test_the_plan_lists_the_locks_reads_and_checks_their_files(monkeypatch):
    rows = E.planned_rows()
    lock = _lock(rows)
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: lock)
    rl = E.part_plan(log=lambda *_: None)
    assert list(rl['tag']) == [r['tag'] for r in rows]
    nm = json.loads(rows[0]['profiles'])['aplbouton'][0]
    (E.profiles_dir() / f'{nm}.csv').write_text('glomerulus,score,site\n')
    with pytest.raises(RuntimeError, match="not the lock's"):
        E.part_plan(log=lambda *_: None)


# ---------------------------------------------------------------------------
# the loss, its terms and the readings

def _entries(stages, n_odors=4, seed=0):
    """A planted strength frame (two parts per stage), the family's values on two wirings."""
    rng = np.random.default_rng(seed)
    rows = []
    for st in stages:
        for q, unit in zip(E.STRENGTH_PARTS, (0.3, 0.5)):
            for i in range(n_odors):
                rows.append(dict(stage=st, part=q, entry=f'o{i}', view='strength', odors=f'o{i}',
                                 mean=float(rng.normal(1, 0.2)), unit=unit, n_views=1, n_parts=2))
    f = pd.DataFrame(rows).set_index(['stage', 'part', 'entry'])
    for w in ('real', 'P1'):
        f[w] = f['mean'] + rng.normal(0, 0.3, len(f))
    return M._e184().Entries(frame=f, stages=tuple(stages))


def _part_view_error(E0, col, stage):
    """E152's part_view strength error of one column at one stage (each part's root mean square over its entries in
    its unit; the root mean square over the parts)."""
    f = E0.frame.xs(stage, level='stage')
    errs = []
    for q in E.STRENGTH_PARTS:
        g = f.xs(q, level='part')
        errs.append(np.sqrt(np.mean((g[col] - g['mean']) ** 2)) / float(g['unit'].iloc[0]))
    return float(np.sqrt(np.mean(np.square(errs))))


def test_a_panels_term_is_e158s():
    from experiments import E158_calyx_released_panels as G
    Ev = _entries(('validation2/k',))
    Ea = _entries(('apl16/on', 'apl16/off'), seed=1)
    six = _part_view_error(Ev, 'real', 'validation2/k')
    on, off = (_part_view_error(Ea, 'real', s) for s in ('apl16/on', 'apl16/off'))
    assert np.isclose(E.term_error(Ev, 'real'), six)
    assert np.isclose(E.term_error(Ea, 'real'), np.sqrt((on ** 2 + off ** 2) / 2))
    errs = {r: 1.0 + 0.1 * i for i, r in enumerate(G.READINGS)}
    errs.update({'validation2/k': six, 'apl16/on': on, 'apl16/off': off})
    terms = dict(megamat=G.megamat_term(errs), six=six, apl16=G.apl16_term(errs))
    assert np.isclose(E.three_panel_loss(terms), G.loss(errs, 'joint'))


def test_odor_parts_share_the_fall():
    E0 = _entries(('megamat/kc_soma',))
    r0 = M._e184().residuals(E0, E0.frame['real'].to_numpy())
    r1 = 0.5 * r0
    p = E.odor_parts(E0, r1, r0)
    assert np.isclose(p['share'].sum(), 1.0) and (p['fall_sq'] >= 0).all()
    assert set(p['odor']) == {f'o{i}' for i in range(4)}


def test_readings_of_a_name():
    frames = {h: dict(megamat=_entries(('megamat/kc_soma',), seed=2), six=_entries(('validation2/k',), seed=3),
                      apl16=_entries(('apl16/on', 'apl16/off'), seed=4)) for h in E.HALVES}
    ws = E.ALL_WIRINGS
    rng = np.random.default_rng(5)
    vals = {h: {t: {w: frames[h][t].frame['mean'].to_numpy() + rng.normal(0, 0.2, len(frames[h][t].frame))
                    for w in ws} for t in E.TERMS} for h in E.HALVES}
    rd = E.readings_of(vals, frames)
    assert {'S_a', 'S_a_common', 'T_b', 'T_b_common', 'all8_b', 'per_wiring_b'} <= set(rd)
    pw = rd['per_wiring_b']
    assert np.isclose(rd['T_b']['loss'], np.mean([pw[w]['loss'] for w in E.T_WIRINGS]))
    for w in ws:
        assert np.isclose(pw[w]['loss'], E.three_panel_loss({t: pw[w][t] for t in E.TERMS}))
    mv = {t: E.mean_view(vals['a'][t], E.S_WIRINGS) for t in E.TERMS}
    assert np.isclose(rd['S_a_common']['loss'], E.term_errors(frames['a'], mv)['loss'])


# ---------------------------------------------------------------------------
# the committed lock (where the shared directory is on hand)

def test_the_committed_lock_is_the_shared_copy(monkeypatch):
    monkeypatch.delitem(E.DIRS, 'results')
    if not E.LOCK_COPY.exists():
        pytest.skip('no committed lock')
    try:
        p = E.lock_path()
    except Exception:
        pytest.skip('the shared directory is not on hand')
    if not _shared(p):
        pytest.skip('no shared lock')
    assert M.amended_from(p.read_text(), E.LOCK_COPY.read_text())


def test_the_locks_planned_reads_are_the_codes(monkeypatch):
    monkeypatch.undo()
    if not E.LOCK_COPY.exists():
        pytest.skip('no committed lock')
    lock = json.loads(E.LOCK_COPY.read_text())
    planned = [{k: r.get(k, '') for k in E.LIST_KEYS} for r in E.planned_rows(write=False)]
    assert lock['reads']['planned'] == planned
    assert lock['reads']['per_wave'] == {'M': 288, 'G': 8}
    assert all(v['all_equal'] for v in lock['reads']['maps'].values())
    fl = lock['folds']['folds']
    assert sorted(o for f in fl for o in f) == sorted(set(sum(lock['odors'].values(), [])))
    assert len(sum(fl, [])) == 34


# ---------------------------------------------------------------------------
# piece 2: the fits' listings, the folds' share and C's cell

def _cm(cell='Pb'):
    """A planted cell map over the planted glomeruli (two odors' entries per term block)."""
    free = list(GLOMERULI)
    sites = E.CELLS[cell]
    T = np.hstack([M.site_block(s, free) for s in sites])
    k = T.shape[1]
    rng = np.random.default_rng(7)
    odors = [('o0',), ('o1',), ('o0',), ('o1',)]
    return M.CellMap(cell=cell, context='F', names=[f'{s}:{g}' for s in sites for g in free], to_gains=T,
                     A=rng.normal(0, 0.1, (4, k)), r0=rng.normal(0, 0.3, 4), r0_perm={}, odors=odors,
                     stage=np.array(['s'] * 4), stages=('s',))


def test_a_steps_reads_are_two_candidates_at_three_sizes_on_s_on_three_inputs(monkeypatch):
    CM = _cm('Pbk')
    fit = E.new_fit('Pbk', 'Pbk', 'true', 'true', CM)
    assert fit['terms'] == list(E.TERMS) and fit['status'] == 'new'
    monkeypatch.setattr(M, 'solve_candidates', lambda CM_, x, R, A, kind, drop=(), scale_of=None: {
        'ridge': dict(x=np.full(CM_.k, 0.1), step=np.full(CM_.k, 0.1)),
        'free': dict(x=np.full(CM_.k, -0.2), step=np.full(CM_.k, -0.2))})
    rows = E.list_step(fit, CM, CM.A, M.target_r0(CM, 'true'))
    assert len(rows) == 2 * 3 * 4 * 3 == 72 and {r['wave'] for r in rows} == {'F'}
    assert {r['panel'] for r in rows} == set(E.FIT_PANELS) and {r['wiring'] for r in rows} == set(E.S_WIRINGS)
    assert fit['k'] == 1 and fit['status'] == 'stepping' and len(M.step_labels(fit['steps'][0])) == 6
    r = rows[0]
    assert r['label'] == E.point_label('Pbk', 1, 'ridge', 0.5) and E.parse_tag(r['tag'])[1] == r['label']
    prof = json.loads(r['profiles'])
    assert set(prof) == {'aplbouton', 'kcapl'}
    s = M._e183().load_profile(prof['kcapl'][0], 'kcapl', root=E.profiles_dir())
    assert np.allclose(s.reindex(list(GLOMERULI)).to_numpy(), 0.05)
    E.append_reads(rows)
    w = E.new_fit(E.W_FIT, 'Pbk', 'mega', 'true', CM)
    assert w['terms'] == ['megamat']
    wr = E.list_step(w, CM, CM.A, M.target_r0(CM, 'true'))
    assert len(wr) == 24 and {r['panel'] for r in wr} == {'megamat'} and {r['wave'] for r in wr} == {'W'}


def test_t_rows_are_twenty_a_point():
    CM = _cm('Pb')
    fit = dict(fit='Pb', cell='Pb', kind='true', terms=list(E.TERMS))
    rows = E.t_rows(fit, CM, 'E193f-Pb-s1-ridge-x1', np.zeros(CM.k), 'record')
    assert len(rows) == 20 and {r['wave'] for r in rows} == {'T'}
    assert sum(r['panel'] == 'mixtures' for r in rows) == 8 and sum(r['wiring'] in E.T_WIRINGS for r in rows) == 16


def test_the_folds_share_kept(monkeypatch):
    CM = _cm('Pb')
    CM.r0 = np.array([1.0, 1.0, 1.0, 1.0])
    monkeypatch.setattr(E, 'point_residuals', lambda CM_, v, target, terms=E.TERMS: np.atleast_2d(v['r']))
    folds = [['o0'], ['o1']]
    fold_v = {0: dict(r=np.array([0.5, 9.0, 0.5, 9.0])), 1: dict(r=np.array([9.0, 0.5, 9.0, 0.5]))}
    k = E.fold_keep(CM, folds, fold_v, dict(r=np.zeros(4)))
    assert np.isclose(k['loss0'], 2.0) and np.isclose(k['loss_folds'], 1.0) and np.isclose(k['keep_share'], 0.5)
    assert k['holds'] is True
    k = E.fold_keep(CM, folds, fold_v, dict(r=np.ones(4)))
    assert k['holds'] is None


def test_cs_cell_is_the_largest_fall_once_every_true_fit_ended(monkeypatch):
    def fit(cell, loss0, best, status='ended'):
        return dict(fit=cell, cell=cell, status=status, loss0=loss0, steps=[dict(k=1, labels={'ridge': {'1': dict(
            label=f'{cell}-a', size=1.0, x=[0.0])}}, losses={f'{cell}-a': best}, held={})])
    fits = dict(fits={'Pb': fit('Pb', 1.10, 1.05), 'Pk': fit('Pk', 1.10, 1.02), 'Pbk': fit('Pbk', 1.10, 1.08)})
    assert E._cell_of_largest_fall(fits, 0.021) == 'Pk'
    assert E._cell_of_largest_fall(fits, 0.2) is None
    fits['fits']['Pbk']['status'] = 'stepping'
    assert E._cell_of_largest_fall(fits, 0.021) is None
    assert E.falls_where_fitted(fits['fits']['Pk'], 0.021) is True
    assert E.falls_where_fitted(fits['fits']['Pb'], 0.06) is False
    assert E.falls_where_fitted(fits['fits']['Pbk'], 0.021) is None


def test_piece2_amendment_needs_step0():
    with pytest.raises(RuntimeError, match='step 0'):
        E.piece2_amendment()
    M._write_json(E.out_dir() / 'step0.json', dict(record=dict(three_panel_bar=0.0214)))
    a = E.piece2_amendment()
    assert a['id'] == 'p2' and a['three_panel_bar'] == 0.0214 and a['perm_steps'] == 1
    assert {p['id'] for p in a['open_points']} >= {'perm_fits', 'w_cell', 't_points'}


def test_archive_registers_e193():
    from archive_tools import archive_model_outputs as A
    assert A.PARAMS_TABLES[E.EXPERIMENT] == ('variants.csv',)
    assert E.EXPERIMENT in A.IN_PLACE and 'read/' in A.IN_PLACE[E.EXPERIMENT]
    for c in ('context', 'label', 'panel', 'wiring', 'wave', 'kind', 'start', 'exponent', 'hold_form', 'apl_bracket',
              'start_run', 'apl_factor', 'thr_factor', 'fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale',
              'wPNAPL_scale'):
        assert c in A.PARAM_COLS, c


def test_variants_from_planted_archive_rows(tmp_path):
    rows = E.planned_rows()[:2]
    E.append_reads(rows)
    arch = tmp_path / 'arch'
    (arch / 'read').mkdir(parents=True)
    for r in rows:
        (arch / 'read' / f"{r['tag']}_run.json").write_text(json.dumps(dict(tag=r['tag'], hold_form='h', model='C2',
                                                                            start_run='F_apl16_real')))
    pd.DataFrame([dict(tag=r['tag'], apl_factor=1.0, thr_factor=1.0, host='h', lane='l') for r in rows]).to_csv(
        E.out_dir() / 'reads_h_l.csv', index=False)
    v = E.write_variants(arch)
    assert sorted(v['tag']) == sorted(r['tag'] for r in rows) and set(v['wave']) == {'M'} and (v['start'] == 'F').all()
    (arch / 'read' / 'F-x_megamat_P3_run.json').write_text('{}')
    with pytest.raises(ValueError, match='no row'):
        E.write_variants(arch)


def test_reads_held_from_the_reads_rows():
    pd.DataFrame([dict(tag='a', at_bound_thr=False, at_bound_apl=False), dict(tag='b', at_bound_thr=False,
                                                                              at_bound_apl=True),
                  dict(tag='c', at_bound_thr='True', at_bound_apl=False)]).to_csv(E.out_dir() / 'reads_h_l.csv',
                                                                                    index=False)
    assert E.reads_held() == {'a': True, 'b': False, 'c': False}
    assert E.point_values('nothing-read') is None
