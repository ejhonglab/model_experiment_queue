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


# ---------------------------------------------------------------------------
# piece 2b: the gated list, the gate rule, the fitted model's path

def _p2b_lock(rows=None):
    return dict(_lock(rows), **{E.PIECE2B_KEY: E.piece2b_amendment()})


def _gated(tag_rows, gate):
    """gates.json recording `tag_rows` under `gate` (E.part_gates' record form)."""
    rec = dict(gates={gate: dict(rows={r['tag']: {k: r.get(k, '') for k in E.GATE_ROW_KEYS} for r in tag_rows})})
    M._write_json(E.gates_path(), rec)


def _g_panel_rows():
    return [dict(E._row(E.GATED, 'arm', E.G_CONTEXT, a, pn, w, arm=a, half='all'), gate='part_g_panels')
            for a in E.G_ARMS for pn in E.G_PANELS for w in E.ALL_WIRINGS]


def test_gated_rows_go_to_their_own_file_and_count_against_their_gate():
    rows = E.planned_rows()
    E.append_reads(rows)
    g = _g_panel_rows()
    assert len(g) == 48 == E.GATE_BUDGETS['part_g_panels']
    E.append_reads(g)
    plain = pd.read_csv(E.out_dir() / E.READ_LIST, dtype=str, keep_default_na=False)
    gated = pd.read_csv(E.out_dir() / E.READ_LIST_GATED, dtype=str, keep_default_na=False)
    assert list(plain['tag']) == [r['tag'] for r in rows] and list(gated['tag']) == [r['tag'] for r in g]
    rl = E.read_list()
    assert len(rl) == len(rows) + 48 and list(rl['tag'])[-48:] == [r['tag'] for r in g]
    assert sorted(rl['order']) == list(range(len(rl)))
    # a gate's budget is its own
    more = [dict(E._row(E.GATED, 'arm', E.G_CONTEXT, 'base', 'megamat', 'P3', arm='base'), gate='part_g_panels')]
    with pytest.raises(RuntimeError, match='gate part_g_panels'):
        E.append_reads(more)
    # a later plain row leaves the gated file as it was
    extra = [dict(E._row('F', 'point', 'F', 'E193f-Pb-s1-ridge-x1', 'megamat', 'P1'), fit='Pb')]
    E.append_reads(extra)
    assert pd.read_csv(E.out_dir() / E.READ_LIST_GATED, dtype=str, keep_default_na=False).equals(gated)
    assert len(pd.read_csv(E.out_dir() / E.READ_LIST)) == len(rows) + 1


def test_a_gated_read_must_be_its_gates():
    rows = E.planned_rows()
    lock = _p2b_lock(rows)
    g = _g_panel_rows()[:3]
    rl = pd.DataFrame(rows + g)
    with pytest.raises(RuntimeError, match='did not list'):
        E.check_listed(rl, lock)
    _gated(g, 'part_g_panels')
    E.check_listed(rl, lock)
    with pytest.raises(RuntimeError, match='without amendment p2b'):
        E.check_listed(rl, _lock(rows))
    bad = rl.copy()
    bad.loc[len(rows), 'wiring'] = 'P4' if bad.loc[len(rows), 'wiring'] != 'P4' else 'P3'
    with pytest.raises(RuntimeError, match='did not list'):
        E.check_listed(bad, lock)
    wrong = [dict(r, context='F') for r in g]
    for r in wrong:
        r['tag'] = E.read_tag('F', r['label'], r['panel'], r['wiring'])
    _gated(wrong, 'part_g_panels')
    with pytest.raises(RuntimeError, match="outside its gate"):
        E.check_listed(pd.DataFrame(rows + wrong), lock)


def test_a_lane_takes_gated_reads_only_under_amendment_p2b(monkeypatch):
    rows = E.planned_rows()[:2]
    g = _g_panel_rows()[:2]
    lock, seen = _lane(monkeypatch, rows)
    lock.update({E.PIECE2B_KEY: E.piece2b_amendment()})
    _gated(g, 'part_g_panels')
    E.append_reads(g)
    assert E.row_ready(g[0], lock) == (True, '')
    n = E.part_read('atlas-1', max_rss_gb=None, log=lambda *_: None)
    assert n == 4 and seen == [r['tag'] for r in rows + g]
    del lock[E.PIECE2B_KEY]
    assert E.row_ready(g[0], lock) == (False, "amendment p2b is not in this lane's lock")


def test_the_fitted_models_path_and_identities(monkeypatch):
    calls = []
    monkeypatch.setattr(E, 'row_profiles', lambda row: {})
    monkeypatch.setattr(M, 'point_weights', lambda ctx, w, profs: ('w', 'bw', 'W', 'rec'))
    monkeypatch.setattr(M, 'hold_and_run', lambda ctx, w, panel, *a: calls.append(('E190', ctx, panel)) or {})
    monkeypatch.setattr(E.Q, 'hold_and_run_fitted_panel',
                        lambda w, panel, weights, label: calls.append(('E192', panel)) or {})
    for panel in ('megamat', 'apl16', 'validation2', 'mixtures'):
        E.run_read(dict(context='A1', wiring='P3', panel=panel, tag=E.read_tag('A1', 'E193f-Pb-s1-ridge-x1', panel,
                                                                               'P3')))
    E.run_read(dict(context='F', wiring='P3', panel='apl16', tag='x'))
    assert calls == [('E190', 'A1', 'megamat'), ('E192', 'apl16'), ('E192', 'validation2'), ('E192', 'mixtures'),
                     ('E190', 'F', 'apl16')]
    monkeypatch.setattr(M, 'identities_of_record', lambda row: {'E171 real': 'exact'})
    monkeypatch.setattr(E.Q, 'require_lock', lambda check_git=True: dict(sha256='q'))
    monkeypatch.setattr(E.Q, 'identity_state', lambda lock, which: 'exact' if which == E.Q.A1_IDENTITIES else 'x')
    assert E.identities_of_record(dict(context='A1', panel='apl16')) == {'E171 real': 'exact', 'E192 a1': 'exact'}
    assert E.identities_of_record(dict(context='A1', panel='megamat')) == {'E171 real': 'exact'}


# ---------------------------------------------------------------------------
# piece 2b: the classes' pure functions

def test_falls_pays_and_their_near_ties():
    assert E.fall_beyond(dict(change=-0.05, se=0.005), 0.02) == dict(falls=True, margin=pytest.approx(0.03),
                                                                     near_tie=False)
    f = E.fall_beyond(dict(change=-0.025, se=0.01), 0.02)
    assert f['falls'] is True and f['near_tie'] is True
    assert E.fall_beyond(dict(change=-0.05, se=0.03), 0.02)['falls'] is False
    assert E.fall_beyond(dict(change=None), 0.02)['falls'] is None
    w = E.worse_beyond(dict(change=0.05, se=0.001), 0.038)
    assert w['pays'] is True and not w['near_tie']
    assert E.worse_beyond(dict(change=0.03, se=0.01), 0.038)['near_tie'] is True
    assert E.firm_and([(True, False), (True, False)]) == (True, True)
    assert E.firm_and([(True, False), (True, True)]) == (True, None)
    assert E.firm_and([(True, True), (False, False)]) == (False, False)
    assert E.firm_and([(True, False), (None, None)]) == (None, None)
    assert E.share_rises(0.5, 0.2) is True and E.share_rises(0.4, 0.2) is False and E.share_rises(None, 0.2) is None
    assert E.megamat_pays('Pb', -0.01, 0.001)['pays'] is True and E.megamat_pays('Pb', -0.03, 0.001)['pays'] is False
    assert E.megamat_pays('Pk', -0.012, 0.002)['near_tie'] is True and E.megamat_pays('Pbk', -0.1, 0.0)['pays'] is None
    pw = lambda d: {w: dict(loss=v) for w, v in zip(E.T_WIRINGS, d)}      # noqa: E731
    ch = E.per_wiring_change(pw([1.0, 1.1, 1.2, 1.3]), pw([1.1, 1.2, 1.3, 1.4]), E.T_WIRINGS)
    assert np.isclose(ch['change'], -0.1) and np.isclose(ch['se'], 0.0)
    assert E.per_wiring_change(pw([1.0, 1.1, 1.2, 1.3]), {'P3': dict(loss=1.0)}, E.T_WIRINGS)['change'] is None


def test_no_term_pays():
    ok = {k: dict(change=0.0, se=0.001) for k in E.TERM_BARS}
    nt = E.no_term_pays(ok, dict(change=0.01, se=0.001), [])
    assert nt['no_term_pays'] is True and nt['no_term_pays_firm'] is True and nt['pays_on'] == []
    nt = E.no_term_pays(dict(ok, **{'apl16/off': dict(change=0.1, se=0.001)}), dict(change=0.0, se=0.0), [])
    assert nt['no_term_pays'] is False and nt['pays_on'] == ['apl16/off']
    nt = E.no_term_pays(ok, dict(change=0.03, se=0.01), [])
    assert nt['no_term_pays'] is False and nt['no_term_pays_firm'] is None and nt['near_ties'] == ['cmix worse']
    nt = E.no_term_pays(ok, dict(change=0.0, se=0.0), ['rate_on'])
    assert nt['no_term_pays'] is False and nt['bands_kept'] is False
    assert E.no_term_pays(ok, None, [])['no_term_pays'] is None


def test_by_glomerulus_beyond_permuted_and_aas_alone():
    pw = lambda d: {w: dict(loss=v) for w, v in zip(E.T_WIRINGS, d)}      # noqa: E731
    point = pw([1.0, 1.0, 1.0, 1.0])
    draws = [pw([1.1, 1.11, 1.09, 1.1])] * 4 + [pw([1.0, 1.0, 1.0, 1.0])]
    bg = E.by_glomerulus(point, draws, 0.02)
    assert bg['specific'] is True and bg['specific_firm'] is True and bg['n_beaten'] == 4
    bg = E.by_glomerulus(point, [pw([1.0] * 4)] * 2 + draws[:3], 0.02)
    assert bg['specific'] is False
    assert E.by_glomerulus(point, draws[:3], 0.02)['specific'] is None
    near = [pw([1.03, 1.02, 1.035, 1.015])] * 5
    bg = E.by_glomerulus(point, near, 0.02)
    assert bg['specific'] is True and bg['specific_firm'] is None
    assert E.beyond_permuted(0.1, [0.02, 0.05], 0.0214) == dict(beyond_permuted=True, permuted_fitted_as_far=False)
    assert E.beyond_permuted(0.05, [0.04, 0.06], 0.0214)['beyond_permuted'] is False
    assert E.beyond_permuted(0.05, None, 0.0214)['beyond_permuted'] is None
    a = E.aas_alone(dict(change=-0.04, se=0.002), dict(change=-0.01, se=0.002))
    assert a['first_clause'] is True and a['aas_alone'] is True
    assert E.aas_alone(dict(change=-0.04, se=0.002), dict(change=-0.03, se=0.002))['aas_alone'] is False


def test_the_folds_shares_alone(monkeypatch):
    CM = _cm('Pb')
    CM.r0 = np.array([1.0, 1.0, 1.0, 1.0])
    monkeypatch.setattr(E, 'point_residuals', lambda CM_, v, target, terms=E.TERMS: np.atleast_2d(v['r']))
    folds = [['o0'], ['o1']]
    fold_v = {0: dict(r=np.array([0.5, 9.0, 0.5, 9.0])), 1: dict(r=np.array([9.0, 1.0, 9.0, 1.0]))}
    sh = E.fold_shares(CM, folds, fold_v, dict(r=np.zeros(4)), E.TERMS)
    assert [round(x['keep_share'], 6) for x in sh] == [0.5, 0.0] and [x['has_aa'] for x in sh] == [False, False]
    assert E.fold_shares(CM, [['aa', 'o0'], ['o1']], fold_v, dict(r=np.zeros(4)))[0]['has_aa'] is True


def _cells(falls=(True, False, False), holds=(None, None, None), status='ended', rises=(None, None, None)):
    return {c: dict(cell=c, fit=c, status=status, falls_where_fitted=f, holds=h, share_rises=r)
            for c, f, h, r in zip(E.CELLS, falls, holds, rises)}


def _pt(cell='Pb', role='record', hT=True, **kw):
    return dict(dict(cell=cell, fit=cell, role=role, label=f'E193f-{cell}-{role}', falls_where_fitted=True,
                     t_read=True, holds_on_T=hT, holds_on_T_firm=hT, near_ties=[]), **kw)


def test_the_letters():
    L = E.outcome_letters
    # (z) first
    assert L(True, _cells(), [_pt()])['first'] == 'z'
    # (a): holds on T and on odors left out
    assert L(False, _cells(holds=(True, None, None)), [_pt()])['first'] == 'a'
    # (b): holds on T, its cell does not keep half
    r = L(False, _cells(holds=(False, None, None)), [_pt()])
    assert r['first'] == 'b' and r['letters']['a'] is False
    # a near-tie on T turns no letter: (b) waits
    r = L(False, _cells(holds=(False, None, None)), [_pt(hT=True, holds_on_T_firm=None)])
    assert r['first'] is None and r['waits_on'] == 'b'
    # ... but not where the near-tie cannot change the letter: one point holds on T firmly, a near-tie beside it, and
    # neither cell holds on odors left out
    r = L(False, _cells(falls=(True, True, True), holds=(False, False, False)),
          [_pt('Pb'), _pt('Pbk', holds_on_T_firm=None), _pt('Pk', hT=False)])
    assert r['first'] == 'b' and r['letters']['c'] is False
    # a near-tie on T whose cell holds on odors left out leaves (a) waiting
    r = L(False, _cells(falls=(True, False, True), holds=(False, False, True)),
          [_pt('Pb'), _pt('Pbk', holds_on_T_firm=None)])
    assert r['first'] is None and r['waits_on'] == 'a'
    # (c): falls where fitted, none holds on T
    assert L(False, _cells(holds=(True, None, None)), [_pt(hT=False), _pt(role='ridge', hT=False)])['first'] == 'c'
    # (d): none falls where fitted
    assert L(False, _cells(falls=(False, False, False)), [])['first'] == 'd'
    # waits while a fit steps, or a falling fit's point is not read on T
    assert L(False, _cells(status='stepping'), [])['first'] is None
    assert L(False, _cells(holds=(True, None, None)), [_pt(t_read=False, hT=None)])['waits_on'] == 'a'
    # a point of a cell that does not fall turns nothing
    r = L(False, _cells(falls=(False, True, False), holds=(True, False, None)), [_pt('Pb'), _pt('Pk', hT=False)])
    assert r['first'] == 'c'
    # beside
    r = L(False, _cells(falls=(False, False, False), rises=(True, False, False)),
          [_pt('Pb', megamat_pays_firm=True), _pt('Pk', role='ridge', megamat_pays_firm=True)],
          {'B': dict(aas_alone=False), 'J': dict(aas_alone=True)},
          dict(falls_S_firm=True, passes_guard=False, keeps_firm=None, near_ties=['falls on S, half a']),
          ['', 'rate_on 0.03', None])
    assert r['first'] == 'd' and r['beside'] == ['e', 'f', 'g', 'h', 'i']
    assert r['e_cells'] == ['Pb'] and r['f_cells'] == ['Pb'] and r['g_points'] == ['J'] and r['i'] == 1
    assert r['h'] == dict(falls_S=True, inside_guard=False, keeps_panels=None)
    assert 'part G: falls on S, half a' in r['near_ties']


def test_the_gates_choices():
    pts = [dict(label='a', cell='Pb', change_T_b=-0.05, holds_on_odors=True, holds_on_T=True, t_read=True),
           dict(label='b', cell='Pb', change_T_b=-0.06, holds_on_odors=True, holds_on_T=True, t_read=True),
           dict(label='c', cell='Pk', change_T_b=-0.01, holds_on_odors=True, holds_on_T=False, t_read=True),
           dict(label='d', cell='Pbk', change_T_b=-0.02, holds_on_odors=False, holds_on_T=True, t_read=True)]
    gi = dict(label_draws=dict(ready=True, points=pts), fitted_model=dict(ready=True, points=pts),
              part_g_panels=dict(ready=True, falls_S=True, e139_class='improves'))
    assert [p['label'] for p in E.gate_choice('label_draws', gi)['chosen']] == ['b', 'c']
    assert [p['label'] for p in E.gate_choice('fitted_model', gi)['chosen']] == ['b', 'd']
    assert E.gate_choice('part_g_panels', gi)['open'] is True
    gi['part_g_panels']['e139_class'] = E.STRENGTH_COST
    assert E.gate_choice('part_g_panels', gi)['open'] is False
    gi['label_draws']['ready'] = False
    assert E.gate_choice('label_draws', gi) is None


def _listed_point(cell='Pb', label='E193f-Pb-s1-ridge-x1'):
    """A point's listed reads (its profile files written), as the advance lists them."""
    CM = _cm(cell)
    fit = dict(fit=cell, cell=cell, kind='true', terms=list(E.TERMS))
    x = np.linspace(-0.5, 0.5, CM.k)
    rows = E.point_rows(fit, CM, label, x, 'F', E.S_WIRINGS, E.FIT_PANELS)
    E.append_reads(rows)
    return CM, x


def test_the_gates_rows_and_part_gates(monkeypatch):
    rows = E.planned_rows()
    E.append_reads(rows)
    CM, x = _listed_point('Pb')
    lab = 'E193f-Pb-s1-ridge-x1'
    g = E.label_gains(lab)
    assert np.allclose(g, CM.to_gains @ x)
    lock = _p2b_lock(rows)
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: lock)
    # three planted glomeruli give no permutation within +-0.25 of the point: the draws are planted rolls
    monkeypatch.setattr(M, 'label_draws', lambda gains, n_free: [
        dict(seed=i, r=0.1, gains=np.roll(np.asarray(gains).reshape(len(M.SITES), n_free), 1, axis=1).ravel())
        for i in range(M.N_LABEL_DRAWS)])
    pts = [dict(label=lab, cell='Pb', fit='Pb', role='record', change_T_b=-0.05, holds_on_odors=True,
                holds_on_T=True, t_read=True)]
    gi = dict(label_draws=dict(ready=True, points=pts), fitted_model=dict(ready=True, points=pts),
              part_g_panels=dict(ready=False))
    M._write_json(E.out_dir() / E.SCORE_FILE, dict(time='t', gate_inputs=gi))
    rec = E.part_gates(log=lambda *_: None)
    assert sorted(rec['gates']) == ['fitted_model', 'label_draws']
    d = rec['gates']['label_draws']
    assert len(d['chosen'][0]['draws']) == 5 and d['n_rows'] == 60
    rl = E.read_list()
    gd = rl[rl['wave'] == E.GATED]
    assert len(gd) == 60 + 32 and set(gd[gd['gate'] == 'fitted_model']['context']) == {'A1'}
    fm = gd[gd['gate'] == 'fitted_model']
    assert len(fm) == 32 and set(fm['wiring']) == set(E.ALL_WIRINGS) and set(fm['panel']) == set(E.FITTED_PANELS)
    assert set(fm['profiles']) == {E.label_profiles(lab)}
    dr = gd[gd['gate'] == 'label_draws']
    assert set(dr['wiring']) == set(E.T_WIRINGS) and set(dr['panel']) == set(E.DRAW_PANELS)
    d1 = dr.iloc[0].to_dict()
    gains = E.label_gains(d1['label'])
    assert np.isclose(np.sort(gains[gains != 0]), np.sort(g[g != 0])).all()
    E.row_profiles(d1)
    E.check_listed(rl, lock)
    # a gate is decided once; part G's opens when its inputs are in
    gi['part_g_panels'] = dict(ready=True, falls_S=True, e139_class='improves')
    M._write_json(E.out_dir() / E.SCORE_FILE, dict(time='t2', gate_inputs=gi))
    rec = E.part_gates(log=lambda *_: None)
    rl = E.read_list()
    assert rec['gates']['label_draws']['score_time'] == 't' and (rl['gate'] == 'part_g_panels').sum() == 48
    assert int((rl['wave'] == E.GATED).sum()) == 140
    monkeypatch.setattr(E, 'require_lock', lambda check_git=True: _lock(rows))
    with pytest.raises(RuntimeError, match='p2b'):
        E.part_gates(log=lambda *_: None)


# ---------------------------------------------------------------------------
# piece 2b: a point's readings on T

def test_a_points_record_on_t(monkeypatch):
    frames = {h: dict(megamat=_entries(('megamat/kc_soma',), seed=2), six=_entries(('validation2/k',), seed=3),
                      apl16=_entries(('apl16/on', 'apl16/off'), seed=4)) for h in E.HALVES}
    rng = np.random.default_rng(5)
    fvals = {h: {t: {w: frames[h][t].frame['mean'].to_numpy() + rng.normal(0, 0.3, len(frames[h][t].frame))
                     for w in E.ALL_WIRINGS} for t in E.TERMS} for h in E.HALVES}
    fam = dict(E.readings_of(fvals, frames), vals=fvals, frames=frames)
    fam_wo = E.readings_of(fvals, frames, ('aa',))
    # the point halves every residual on T: it holds on T
    pvals = {h: {t: {w: 0.5 * (fvals[h][t][w] + frames[h][t].frame['mean'].to_numpy()) for w in E.T_WIRINGS}
                 for t in E.TERMS} for h in E.HALVES}
    monkeypatch.setattr(E, 't_values', lambda label, terms=E.TERMS, halves=E.HALVES, context='F': dict(
        vals={h: pvals[h] for h in halves}, held=True))
    tr = E.t_record('x', fam, fam_wo, 0.02)
    assert tr['holds_on_T'] is True and tr['loss_b']['change'] < -0.02 and tr['loss_a']['change'] < -0.02
    assert set(tr['terms_b']) == set(E.TERM_KEYS) and all(v['change'] < 0 for v in tr['terms_b'].values())
    assert np.isclose(tr['megamat_b']['change'], tr['megamat_b_without_aa']['change'])
    op = E.point_odor_parts(tr['vals']['b'], fam)
    assert set(op['term']) == set(E.TERMS) and np.isclose(op['share'].sum(), 1.0)
    monkeypatch.setattr(E, 't_values', lambda *a, **k: dict(vals=dict(fvals, **{
        h: {t: {w: fvals[h][t][w] for w in E.T_WIRINGS} for t in E.TERMS} for h in E.HALVES}), held=False))
    tr = E.t_record('x', fam, fam_wo, 0.02)
    assert tr['holds_on_T'] is None and np.isclose(tr['loss_b']['change'], 0.0)


# ---------------------------------------------------------------------------
# piece 2b: the amendment

def test_amendment_p2b_keeps_the_lock_before_it(monkeypatch, tmp_path):
    monkeypatch.undo()
    if not E.LOCK_COPY.exists():
        pytest.skip('no committed lock')
    text = E.LOCK_COPY.read_text()
    p = tmp_path / 'E193_lock.json'
    p.write_text(text)
    monkeypatch.setattr(E, 'LOCK_COPY', p)
    if E.PIECE2B_KEY in json.loads(text):
        assert M.amended_from(text, text)
        return
    rec = E.write_amendment(E.piece2b_amendment())
    assert M.amended_from(p.read_text(), text) and rec[E.PIECE2B_KEY]['id'] == 'p2b'
    assert rec[E.PIECE2B_KEY]['writing']['previous_lock_sha256'] == E._sha_text(text)
    assert set(rec[E.PIECE2B_KEY]['gates']['rules']) == set(E.GATE_ORDER)
    assert sum(E.GATE_BUDGETS.values()) == E.WAVES['gated']['budget'] == 232


def test_the_committed_amendment_is_the_codes(monkeypatch):
    monkeypatch.undo()
    if not E.LOCK_COPY.exists():
        pytest.skip('no committed lock')
    lock = json.loads(E.LOCK_COPY.read_text())
    if E.PIECE2B_KEY not in lock:
        pytest.skip('amendment p2b is not committed')
    a = {k: v for k, v in lock[E.PIECE2B_KEY].items() if k != 'writing'}
    assert a == E.piece2b_amendment()


# ---------------------------------------------------------------------------
# the write-up's tables

def test_the_writeups_names_and_profile_labels():
    sc = dict(points=[dict(label='E193f-Pb-s1-free-x2', t_read=True), dict(label='E193f-Pk-s1-ridge-x1', t_read=False)],
              fitted_model=[dict(name='A1-E193f-Pb-s1-free-x2', label='E193f-Pb-s1-free-x2')],
              cells={'W-Pbk': dict(record='E193f-W-Pbk-s1-ridge-x2', ridge='E193f-W-Pbk-s1-ridge-x2'),
                     'Pb': dict(record='E193f-Pb-s1-free-x2', ridge='E193f-Pb-s1-ridge-x2'),
                     'Pbk-pA': dict(record='E193f-Pbk-pA-s1-free-x2', ridge=None)})
    names = E.writeup_names(sc)
    assert names['F-E193f-Pb-s1-free-x2'] == (E.FAMILY, 'E193f-Pb-s1-free-x2')
    assert 'F-E193f-Pk-s1-ridge-x1' not in names
    assert names['A1-E193f-Pb-s1-free-x2'] == (E.FITTED, 'E193f-Pb-s1-free-x2')
    assert {f'{E.G_CONTEXT}-{a}' for a in E.G_ARMS} <= set(names)
    assert E.profile_labels(sc) == [('W-Pbk', 'E193f-W-Pbk-s1-ridge-x2'), ('Pb', 'E193f-Pb-s1-free-x2'),
                                    ('Pb', 'E193f-Pb-s1-ridge-x2'), ('Pbk-pA', 'E193f-Pbk-pA-s1-free-x2')]


def test_profile_rows_count_the_bounds_and_correlate_with_the_counts():
    free = ['A', 'B', 'C', 'D']
    gains = {'kcapl': {'A': M.S_MAX, 'B': 0.5, 'C': -0.5}, 'aplbouton': {'A': -M.S_MAX, 'D': 1.0}}
    claws = pd.DataFrame({'claw_apl_per_claw': [4.0, 3.0, 2.0, 1.0]}, index=free)
    tabs = {'cal1': claws, 'cal2': claws.assign(claw_apl_per_claw=[1.0, 2.0, 3.0, 4.0])}
    counted = {'aplbouton': {'A': 0.0, 'B': 1.0, 'C': 2.0, 'D': 3.0}}
    rows = pd.DataFrame(E.profile_rows('Pbk', 'L', gains, free, tabs, counted))
    k = rows[rows['site'] == 'kcapl'].set_index('calyx')
    assert list(k.index) == ['cal1', 'cal2'] and (k['n_at_bound'] == 1).all() and (k['n_free'] == 4).all()
    assert k.loc['cal1', 'log_gain_max'] == pytest.approx(M.S_MAX) and k.loc['cal1', 'log_gain_min'] == -0.5
    x = np.array([M.S_MAX, 0.5, -0.5, 0.0])
    assert k.loc['cal1', 'pearson'] == pytest.approx(np.corrcoef(x, [4, 3, 2, 1])[0, 1])
    assert k.loc['cal2', 'pearson'] == pytest.approx(-k.loc['cal1', 'pearson'])
    assert k.loc['cal1', 'spearman'] == pytest.approx(0.8) and (k['n'] == 4).all()
    b = rows[rows['site'] == 'aplbouton'].iloc[0]
    assert b['calyx'].startswith('hemibrain') and b['n_at_bound'] == 1
    assert b['pearson'] == pytest.approx(np.corrcoef([-M.S_MAX, 0, 0, 1.0], [0, 1, 2, 3])[0, 1])
    # a site with no count on hand gives one row with no correlation
    r = E.profile_rows('Pb', 'L', {'aplbouton': {'A': 1.0}}, free, {}, {})
    assert len(r) == 1 and r[0]['calyx'] == '' and r[0]['n'] == 0 and np.isnan(r[0]['pearson'])


def test_profile_table_from_the_listed_profiles(monkeypatch):
    rows = E.planned_rows()[:1]
    E.append_reads(rows)
    lab = rows[0]['label']
    monkeypatch.setattr(M, 'synapse_tables', lambda: (_ for _ in ()).throw(OSError('no tables')))
    df = E.profile_table(dict(cells={'M': dict(record=lab, ridge=lab)}))
    assert list(df['label']) == [lab] and df['error'].iloc[0].startswith('OSError')
    assert df['n_at_bound'].iloc[0] == 0 and df['log_gain_max'].iloc[0] == pytest.approx(np.log(2.0))
