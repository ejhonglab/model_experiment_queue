"""Tests of experiments/E185_glomerulus_apl_channels.py (E185, APL as glomerulus channels mixed by a measured pair
matrix), on planted wirings, similarities and olfsysm variables: the pair matrices (positive part, own channel for a
unit without data, the permuted labels), the mixing (rows summing to 1, exactly equal shares at beta 0), the unit
tables (one-hot from the units, the mixing's rows to them), the units' drive at beta 0 (the single APL's), the
factored reader against kcq.apl_units' own integration, setting the tables on a built model, the arms, 'specific'
against the permuted draws and the lock's rewrite. No model is run."""
import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from experiments import E185_glomerulus_apl_channels as M
from kcq import apl_units as AU


@pytest.fixture(autouse=True)
def no_simulation(monkeypatch, tmp_path):
    """No test here runs the model (the simulator builders raise); the results folders are temporary ones."""
    from experiments import E134_population_baseline as B
    from experiments import E83_cross_wiring_fit as E83
    from pyolfsysm import mb_model as PM

    def refuse(*a, **k):
        raise RuntimeError('a test reached a model simulation')
    for mod, name in ((E83, 'build_simulator'), (E83, 'wiring_parts'), (B, 'build_family'),
                      (PM, 'make_fixed_param_kc_simulator')):
        monkeypatch.setattr(mod, name, refuse)
    monkeypatch.setitem(M.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setitem(M.DIRS, 'local', tmp_path / 'local')


# ---------------------------------------------------------------------------
# a planted wiring: 6 KCs, 12 claws, glomeruli A to D with 2, 2, 1, 1 boutons; unit E has no bouton

GLOMS = ['A', 'A', 'B', 'B', 'C', 'D']
CLAW_BOUTON = [0, 2, 4, 1, 3, 5, 0, 2, 2, 3, 4, 5]
CLAW_KC = [1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6]
UNITS = ['A', 'B', 'C', 'D', 'E']


def _wiring():
    cols = pd.MultiIndex.from_arrays([GLOMS, list(range(10, 16)), list(range(6))],
                                     names=['glomerulus', 'pn_id', 'bouton_id'])
    idx = pd.MultiIndex.from_arrays([CLAW_KC, list(range(12)), ['g'] * 12], names=['kc_id', 'claw_id', 'kc_type'])
    a = np.zeros((12, 6))
    a[np.arange(12), CLAW_BOUTON] = 1.0
    return pd.DataFrame(a, index=idx, columns=cols)


def _claw_units():
    return np.array([UNITS.index(GLOMS[b]) for b in CLAW_BOUTON])


def _bouton_units():
    return np.array([UNITS.index(g) for g in GLOMS])


def _sim():
    """A planted similarity over A to D and Z (not a unit): negatives, a NaN (D has no variance)."""
    g = ['A', 'B', 'C', 'D', 'Z']
    S = np.array([[1.0, 0.6, -0.3, np.nan, 0.2],
                  [0.6, 1.0, 0.4, np.nan, -0.1],
                  [-0.3, 0.4, 1.0, np.nan, 0.5],
                  [np.nan, np.nan, np.nan, np.nan, np.nan],
                  [0.2, -0.1, 0.5, np.nan, 1.0]])
    return pd.DataFrame(S, index=g, columns=g)


# ---------------------------------------------------------------------------
# the pair matrices and the mixing

def test_positive_pairs_own_channel_without_data():
    P = M.positive_pairs(_sim(), UNITS)
    assert list(P.index) == UNITS and list(P.columns) == UNITS
    X = P.to_numpy()
    assert np.array_equal(np.diag(X), np.ones(5))
    assert X[0, 1] == 0.6 and X[1, 2] == 0.4 and X[0, 2] == 0.0        # the negative part dropped
    assert (X[3] == np.eye(5)[3]).all() and (X[:, 3] == np.eye(5)[3]).all()   # D: no variance, its own channel
    assert (X[4] == np.eye(5)[4]).all()                                  # E: no data
    assert np.array_equal(X, X.T)
    assert np.array_equal(M.identity_pairs(UNITS).to_numpy(), np.eye(5))


def test_with_data():
    assert M.with_data(_sim(), UNITS) == ['A', 'B', 'C']


def test_permute_labels_is_a_relabelling():
    P = M.positive_pairs(_sim(), UNITS)
    among = M.with_data(_sim(), UNITS)
    Q, pi = M.permute_labels(P, among, 18501)
    assert sorted(pi) == among and sorted(pi.values()) == among
    for g in UNITS:
        for h in UNITS:
            assert Q.loc[g, h] == P.loc[pi.get(g, g), pi.get(h, h)]
    assert (Q.loc['E'] == P.loc['E']).all() and (Q.loc['D'] == P.loc['D']).all()
    Q2, pi2 = M.permute_labels(P, among, 18501)
    assert pi2 == pi and Q2.equals(Q)
    assert np.allclose(np.sort(np.linalg.eigvalsh(Q.to_numpy())), np.sort(np.linalg.eigvalsh(P.to_numpy())))


def test_mixing_rows_and_the_two_ends():
    P = M.positive_pairs(_sim(), UNITS)
    for b in (0.0, 0.25, 0.5, 1.0):
        X = M.mixing(P, b).to_numpy()
        assert np.allclose(X.sum(axis=1), 1.0, rtol=0, atol=1e-12) and (X >= 0).all()
    assert (M.mixing(P, 0.0).to_numpy() == 1.0 / 5).all()                  # exactly equal shares
    assert np.allclose(M.mixing(P, 1.0).to_numpy(), M.row_normalized(P).to_numpy(), rtol=0, atol=1e-15)
    assert np.array_equal(M.mixing(M.identity_pairs(UNITS), 1.0).to_numpy(), np.eye(5))
    X = M.mixing(P, 0.5).to_numpy()
    assert X[0, 1] == pytest.approx(0.5 / 5 + 0.5 * 0.6 / 1.6)
    with pytest.raises(ValueError):
        M.mixing(P, 1.5)
    with pytest.raises(ValueError):
        M.row_normalized(pd.DataFrame([[0.0, 0.0], [0.0, 1.0]]))


def test_matrices_through_the_lock_exactly():
    mats, rec = M.pair_matrices(UNITS, _sim(), _sim())
    assert set(mats) == set(M.MATRICES)
    assert rec['coact_units'] == ['A', 'B', 'C']
    lock = dict(matrices={k: json.loads(json.dumps(M.matrix_record(v))) for k, v in mats.items()})
    for k, v in mats.items():
        assert M.matrix_from_lock(lock, k).equals(v)
    lock['matrices']['coact']['values'][0][1] += 1e-12
    with pytest.raises(RuntimeError):
        M.matrix_from_lock(lock, 'coact')


# ---------------------------------------------------------------------------
# the unit tables

def test_channel_tables():
    W = _wiring()
    P = M.positive_pairs(_sim(), UNITS)
    mix = M.mixing(P, 0.5)
    t = M.channel_tables(W, UNITS, mix, 'x')
    assert t.n_units == 5 and t.apl_kc.shape == (12, 5) and t.apl_pn.shape == (6, 5)
    cu, bu = _claw_units(), _bouton_units()
    assert np.array_equal(t.apl_kc.toarray(), np.eye(5)[cu])
    assert np.array_equal(t.apl_pn.toarray(), np.eye(5)[bu])
    assert np.array_equal(t.kc_apl.toarray(), mix.to_numpy()[cu])
    assert np.array_equal(t.pn_apl.toarray(), mix.to_numpy()[bu])
    AU.check_tables(t, 12, 6)
    with pytest.raises(ValueError, match='not units'):
        M.channel_tables(W, ['A', 'B', 'C'], M.mixing(M.identity_pairs(['A', 'B', 'C']), 1.0), 'y')


def test_unit_drive_at_beta_0_is_the_single_apl():
    W = _wiring()
    rng = np.random.default_rng(1)
    xc, xb = rng.uniform(0, 3, 12), rng.uniform(0, 2, 6)
    t0 = M.channel_tables(W, UNITS, M.mixing(M.positive_pairs(_sim(), UNITS), 0.0), 'b0')
    u = M.unit_drive(t0, xc, xb)
    assert np.allclose(5 * u, xc.sum() + xb.sum(), rtol=1e-14, atol=0)      # times the number of units, as olfsysm
    assert (u == u[0]).all()
    t1 = M.channel_tables(W, UNITS, M.mixing(M.identity_pairs(UNITS), 1.0), 'own1')
    u1 = M.unit_drive(t1, xc, xb)
    own = np.bincount(_claw_units(), xc, minlength=5) + np.bincount(_bouton_units(), xb, minlength=5)
    assert np.allclose(u1, own, rtol=1e-14, atol=0) and u1[4] == 0.0


def test_factored_equals_the_tables():
    W = _wiring()
    mix = M.mixing(M.positive_pairs(_sim(), UNITS), 0.25)
    t = M.channel_tables(W, UNITS, mix, 'x')
    v = np.random.default_rng(2).uniform(0, 1, 12)
    assert np.allclose(M._Factored(mix.to_numpy(), _claw_units()) @ v, t.kc_apl.T @ v, rtol=1e-14, atol=0)


def _fake_vars(t: AU.UnitTables, W: pd.DataFrame, seed: int = 3):
    """olfsysm-like variables for kcq.apl_units' units step (the family's form), with the tables `t`."""
    rng = np.random.default_rng(seed)
    kc = SimpleNamespace(pn_claw_to_apl=True, claw_dynamics=False, apl_inh_divisive=False,
                         allow_net_inh_per_claw=False, n_apl_units=t.n_units, apl_taum=0.05)
    mp = SimpleNamespace(kc=kc, pn=SimpleNamespace(bouton_inh_divisive=False, preset_wAPLPN=True,
                                                   preset_wPNAPL=True), time_dt=0.0005)
    rkc = SimpleNamespace(wPNKC=W.to_numpy(), wAPLKC=rng.uniform(0.5, 2, (12, 1)),
                          wKCAPL=rng.uniform(0.5, 2, (1, 12)), ext_inh=np.zeros(0),
                          wAPLKC_units=sparse.csc_matrix(t.apl_kc), wKCAPL_units=sparse.csc_matrix(t.kc_apl.T),
                          apl_unit_coupling=sparse.csc_matrix((t.n_units, t.n_units)))
    rpn = SimpleNamespace(wPNAPL=rng.uniform(0.5, 2, (1, 6)), bouton_ext_inh=np.zeros(0),
                          wPNAPL_units=sparse.csc_matrix(t.pn_apl.T))
    return mp, SimpleNamespace(kc=rkc, pn=rpn)


def test_factored_reader_integrates_as_kcq_apl_units():
    W = _wiring()
    mix = M.mixing(M.positive_pairs(_sim(), UNITS), 0.5)
    t = M.channel_tables(W, UNITS, mix, 'x')
    mp, rv = _fake_vars(t, W)
    b = np.random.default_rng(4).uniform(0, 50, (6, 400))
    b[:, :3] = np.nan
    ref = AU.unit_potentials(mp, rv, b)
    reader = M.ChannelClawReader(mix.to_numpy(), _claw_units(), _bouton_units())
    got = AU.unit_potentials(mp, rv, b, step=reader.step(mp, rv))
    assert np.allclose(got, ref, rtol=1e-12, atol=1e-12) and np.abs(ref).max() > 0
    assert set(reader.checks[0]) == {'Uka', 'Upa'} and max(reader.checks[0].values()) <= M.FACTORED_TOL
    # a reader given another mixing than olfsysm's tables refuses
    bad = M.ChannelClawReader(M.mixing(M.identity_pairs(UNITS), 1.0).to_numpy(), _claw_units(), _bouton_units())
    with pytest.raises(RuntimeError, match='differs'):
        bad.step(mp, rv)


def test_potentials_table():
    recs = [dict(windows=['win'], potentials={'eb': {'win': np.arange(5.0)}, 'pa': {'win': np.ones(5)}}),
            dict(windows=['win'], potentials={'eb': {'win': np.zeros(5)}, 'pa': {'win': np.ones(5)}})]
    df = M.potentials_table(recs, UNITS)
    assert list(df.columns) == UNITS and df.shape == (4, 5)
    assert df.loc[('on', 'win', 'eb')].tolist() == [0, 1, 2, 3, 4]
    assert df.loc[('off', 'win', 'eb')].tolist() == [0] * 5


# ---------------------------------------------------------------------------
# setting the tables on a built model

def _fake_built(W: pd.DataFrame, n_apl_units: int = 1):
    rng = np.random.default_rng(5)
    wAPLKC_unscaled, wKCAPL_unscaled = rng.uniform(0.5, 2, (12, 1)), rng.uniform(0.5, 2, (1, 12))
    wAPLPN_unscaled, wPNAPL_unscaled = rng.uniform(0.5, 2, (6, 1)), rng.uniform(0.5, 2, (1, 6))
    apl_unit_coupling = None

    def sim(p):
        return wAPLKC_unscaled, wKCAPL_unscaled, wAPLPN_unscaled, wPNAPL_unscaled, apl_unit_coupling
    mp = SimpleNamespace(kc=SimpleNamespace(n_apl_units=n_apl_units))
    rv = SimpleNamespace(kc=SimpleNamespace(wAPLKC=np.ones((12, 1))), pn=SimpleNamespace(wAPLPN=np.ones((6, 1))))
    return SimpleNamespace(sim=sim, vars=lambda: (mp, rv, None), params={'fixed_thr': 1.0}, info=dict(kws={})), mp, rv


def test_set_units():
    W = _wiring()
    t = M.channel_tables(W, UNITS, M.mixing(M.positive_pairs(_sim(), UNITS), 0.25), 'x')
    built, mp, rv = _fake_built(W)
    rec = M.set_units(built, t)
    assert mp.kc.n_apl_units == 5 and rec['n_units'] == 5 and rec['tables_sha256'] == t.digest()
    assert rv.kc.apl_unit_coupling.shape == (5, 5) and rv.kc.apl_unit_coupling.nnz == 0
    assert np.array_equal(rv.kc.wKCAPL_units.toarray(), t.kc_apl.T.toarray())
    assert np.array_equal(rv.pn.wAPLPN_units.toarray(), t.apl_pn.toarray())
    with pytest.raises(RuntimeError, match='already'):
        M.set_units(built, t)
    built2, _, _ = _fake_built(W, n_apl_units=1)
    built2.params['apl_unit_coupling'] = 1.0
    with pytest.raises(RuntimeError):
        M.set_units(built2, t)


# ---------------------------------------------------------------------------
# the arms, 'specific' and the lock

def test_arms_and_step1():
    assert len(M.ARMS) == 11 and len(M.STEP1) == 11
    tests = [a for a in M.ARMS.values() if a.role == 'test']
    assert sorted((a.matrix, a.beta) for a in tests) == sorted(
        (m, b) for m in ('own', 'coact', 'prox') for b in (0.25, 0.5, 1.0))
    ctl = [a for a in M.ARMS.values() if a.role == 'control']
    assert sorted(a.matrix for a in ctl) == ['coactperm1', 'coactperm2'] and all(a.beta == 0.5 for a in ctl)
    assert all(set(a.control) == {c.name for c in ctl} for a in tests)
    jobs = M.planned_reads(wirings=('P3', 'P4', 'M2', 'M3'))
    assert len(jobs) == 44 and jobs[0] == ('ch-own-b50', 'P3')
    for a in list(M.ARMS) + [M.IDENTITY_ARM.name]:
        assert '_' not in a and M.parse_tag(M.read_tag(a, 'P3')) == (a, 'megamat', 'P3')
    assert M.IDENTITY_ARM.beta == 0.0


def test_specific_against_the_permuted_draws():
    c1, c2 = M._CONTROLS
    by = {a: dict(scored=False) for a in M.ARMS}
    co = {}
    for a, d in (('ch-coact-b50', -0.05), ('ch-own-b100', -0.01), (c1, 0.0), (c2, 0.001)):
        by[a] = dict(scored=True, d_stage=d)
        co[a] = {w: dict(error=2.0 if a.startswith('ch-coact-b') else 3.0) for w in ('P3', 'P4', 'M2', 'M3')}
    sp = M.specific_rows(by, co)
    assert sp['ch-coact-b50']['specific_strength'] is True and sp['ch-coact-b50']['control_beta'] == 'same'
    assert sp['ch-coact-b50']['specific_coresponse'] is True
    assert sp['ch-own-b100']['specific'] is False and sp['ch-own-b100']['control_beta'] == 'across beta'
    assert sp['ch-prox-b50']['specific'] is None
    by[c2] = dict(scored=False)
    assert M.specific_rows(by, co)['ch-coact-b50']['controls_read'] == c1


def test_lock_rewrite_refused_once_reads_exist(monkeypatch, tmp_path):
    copy = tmp_path / 'E185_lock.json'
    monkeypatch.setattr(M, 'LOCK_COPY', copy)
    rec = dict(units=UNITS, arms=M._arms_json(), step1=list(M.STEP1), time='t0', host='h')
    monkeypatch.setattr(M, 'lock_contents', lambda: dict(rec))
    M.write_lock()
    assert M.lock_path().read_bytes() == copy.read_bytes()
    lock = M.require_lock(check_git=False)
    M._same_arms(lock)
    pd.DataFrame([dict(tag='ch-own-b50_megamat_P3')]).to_csv(M.out_dir() / 'reads_h_h-1.csv', index=False)
    monkeypatch.setattr(M, 'lock_contents', lambda: dict(rec, time='t1'))
    M.write_lock()                                        # only the time changes: allowed
    monkeypatch.setattr(M, 'lock_contents', lambda: dict(rec, units=UNITS[:4]))
    with pytest.raises(RuntimeError, match='reads exist'):
        M.write_lock()
    with pytest.raises(PermissionError):
        M.require_lock(check_git=True)                    # a temporary file is not committed


def test_rel_spread():
    pot = np.array([[1.0, 1.0, 1.0], [2.0, 3.0, 4.0], [0.0, 0.0, 0.0]])
    assert M._rel_spread(pot) == pytest.approx(2.0 / 3.0)
    assert M._rel_spread(np.zeros((2, 3))) == 0.0


def test_variants_one_row_per_archived_read(tmp_path):
    """variants.csv: one row per archived run.json, the arm's matrix and beta from its spec, the parameters from the
    reads; a run without a row in the reads is refused."""
    arch = tmp_path / 'arch'
    (arch / 'read').mkdir(parents=True)
    tag = 'ch-own-b50_megamat_P3'
    run = dict(tag=tag, arm='ch-own-b50', base='F', panel='megamat', wiring='P3', hold_form='E139',
               start_run='megamat_held_P3', model='C2',
               spec=dict(name='ch-own-b50', matrix='own', beta=0.5, role='test', description='own'))
    (arch / 'read' / f'{tag}_run.json').write_text(json.dumps(run))
    pd.DataFrame([dict(tag=tag, n_units=54, fixed_thr=27.9, apl_factor=0.61, unit_potential_cv_on=0.39,
                       host='viki', lane='viki')]).to_csv(M.out_dir() / 'reads_viki_viki.csv', index=False)
    df = M.write_variants(arch)
    assert len(df) == 1 and df.loc[0, 'matrix'] == 'own' and df.loc[0, 'beta'] == 0.5
    assert df.loc[0, 'n_units'] == 54 and df.loc[0, 'apl_factor'] == 0.61
    (arch / 'read' / 'x_megamat_P3_run.json').write_text(json.dumps(dict(tag='x_megamat_P3')))
    with pytest.raises(ValueError, match='no row in the reads'):
        M.write_variants(arch)
