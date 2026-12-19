"""APL split into units in the family's model (E162, a local APL in the best family): the family's simulator with APL
as olfsysm's units, the units' shares of the claws' and boutons' APL synapses and the controls on them (permuted among
claws of one KC type, equal shares), the units' potentials of a run, and the claws' net drive with each claw's own APL
inhibition (E134's claw reader for such a model).

olfsysm runs the units when `n_apl_units` > 1 (olfsysm.cpp `sim_KC_layer`): each unit has its own potential, driven by
its shares of the claws' and boutons' weighted input times the number of units (units are compartments of equal size,
each with 1 / n of the leak), coupled to its neighbours, and each claw (bouton) is inhibited by its weight times its
shares of the units' potentials. pyolfsysm builds the shares from Pratyush's hemibrain tables only when it builds the
APL weights itself (`fit_mb_model` refuses `apl_unit_coupling` with hardcoded `_wAPLKC`), so `units_simulator` builds
that way and then sets the family's four unscaled APL weights in the simulator in place, as E161 and E83's profiles set
weights.

olfsysm records the units' potentials only when told before its variables are built (`save_apl_unit_sims`, sized at
`RunVars` construction, not by `run_KC_sims`'s `ensure_rec`), which pyolfsysm's fixed-parameter simulator does only with
all of the dynamics (`return_dynamics`, too large for a whole panel); it records their mean over units as APL's activity
(`inh_sims`). So `unit_potentials` integrates them again from the run's saved bouton rates by sim_KC_layer's steps, and
checks their mean against olfsysm's `inh_sims`.
"""
from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass
from typing import Callable, List, Mapping, Optional, Sequence

import numpy as np
import pandas as pd
from scipy import sparse

# the model kwarg (beside fit_mb_model's apl_unit_coupling) naming the unit tables: 'hemibrain' (pyolfsysm's, the
# default), 'perm<seed>' (`permuted`), 'equal<n>' (`equal_shares`); popped before the kwargs reach pyolfsysm
TABLES_KW = '_apl_unit_tables'
# the mean over units of `unit_potentials` must equal olfsysm's inh_sims to this, relative to the largest |inh|
MEAN_CHECK_TOL = 1e-9
# the four APL weights, as pyolfsysm's simulator holds them unscaled (closure cells '<name>_unscaled')
WEIGHTS = ('wAPLKC', 'wKCAPL', 'wAPLPN', 'wPNAPL')
# the weights given in place of pyolfsysm's own that must equal its own to rounding (the APL->KC weights are the
# family's breadth-weighted ones, so they differ by design; E162's rulings of 2026-12-03 16:32, edit 3)
BUILT_EQUAL = ('wKCAPL', 'wAPLPN', 'wPNAPL')
BUILT_EQUAL_TOL = 1e-9

# the units' potentials of each run a `UnitsClawReader` read, in order (one record per run: 'windows' the window names,
# 'potentials' odor -> {window: units' mean potentials}); a caller clears it before a read and takes it after
RECORDS: List[dict] = []


@dataclass(frozen=True, eq=False)
class UnitTables:
    """The fraction of each claw's and each bouton's APL synapses in each APL unit, as olfsysm takes them (rows sum to
    1, or to 0 for one without synapses on that side): `apl_kc` and `kc_apl` (claws x units, olfsysm's claw order;
    APL->claw and claw->APL), `apl_pn` and `pn_apl` (boutons x units, olfsysm's bouton order), `name` ('hemibrain',
    'perm<seed>', 'equal<n>'), and `distances` (units x units path distances, from which pyolfsysm's
    `get_apl_unit_coupling` makes the coupling) where the units are not the hemibrain's (None: the hemibrain's,
    `load_apl_unit_distances`)."""
    name: str
    apl_kc: sparse.csr_matrix
    kc_apl: sparse.csr_matrix
    apl_pn: sparse.csr_matrix
    pn_apl: sparse.csr_matrix
    distances: Optional[pd.DataFrame] = None

    @property
    def n_units(self) -> int:
        return int(self.apl_kc.shape[1])

    def digest(self) -> str:
        """sha256 of the four tables (shapes, sparsity patterns and values) and the distances."""
        h = hashlib.sha256()
        for m in (self.apl_kc, self.kc_apl, self.apl_pn, self.pn_apl):
            m = sparse.csr_matrix(m, copy=True)
            m.sum_duplicates()
            m.sort_indices()
            for a in (np.asarray(m.shape, dtype='<i8'), m.indptr.astype('<i8'), m.indices.astype('<i8'),
                      m.data.astype('<f8')):
                h.update(a.tobytes())
        if self.distances is not None:
            h.update(np.ascontiguousarray(self.distances.to_numpy(dtype=float), dtype='<f8').tobytes())
        return h.hexdigest()

    def __str__(self) -> str:
        return f'UnitTables({self.name}, {self.n_units} units, sha256:{self.digest()[:12]})'


def tables_of(rv, name: str = 'hemibrain') -> UnitTables:
    """The unit tables olfsysm's variables `rv` hold (as `fit_mb_model` set them, for the hemibrain's units)."""
    return UnitTables(name=name, apl_kc=sparse.csr_matrix(rv.kc.wAPLKC_units),
                      kc_apl=sparse.csr_matrix(rv.kc.wKCAPL_units).T.tocsr(),
                      apl_pn=sparse.csr_matrix(rv.pn.wAPLPN_units),
                      pn_apl=sparse.csr_matrix(rv.pn.wPNAPL_units).T.tocsr())


def check_tables(tables: UnitTables, n_claws: Optional[int] = None, n_boutons: Optional[int] = None) -> None:
    """ValueError unless every share is non-negative, every row sums to 1 or 0, the four tables have one number of
    units, and (where given) the numbers of claws and boutons are olfsysm's."""
    if n_claws is not None and (tables.apl_kc.shape[0] != n_claws or tables.kc_apl.shape[0] != n_claws):
        raise ValueError(f'{tables}: {tables.apl_kc.shape[0]} claws; olfsysm has {n_claws}')
    if n_boutons is not None and (tables.apl_pn.shape[0] != n_boutons or tables.pn_apl.shape[0] != n_boutons):
        raise ValueError(f'{tables}: {tables.apl_pn.shape[0]} boutons; olfsysm has {n_boutons}')
    for m in (tables.apl_kc, tables.kc_apl, tables.apl_pn, tables.pn_apl):
        s = np.asarray(m.sum(axis=1)).ravel()
        if m.shape[1] != tables.n_units or (sparse.csr_matrix(m).data < 0).any() \
                or not ((np.abs(s - 1.0) < 1e-9) | (s == 0)).all():
            raise ValueError(f'{tables}: shares must be non-negative and each row sum to 1 or 0, in one number of units')


def set_tables(mp, rv, tables: UnitTables) -> None:
    """Sets `tables` on olfsysm's variables (in olfsysm's orientations: wAPLKC_units claws x units, wKCAPL_units units x
    claws, and likewise for the boutons) and the number of units. The coupling between units is set at every simulation
    by pyolfsysm's simulator from its distances (`set_simulator_tables` sets those too); olfsysm checks the tables at
    every run (olfsysm.cpp `check_apl_units`)."""
    check_tables(tables, np.asarray(rv.kc.wAPLKC).size, np.asarray(rv.pn.wAPLPN).size)
    rv.kc.wAPLKC_units = sparse.csc_matrix(tables.apl_kc)
    rv.kc.wKCAPL_units = sparse.csc_matrix(tables.kc_apl.T)
    rv.pn.wAPLPN_units = sparse.csc_matrix(tables.apl_pn)
    rv.pn.wPNAPL_units = sparse.csc_matrix(tables.pn_apl.T)
    mp.kc.n_apl_units = int(tables.n_units)


def set_simulator_tables(cells: Mapping, tables: UnitTables) -> None:
    """Sets `tables` on a pyolfsysm fixed-parameter simulator built with `apl_unit_coupling` (its closure `cells`: 'mp',
    'rv', 'apl_unit_dists'), with their own distances in place of the hemibrain's where they have them."""
    set_tables(cells['mp'].cell_contents, cells['rv'].cell_contents, tables)
    if tables.distances is not None:
        cells['apl_unit_dists'].cell_contents = tables.distances
    elif cells['apl_unit_dists'].cell_contents.shape[0] != tables.n_units:
        raise ValueError(f"{tables}: {tables.n_units} units; the simulator's distances have "
                         f"{cells['apl_unit_dists'].cell_contents.shape[0]}")


def _permute_rows(group: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """A row order that permutes rows within each value of `group` (rows of group -1 stay)."""
    order = np.arange(len(group))
    for g in np.unique(group):
        if g < 0:
            continue
        rows = np.flatnonzero(group == g)
        order[rows] = rows[rng.permutation(len(rows))]
    return order


def _groups(a: sparse.spmatrix, b: sparse.spmatrix, labels) -> np.ndarray:
    """Each row's group for `permuted`: its label crossed with whether it has shares in `a` and in `b`; -1 for a row
    with shares in neither."""
    ha = np.asarray(a.sum(axis=1)).ravel() > 0
    hb = np.asarray(b.sum(axis=1)).ravel() > 0
    lab = pd.Series([str(x) for x in labels]).astype('category').cat.codes.to_numpy().astype(np.int64)
    g = lab * 4 + ha * 2 + hb
    g[~(ha | hb)] = -1
    return g


def permuted(tables: UnitTables, claw_kc_type: Sequence, seed: int) -> UnitTables:
    """Part P's control: the claws' shares (their APL->claw and claw->APL rows together) permuted among claws of one KC
    type, and the boutons' (both rows together) among boutons, by `seed`. Rows move only among rows with shares on the
    same sides (a row of zeros stays), so each claw's and bouton's weight summed over the units is kept."""
    if len(claw_kc_type) != tables.apl_kc.shape[0]:
        raise ValueError(f'{len(claw_kc_type)} KC types for {tables.apl_kc.shape[0]} claws')
    rng = np.random.default_rng(int(seed))
    oc = _permute_rows(_groups(tables.apl_kc, tables.kc_apl, claw_kc_type), rng)
    ob = _permute_rows(_groups(tables.apl_pn, tables.pn_apl, np.zeros(tables.apl_pn.shape[0])), rng)
    return UnitTables(name=f'perm{int(seed)}', apl_kc=sparse.csr_matrix(tables.apl_kc)[oc],
                      kc_apl=sparse.csr_matrix(tables.kc_apl)[oc], apl_pn=sparse.csr_matrix(tables.apl_pn)[ob],
                      pn_apl=sparse.csr_matrix(tables.pn_apl)[ob], distances=tables.distances)


def equal_shares(n_claws: int, n_boutons: int, n_units: int = 2) -> UnitTables:
    """The single APL as units: `n_units` units at equal distances, each holding an equal share of every claw's and
    bouton's synapses. olfsysm needs more than one unit and gives each 1 / n of the leak, so one unit holding every
    synapse would be n times the single APL; n units with equal shares each have the single APL's potential, whatever
    the coupling. With n = 2 the shares are halves, exact in floating point."""
    from pyolfsysm.mb_model import APL_UNIT
    if n_units < 2:
        raise ValueError('olfsysm needs more than one unit')

    def m(n: int) -> sparse.csr_matrix:
        return sparse.csr_matrix(np.full((n, n_units), 1.0 / n_units))
    idx = pd.Index(np.arange(n_units), name=APL_UNIT)
    d = pd.DataFrame(np.ones((n_units, n_units)) - np.eye(n_units), index=idx, columns=idx)
    return UnitTables(name=f'equal{n_units}', apl_kc=m(n_claws), kc_apl=m(n_claws), apl_pn=m(n_boutons),
                      pn_apl=m(n_boutons), distances=d)


def claw_kc_types(W: pd.DataFrame) -> np.ndarray:
    """Each claw's KC type, from a claw x bouton wiring's index."""
    from kcq import harness as H
    if H.KC_TYPE_LEVEL not in (W.index.names or []):
        raise ValueError(f"the wiring's index has no {H.KC_TYPE_LEVEL!r} level: {W.index.names}")
    return np.asarray([str(x) for x in W.index.get_level_values(H.KC_TYPE_LEVEL)])


def tables_for(name: str, rv, claw_kc_type: Sequence) -> UnitTables:
    """The unit tables named `name` for olfsysm's variables `rv` built with the hemibrain's units: 'hemibrain' (as
    built), 'perm<seed>' (`permuted` with that seed) or 'equal<n>' (`equal_shares`)."""
    if name == 'hemibrain':
        return tables_of(rv)
    m = re.fullmatch(r'perm(\d+)', name)
    if m:
        return permuted(tables_of(rv), claw_kc_type, int(m.group(1)))
    m = re.fullmatch(r'equal(\d+)', name)
    if m:
        return equal_shares(np.asarray(rv.kc.wAPLKC).size, np.asarray(rv.pn.wAPLPN).size, int(m.group(1)))
    raise ValueError(f'unit tables {name!r}: not hemibrain, perm<seed> or equal<n>')


def _share_sums(tables: UnitTables) -> dict:
    """Each weight's rows' sums of shares (claws for wAPLKC / wKCAPL, boutons for wAPLPN / wPNAPL)."""
    m = dict(wAPLKC=tables.apl_kc, wKCAPL=tables.kc_apl, wAPLPN=tables.apl_pn, wPNAPL=tables.pn_apl)
    return {k: np.asarray(v.sum(axis=1)).ravel() for k, v in m.items()}


def support(tables: UnitTables, weights: Mapping) -> dict:
    """Per weight (WEIGHTS), the rows with a non-zero weight, with shares, with a weight and no shares (olfsysm would
    inhibit or drive nothing through them: the units' path assumes none) and with shares and no weight.

    Args:
        tables: the unit tables.
        weights: the four weights, each over the tables' rows.
    """
    out = {}
    for k, sh in _share_sums(tables).items():
        w = np.asarray(weights[k].to_numpy(dtype=float) if hasattr(weights[k], 'to_numpy') else weights[k],
                       dtype=float).ravel()
        if w.size != sh.size:
            raise ValueError(f'{k}: {w.size} weights, {sh.size} rows of shares')
        out[k] = dict(weighted=int((w != 0).sum()), shared=int((sh != 0).sum()),
                      weight_without_shares=int(((w != 0) & (sh == 0)).sum()),
                      shares_without_weight=int(((w == 0) & (sh != 0)).sum()))
    return out


def check_support(sup: Mapping) -> None:
    """ValueError if any claw or bouton has a non-zero weight and shares that sum to 0 (`support`)."""
    bad = {k: v['weight_without_shares'] for k, v in sup.items() if v['weight_without_shares']}
    if bad:
        raise ValueError(f'rows with a weight and no unit shares: {bad}')


def check_built_vs_given(built_vs_given: Mapping[str, float], tol: float = BUILT_EQUAL_TOL) -> None:
    """RuntimeError unless the given KC->APL, APL->bouton and bouton->APL weights (BUILT_EQUAL) equal pyolfsysm's own to
    `tol` (relative; `units_simulator`'s 'built_vs_given'). The APL->KC weights are not compared."""
    bad = {k: built_vs_given.get(k) for k in BUILT_EQUAL
           if built_vs_given.get(k) is None or not built_vs_given[k] <= tol}
    if bad:
        raise RuntimeError(f"given APL weights differ from pyolfsysm's own by more than {tol:g} (relative): {bad}")


def summed_weights(weights, shares) -> np.ndarray:
    """Each claw's (or bouton's) weight summed over the units: its weight times each of its shares, summed."""
    w = np.asarray(weights, dtype=float).ravel()
    if sparse.issparse(shares):
        return np.asarray((sparse.diags(w) @ sparse.csr_matrix(shares)).sum(axis=1)).ravel()
    return (w[:, None] * np.asarray(shares, dtype=float)).sum(axis=1)


def units_simulator(orn: pd.DataFrame, params: Mapping[str, float], model_kws: Mapping, W: pd.DataFrame,
                    weights: Mapping) -> tuple:
    """pyolfsysm's fixed-parameter simulator with APL split into units, carrying given APL weights.

    Built by `make_fixed_param_kc_simulator(orn, initial_params=params, **model_kws, _wPNKC=W)` with no hardcoded APL
    weights (pyolfsysm builds the units' shares only so: mb_model.py's `fit_mb_model` refuses `apl_unit_coupling` with
    `_wAPLKC`); then the simulator's four unscaled APL weights (closure cells '<name>_unscaled', which it scales at
    every simulation) are set in place to `weights`, its weight normalization turned off as with hardcoded weights
    (`normalize_apl_weights` acts only in olfsysm's tuning, which the simulator does not run), and the unit tables
    named by `model_kws[TABLES_KW]` (default 'hemibrain') set (`tables_for`).

    Args:
        orn: the ORN input.
        params: the starting parameters (the simulator's initial parameters).
        model_kws: `make_fixed_param_kc_simulator` kwargs, with 'apl_unit_coupling' and optionally TABLES_KW.
        W: the claw x bouton wiring.
        weights: the four APL weights (WEIGHTS), each over W's claws (wAPLKC, wKCAPL) or boutons (wAPLPN, wPNAPL) in
            W's order.

    Returns:
        (simulate, cells, record): the closure cells ('mp', 'rv', 'odor_order', '<name>_unscaled', 'apl_unit_dists',
        ...), and a record: 'tables' (name), 'tables_sha256', 'n_units', 'built_vs_given' (per weight the largest
        relative difference between pyolfsysm's own normalized weights and the given ones), 'support' (`support` of
        the tables set and the given weights).

    Raises:
        ValueError: a claw or bouton has a given weight and no shares in the tables set (`check_support`).
    """
    from pyolfsysm.mb_model import make_fixed_param_kc_simulator
    kws = dict(model_kws)
    name = str(kws.pop(TABLES_KW, 'hemibrain'))
    if kws.get('apl_unit_coupling') is None:
        raise ValueError('units_simulator needs apl_unit_coupling')
    if any(k in kws for k in ('_wAPLKC', '_wKCAPL', '_wAPLPN', '_wPNAPL')):
        raise ValueError('APL weights are given through `weights`, not as hardcoded kwargs')
    sim, _ = make_fixed_param_kc_simulator(orn, initial_params=dict(params), **kws, _wPNKC=W)
    cells = dict(zip(sim.__code__.co_freevars, sim.__closure__))
    mp, rv = cells['mp'].cell_contents, cells['rv'].cell_contents
    rec = dict(built_vs_given={})
    for k in WEIGHTS:
        c = cells[f'{k}_unscaled'].cell_contents
        w = np.asarray(weights[k].to_numpy(dtype=float) if hasattr(weights[k], 'to_numpy') else weights[k],
                       dtype=float).ravel()
        if c.size != w.size:
            raise RuntimeError(f'{k}: {c.size} weights in the simulator, {w.size} given')
        b = np.asarray(c, dtype=float).ravel()
        rec['built_vs_given'][k] = float(np.max(np.abs(b - w) / np.maximum(np.abs(w), 1e-300)))
        c[...] = w.reshape(c.shape)
    mp.kc.normalize_apl_weights = False
    t = tables_for(name, rv, claw_kc_types(W))
    if name != 'hemibrain':
        set_simulator_tables(cells, t)
    rec['support'] = support(t, weights)
    check_support(rec['support'])
    rec.update(tables=t.name, tables_sha256=t.digest(), n_units=t.n_units)
    return sim, cells, rec


def _check_supported(mp, rv) -> None:
    """`unit_potentials` follows sim_KC_layer's steps for the family's form and its two gains only: APL driven by the
    claws' input (pn_claw_to_apl), the claws' inhibition subtractive or divisive (`apl_inh_divisive`, E92's gain at the
    claws), the boutons' subtractive or divisive (`bouton_inh_divisive`; the saved bouton rates are after it either
    way), claws clipped at 0, no claw dynamics, no external inhibition."""
    bad = []
    if not mp.kc.pn_claw_to_apl:
        bad.append('pn_claw_to_apl=False')
    for k in ('claw_dynamics', 'allow_net_inh_per_claw'):
        if getattr(mp.kc, k):
            bad.append(k)
    if np.asarray(rv.kc.ext_inh).size or np.asarray(rv.pn.bouton_ext_inh).size:
        bad.append('external inhibition')
    if not (mp.pn.preset_wAPLPN and mp.pn.preset_wPNAPL):
        bad.append('no APL<>bouton weights')
    if bad:
        raise NotImplementedError(f'unit potentials are integrated for the family form only, not with {bad}')


def claws_divisive(mp) -> bool:
    """Whether olfsysm divides each claw's drive by 1 plus its APL inhibition (`apl_inh_divisive`, E92's gain at the
    claws) rather than subtracting it."""
    return bool(getattr(mp.kc, 'apl_inh_divisive', False))


def curve_of(mp, site: str = 'claws') -> Optional[Callable]:
    """olfsysm's curve between an APL unit's potential and what a site's synapses deliver (its `apl_curve_<site>`
    switch, 'claws' or 'boutons', on; pyolfsysm's `apl_curve` gives its form), as a function of an array of potentials
    (any shape, elementwise), or None where the switch is off (or the build has no curve). olfsysm's own `apl_curve(mp,
    A)` where the installed build has it (the simulation's values bit for bit), else pyolfsysm's numpy port at mp's
    `apl_curve_*` values (equal to rounding)."""
    if not bool(getattr(mp.kc, f'apl_curve_{site}', False)):
        return None
    try:
        import olfsysm
        own = getattr(olfsysm, 'apl_curve', None)
    except ImportError:
        own = None
    if own is not None:
        def f(A):
            A = np.asarray(A, dtype=float)
            flat = np.ascontiguousarray(A.ravel())
            try:
                out = np.asarray(own(mp, flat), dtype=float)
            except TypeError:
                out = np.array([float(own(mp, float(x))) for x in flat])
            return out.reshape(A.shape)
        return f
    from pyolfsysm.mb_model import apl_curve
    k = mp.kc
    ref, n, ceiling, thr = (float(k.apl_curve_ref), float(k.apl_curve_n), float(k.apl_curve_ceiling),
                            float(k.apl_curve_thr))
    return lambda A: apl_curve(A, ref=ref, n=n, ceiling=ceiling, thr=thr)


class _UnitStep:
    """The fixed pieces of sim_KC_layer's units step for one run (olfsysm.cpp, the `apl_units` branches); `kc_div`
    whether the claws' inhibition is divisive (`claws_divisive`), `claw_curve` the curve at the claws (`curve_of`; None
    for linear APL)."""

    def __init__(self, mp, rv):
        _check_supported(mp, rv)
        self.n = int(mp.kc.n_apl_units)
        if self.n < 2:
            raise ValueError('APL is not split into units')
        self.W = sparse.csr_matrix(np.asarray(rv.kc.wPNKC, dtype=float))
        self.wk = np.asarray(rv.kc.wAPLKC, dtype=float).ravel()
        self.wka = np.asarray(rv.kc.wKCAPL, dtype=float).ravel()
        self.wpa = np.asarray(rv.pn.wPNAPL, dtype=float).ravel()
        self.Ukc = sparse.csr_matrix(rv.kc.wAPLKC_units)
        self.Uka = sparse.csr_matrix(rv.kc.wKCAPL_units)
        self.Upa = sparse.csr_matrix(rv.pn.wPNAPL_units)
        self.C = sparse.csr_matrix(rv.kc.apl_unit_coupling)
        self.csum = self.C @ np.ones(self.n)
        self.k = float(mp.time_dt) / float(mp.kc.apl_taum)
        self.kc_div = claws_divisive(mp)
        self.claw_curve = curve_of(mp, 'claws')


def unit_potentials(mp, rv, boutons: np.ndarray, inh_mean: Optional[np.ndarray] = None,
                    tol: float = MEAN_CHECK_TOL, step: Optional[_UnitStep] = None) -> np.ndarray:
    """The units' potentials (units x steps) of one odor in olfsysm's last simulation, integrated again from its saved
    bouton rates by sim_KC_layer's steps (olfsysm.cpp, the `apl_units` branches).

    `boutons` is the odor's `rv.pn.bouton_sims` (boutons x steps, after APL's inhibition at the bouton, subtractive or
    divisive; NaN before the first simulated step). At each step t from the first with bouton rates, as olfsysm: each
    claw's net drive is wPNKC x boutons(t) minus its scaled APL->claw weight times its shares of the potentials at t - 1
    (each potential through olfsysm's curve first where `apl_curve_claws` is on, `curve_of`; with `apl_inh_divisive`,
    divided by 1 plus that inhibition clipped at 0), clipped at 0; each unit's input is its
    claw->APL shares of the claws' weighted drive plus its bouton->APL shares of the boutons' weighted rates; the
    potentials take a forward Euler step with the input times the number of units and the coupling currents. Before
    that step the potentials are 0 (olfsysm's start).

    With `inh_mean` (olfsysm's inh_sims for the odor: the mean over units), the mean over units must equal it to `tol`
    relative to its largest absolute value (RuntimeError otherwise).
    """
    s = step if step is not None else _UnitStep(mp, rv)
    b = np.asarray(boutons, dtype=float)
    T = b.shape[1]
    ok = ~np.isnan(b).any(axis=0)
    t0 = int(np.argmax(ok))
    if not ok.any() or not ok[t0:].all() or t0 < 1:
        raise RuntimeError('bouton rates missing inside the simulated steps')
    inh = np.zeros((s.n, T))
    for t in range(t0, T):
        prev = inh[:, t - 1]
        delivered = prev if s.claw_curve is None else s.claw_curve(prev)
        if s.kc_div:
            i = s.wk * (s.Ukc @ delivered)
            np.maximum(i, 0.0, out=i)
            claw = (s.W @ b[:, t]) / (1.0 + i)
        else:
            claw = s.W @ b[:, t] - s.wk * (s.Ukc @ delivered)
        np.maximum(claw, 0.0, out=claw)
        drive = s.Uka @ (s.wka * claw) + s.Upa @ (s.wpa * b[:, t])
        d = (-prev + s.n * drive) + s.C @ prev - s.csum * prev
        inh[:, t] = prev + d * s.k
    if inh_mean is not None:
        m = np.asarray(inh_mean, dtype=float).ravel()
        if m.shape[0] != T:
            raise RuntimeError(f'inh_sims has {m.shape[0]} steps, the boutons {T}')
        err = float(np.max(np.abs(inh.mean(axis=0) - m)))
        scale = max(float(np.max(np.abs(m))), 1e-300)
        if err > tol * scale:
            raise RuntimeError(f"the units' potentials integrated again differ from olfsysm's mean by {err:.3g} "
                               f'(largest |inh| {scale:.3g})')
    return inh


def claw_inputs_units(W: np.ndarray, boutons: np.ndarray, inh_units: np.ndarray, wAPLKC: np.ndarray,
                      apl_kc: sparse.spmatrix, divisive: bool = False, curve: Optional[Callable] = None) -> np.ndarray:
    """The claws' net drive with each claw's own APL inhibition (claws x steps): wiring x bouton rate at step t minus
    the claw's scaled APL weight times its APL->claw shares of the units' potentials at step t - 1, clipped at 0. E90's
    `claw_inputs` with `inh_units` (units x steps, the potentials at the steps before) for APL's activity. With
    `divisive` (olfsysm's `apl_inh_divisive`) the drive is divided by 1 plus that inhibition clipped at 0 (E136's
    `claw_inputs_divisive` with each claw's own inhibition); with `curve` (`curve_of`) each unit's potential passes
    through it before the shares are summed."""
    x = np.asarray(W, dtype=float) @ np.asarray(boutons, dtype=float)
    u = np.asarray(inh_units, float)
    if curve is not None:
        u = curve(u)
    i = np.asarray(wAPLKC, dtype=float).ravel()[:, None] * (sparse.csr_matrix(apl_kc) @ u)
    if divisive:
        np.maximum(i, 0.0, out=i)
        x /= 1.0 + i
    else:
        x -= i
    np.maximum(x, 0.0, out=x)
    return x


class UnitsClawReader:
    """E134's claw reader (`read_model_stages`' `claw_reader`) for a model with APL units: the claws read with each
    claw's own inhibition (`claw_inputs_units`; divisive where the run's claws are, `claws_divisive`, and through the
    run's curve at the claws where it has one, `curve_of`). E90's reader
    signature carries only APL's mean activity, so this reader works through `read_model_stages`' run hook:
    `for_run(mp, rv, windows)`, called once per run, returns `f(i, odor, window)`, the reader of E90's signature for
    olfsysm's odor i and that window. Each odor's potentials are integrated once (`unit_potentials`, checked against
    inh_sims), and their means over the windows are kept in a record appended to RECORDS (odor -> {window: units}), so
    that a caller can save them."""
    __name__ = 'claw_inputs_units'

    def __call__(self, W, boutons, inh, wAPLKC):
        raise RuntimeError("the units' claw reader needs the run (read_model_stages' for_run hook)")

    def for_run(self, mp, rv, windows: Mapping[str, np.ndarray]) -> Callable:
        from pyolfsysm.mb_model import get_sim_var
        step = _UnitStep(mp, rv)
        btn = get_sim_var(rv.pn, 'bouton_sims')
        inh_all = get_sim_var(rv.kc, 'inh_sims')
        apl_kc = sparse.csr_matrix(rv.kc.wAPLKC_units)
        rec = dict(windows=list(windows), potentials={})
        RECORDS.append(rec)
        cur: dict = {}

        def odor_reader(i: int, odor: str, window: str) -> Callable:
            if cur.get('i') != i:
                u = unit_potentials(mp, rv, np.asarray(btn[i]), inh_mean=np.asarray(inh_all[i]).ravel(), step=step)
                cur.clear()
                cur.update(i=i, u=u)
                rec['potentials'][odor] = {x: u[:, idx].mean(axis=1) for x, idx in windows.items()}
            u, idx = cur['u'], windows[window]

            def reader(Wm, b, inh, wk):
                return claw_inputs_units(Wm, b, u[:, idx - 1], wk, apl_kc, divisive=step.kc_div,
                                         curve=step.claw_curve)
            return reader
        return odor_reader


def potentials_frame(rec: Mapping, unit_ids: Sequence) -> pd.DataFrame:
    """A record of RECORDS as a table: rows (window, odor), columns the units (`unit_ids`, olfsysm's unit order)."""
    rows, idx = [], []
    for o, by_w in rec['potentials'].items():
        for x, v in by_w.items():
            if len(v) != len(unit_ids):
                raise RuntimeError(f'{len(v)} potentials for {len(unit_ids)} units')
            rows.append(np.asarray(v, dtype=float))
            idx.append((x, o))
    cols = pd.Index([int(u) for u in unit_ids], name='apl_unit')
    return pd.DataFrame(np.vstack(rows), index=pd.MultiIndex.from_tuples(idx, names=['window', 'odor']),
                        columns=cols).sort_index(level='window', sort_remaining=False)
