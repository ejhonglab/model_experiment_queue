#!/usr/bin/env python3
"""E209 amendment a1: step 1's two named rows, read once their inputs exist (no simulation).

E209's lock (experiments/E209_lock.json) names two rows of step 1 as "named, unread" (its `not_readable`, the third and
fourth entries), because their inputs did not exist when it was written: the LNs' synapses onto a glomerulus's ORNs
(LN->ORN) and onto its uniglomerular PNs (LN->PN), per ORN or per PN, against
- (row H) Hong and Wilson 2015's sensitivity to LN activation by glomerulus: the shared directory's
  data/hong_wilson_2015_sensitivity/glomerulus_sensitivity.csv (from Tom's copy of the paper's Supplemental Table 1,
  written by hal on 2026-12-31 about 14:40; README beside it). One table, 16 glomeruli, no halves of flies.
- (row E) E207's fitted sensitivities: results/E207_antennal_lobe_sensitivity/step1_values.csv, rung S's presynaptic
  s_g and rung Q's postsynaptic q_g on E135's 28 glomeruli, fitted at the family's and at the fitted model's
  normalization, with the mean of each half's six fold fits (value_half_a, value_half_b: E135's halves of the PN flies,
  which are E209's).

The definitions are fixed in an amendment lock of its own, experiments/E209_a1_lock.json (`--part lock`; a copy in
results/E209_antennal_lobe_wiring/a1_lock.json), committed and pushed before either row is read: `--part rows` refuses
to run unless it is committed. E209_lock.json is not edited (its sha256 is recorded in E209's results); a1's lock quotes
it, and E209's definitions hold wherever they apply (`lock_contents` says which). In short:
- The quantities are E209's own (`ln_orn_per_orn`, `ln_pn_per_pn` of its step-1 table class_glomeruli.csv, the male
  CNS's sides combined as E209 combines them, each side beside), recomputed from the connectome by E209's functions and
  required equal to the saved table before any test (`identity`).
- The statistic is Spearman ρ by glomerulus; the control deals the quantity's glomerulus labels N_DEALS times (a new
  DEAL_SEED); the expected sign is positive (more LN synapses, more sensitivity) for s_g, q_g and the published values.
- Row E predicts by E209's step-1 rule (|ρ| beyond PREDICT_Q of the deals' |ρ| on both halves, one sign, in both
  datasets), at the fitted model's normalization of record, the family's read and named beside; row H, with no halves,
  one-sided in the expected sign beyond PREDICT_Q of the deals' ρ in both datasets.
- A quantity that predicts qualifies for E209's step 3, which is not built here.

Parts (CLI `--part`):
- lock: writes the amendment lock (refuses an existing one), from `lock_contents`.
- rows: the identity, then both rows with their deals: a1_identity.json, a1_inputs.csv, a1_tests.csv, a1_deals.npz,
  a1_summary.json, a1_provenance.json in results/E209_antennal_lobe_wiring/.

Usage (from the repository root, as a module):
    ./venv/bin/python -u -m experiments.E209_a1_sensitivity_rows --part lock
    OMP_NUM_THREADS=2 OMP_THREAD_LIMIT=2 nice -n 10 ./venv/bin/python -u -m experiments.E209_a1_sensitivity_rows \\
        --part rows
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E209_antennal_lobe_wiring as W
from kcq import harness as H

EXPERIMENT = W.EXPERIMENT
AMENDMENT = 'a1'
SCRIPT = 'experiments/E209_a1_sensitivity_rows.py'
LOCK_PATH = H.HERE / 'experiments' / 'E209_a1_lock.json'
E207 = 'E207_antennal_lobe_sensitivity'
E207_LOCK = H.HERE / 'experiments' / 'E207_lock.json'

PUBLISHED_REL = 'data/hong_wilson_2015_sensitivity/glomerulus_sensitivity.csv'
PUBLISHED_README_REL = 'data/hong_wilson_2015_sensitivity/README.md'
E207_VALUES_REL = f'results/{E207}/step1_values.csv'
WIRING_REL = f'results/{EXPERIMENT}/class_glomeruli.csv'

N_DEALS = W.N_DEALS           # 1000, E209's
PREDICT_Q = W.PREDICT_Q       # 0.95, E209's
DEAL_SEED = 20911             # a1's own (E209's is 20900)
EXPECTED_SIGN = 1             # more LN synapses, more sensitivity: positive for s_g, q_g and the published values
ID_TOL = 1e-9                 # the identity's tolerance, relative to max(1, |value|)

QUANTITIES: Tuple[str, ...] = ('ln_orn_per_orn', 'ln_pn_per_pn')
# the rung at the quantity's own site (row E's primary pairing) and the other site (beside)
SITE = {'ln_orn_per_orn': 'S', 'ln_pn_per_pn': 'Q'}
CROSS = {'ln_orn_per_orn': 'Q', 'ln_pn_per_pn': 'S'}
WHICH = {'S': 's', 'Q': 'q'}
NORMS: Tuple[str, ...] = ('fitted', 'family')
NORM_OF_RECORD = 'fitted'
E207_HALF_COLUMNS = {'half_a': 'value_half_a', 'half_b': 'value_half_b'}
# row H's glomerulus sets: every glomerulus of the published table the dataset holds whole (primary), and those among
# E207's 28 (beside)
H_SETS: Tuple[str, ...] = ('published', 'recorded28')
# tags of the deals (with the dataset's index in W.DATASETS first): row H (d, 1, quantity index, set index), row E
# (d, 2, quantity index), shared by both halves, both normalizations, both pairings and the fit to all flies
ROW_INDEX = {'H': 1, 'E': 2}


# ---------------------------------------------------------------------------
# paths and inputs

def out_dir() -> Path:
    """<shared>/results/E209_antennal_lobe_wiring/ (created)."""
    return W.out_dir()


def published_path() -> Path:
    return H.shared_dir() / PUBLISHED_REL


def e207_values_path() -> Path:
    return H.shared_dir() / E207_VALUES_REL


def wiring_path() -> Path:
    return H.shared_dir() / WIRING_REL


def load_published(path: Optional[Path] = None) -> pd.Series:
    """The published sensitivity to LN activation by glomerulus (the table's names; 'VA7' stays 'VA7'): one finite,
    non-negative value per glomerulus, or an error."""
    t = pd.read_csv(published_path() if path is None else Path(path))
    for c in ('glomerulus', 'sensitivity'):
        if c not in t.columns:
            raise RuntimeError(f'the published table has no column {c!r}')
    if t.glomerulus.duplicated().any():
        raise RuntimeError(f'the published table repeats {sorted(t.glomerulus[t.glomerulus.duplicated()])}')
    s = pd.Series(t.sensitivity.to_numpy(dtype=float), index=pd.Index(t.glomerulus.astype(str), name='glomerulus'),
                  name='published')
    if not (np.isfinite(s) & (s >= 0)).all():
        raise RuntimeError('the published table holds a value that is not finite and non-negative')
    return s


def load_e207(path: Optional[Path] = None) -> pd.DataFrame:
    """E207's step1_values.csv (norm, rung, which, glomerulus, value, value_half_a, value_half_b, ...)."""
    t = pd.read_csv(e207_values_path() if path is None else Path(path))
    need = {'norm', 'rung', 'which', 'glomerulus', 'value', *E207_HALF_COLUMNS.values()}
    if not need <= set(t.columns):
        raise RuntimeError(f'E207\'s values lack {sorted(need - set(t.columns))}')
    t['glomerulus'] = t.glomerulus.astype(str)
    return t


def e207_series(V: pd.DataFrame, norm: str, rung: str, column: str) -> pd.Series:
    """One rung's values by glomerulus at one normalization: `column` is 'value' (the fit to all seven PN flies) or
    one half's ('value_half_a', 'value_half_b')."""
    x = V[(V.norm == norm) & (V.rung == rung)]
    if x.glomerulus.duplicated().any():
        raise RuntimeError(f'E207\'s values repeat a glomerulus at {norm} {rung}')
    return x.set_index('glomerulus')[column].astype(float)


def load_wiring(path: Optional[Path] = None) -> pd.DataFrame:
    """E209's step-1 table (class_glomeruli.csv): one row per dataset, variant (combined, AL(R), AL(L)) and
    glomerulus."""
    t = pd.read_csv(wiring_path() if path is None else Path(path))
    for c in ('glomerulus', 'dataset', 'variant'):
        t[c] = t[c].astype(str)
    return t


def wiring_table(wiring: pd.DataFrame, dataset: str, variant: str) -> pd.DataFrame:
    """One dataset's and variant's table, by glomerulus."""
    return wiring[(wiring.dataset == dataset) & (wiring.variant == variant)].set_index('glomerulus')


def variants_of(wiring: pd.DataFrame, dataset: str) -> List[str]:
    """'combined' first, then the dataset's sides when it has more than one (E209's variants)."""
    v = [x for x in dict.fromkeys(wiring[wiring.dataset == dataset].variant) if x != 'combined']
    return ['combined'] + (sorted(v) if len(v) > 1 else [])


# ---------------------------------------------------------------------------
# the identity: E209's step-1 table again, from the connectome, by E209's own functions

NUMERIC = ('n_orn', 'n_upn', 'orn_pn_syn', 'orn_pn_per_pn', 'orn_pn_per_orn', 'orn_pn_per_pair', 'ln_orn_per_orn',
           'ln_pn_per_pn', 'orn_ln_per_orn', 'pn_ln_per_pn')


def identity(saved: pd.DataFrame, built: Optional[Mapping[str, dict]] = None, tol: float = ID_TOL,
             model_gl: Optional[Mapping[str, List[str]]] = None, min_matched: int = W.STOP_MIN_MATCHED,
             check: bool = True) -> dict:
    """E209's step-1 table recomputed from the connectome files (their sha256 checked against their manifests by
    `W.build`) with E209's own `part_inventory`, `whole_sets` and `dataset_tables`, against the saved table: the
    largest difference per dataset, variant and column (relative to max(1, |value|)), and whether the NaNs agree.
    `built`, `model_gl`, `min_matched` and `check` (the files' records) are for planted connectomes in the tests."""
    built = {d: W.build(d) for d in W.DATASETS} if built is None else built
    inv = W.part_inventory(built, write=False, model_gl=model_gl, min_matched=min_matched)
    whole = W.whole_sets(inv['glomeruli'])
    out: Dict[str, dict] = {}
    ok = True
    for d in inv['summary']['stop_rule']['datasets_kept']:
        T = W.dataset_tables(built[d], whole=whole.get(d, {}))
        tabs = [('combined', T['combined']['table'])] + [(f'AL({s})', v['table']) for s, v in T['per_side'].items()]
        for vname, t in tabs:
            sv = wiring_table(saved, d, vname)
            rec = dict(n_saved=int(len(sv)), n_recomputed=int(len(t)), same_glomeruli=set(sv.index) == set(t.index))
            for c in NUMERIC:
                a = t[c].reindex(sv.index).to_numpy(dtype=float)
                b = sv[c].to_numpy(dtype=float)
                nan_same = bool(np.array_equal(np.isnan(a), np.isnan(b)))
                m = np.isfinite(a) & np.isfinite(b)
                diff = float(np.max(np.abs(a[m] - b[m]) / np.maximum(1.0, np.abs(b[m])))) if m.any() else 0.0
                rec[c] = dict(max_rel_diff=diff, nan_same=nan_same)
                ok &= nan_same and diff <= tol
            ok &= rec['same_glomeruli']
            out[f'{d}|{vname}'] = rec
    kept = inv['summary']['stop_rule']['datasets_kept']
    return dict(passes=bool(ok), tol=tol, tables=out,
                datasets={d: W.check_files(d) for d in kept} if check else {})


# ---------------------------------------------------------------------------
# the tests

def finite_glomeruli(q: pd.Series, ys: Mapping[str, pd.Series], base: Sequence[str]) -> List[str]:
    """The glomeruli of `base`, in its order, with a finite value in the quantity and in every reading."""
    return [g for g in base if np.isfinite(q.get(g, np.nan)) and all(np.isfinite(y.get(g, np.nan)) for y in ys.values())]


def rho_test(q: pd.Series, ys: Mapping[str, pd.Series], base: Sequence[str], tag: Sequence[int],
             one_sided: bool = False, sign: int = EXPECTED_SIGN, n_deals: int = N_DEALS, seed: int = DEAL_SEED,
             q_level: float = PREDICT_Q) -> Tuple[List[dict], List[str]]:
    """Spearman ρ of a wiring quantity with each reading of a measured one (`ys`, e.g. one per half) over the glomeruli
    of `base` finite in all of them, against the quantity's glomerulus labels dealt `n_deals` times (the same deals for
    every reading).

    Two-sided (row E, E209's step-1 rule): a reading passes when |ρ| is above the `q_level` quantile of the deals' |ρ|;
    the row 'both' predicts when every reading passes with one sign (`W.both_halves`, with the deals' own rate of doing
    so). One-sided (row H): a reading passes when sign x ρ is above the `q_level` quantile of sign x the deals' ρ; the
    two-sided place is given beside ('two_sided_passes'). Returns (one row per reading and the row 'both', the
    glomeruli); each reading's row holds its deals under 'deals'."""
    gl = finite_glomeruli(q, ys, base)
    n = len(gl)
    rows: List[dict] = []
    if n < 3:
        for h in ys:
            rows.append(dict(half=h, n=n, stat=np.nan, threshold=np.nan, passes=False, share_as_extreme=np.nan,
                             n_deals=0, deals=None))
        rows.append(dict(half='both', n=n, stat=np.nan, passes=False, predicts=False, deals_rate_both=np.nan))
        return rows, gl
    perms = W.deal_perms(n, n_deals, tag, seed)
    x = q.reindex(gl).to_numpy(dtype=float)
    for h, y in ys.items():
        rho, d = W.spearman_deals(x, y.reindex(gl).to_numpy(dtype=float), perms)
        if one_sided:
            p = W.place(sign * rho, sign * d, q_level, two_sided=False)
            two = W.place(rho, d, q_level, two_sided=True)
            rows.append(dict(half=h, n=n, stat=float(rho), threshold=float(sign * p['threshold']),
                             passes=bool(p['passes']), share_as_extreme=p['share_as_extreme'], n_deals=p['n_deals'],
                             two_sided_threshold=two['threshold'], two_sided_passes=bool(two['passes']),
                             two_sided_share_as_extreme=two['share_as_extreme'], deals=d))
        else:
            rows.append(dict(half=h, n=n, **W.place(rho, d, q_level, two_sided=True), deals=d))
    if one_sided:
        ok = all(r['passes'] for r in rows)
        rate = np.nan
        D = [r['deals'] for r in rows if isinstance(r['deals'], np.ndarray)]
        if len(D) == len(rows):
            A = sign * np.array(D, dtype=float)
            thr = sign * np.array([r['threshold'] for r in rows], dtype=float)
            rate = float((A > thr[:, None]).all(axis=0).mean())
        rows.append(dict(half='both', n=n, stat=float(np.mean([r['stat'] for r in rows])), passes=bool(ok),
                         predicts=bool(ok), deals_rate_both=rate))
    else:
        rows.append(W.both_halves(rows, n))
    return rows, gl


def _sign_word(stat: float) -> str:
    if not np.isfinite(stat) or stat == 0:
        return 'none'
    return 'as expected' if np.sign(stat) == EXPECTED_SIGN else 'against the expected sign'


def read_rows(wiring: pd.DataFrame, published: pd.Series, e207: pd.DataFrame, recorded28: Sequence[str],
              datasets: Sequence[str] = tuple(W.DATASETS), n_deals: int = N_DEALS, seed: int = DEAL_SEED) -> dict:
    """Both rows on every dataset and variant: dict(tests (one row per test, variant, reading and half), deals
    ({key: the deals}), inputs (the values read, by dataset, variant and glomerulus), verdicts (per primary test,
    across the datasets), summary (the rows, the quantities that qualify for step 3, the leads, whether E209 is
    complete))."""
    rows, deals, inputs = [], {}, []
    rec28 = list(recorded28)
    all_ds = list(W.DATASETS)
    for d in datasets:
        di = all_ds.index(d)
        for vname in variants_of(wiring, d):
            tab = wiring_table(wiring, d, vname)
            base_h = {'published': [g for g in published.index if g in tab.index],
                      'recorded28': [g for g in published.index if g in tab.index and g in rec28]}
            base_e = [g for g in rec28 if g in tab.index]
            # row H: the published table, no halves, one-sided
            for qi, qn in enumerate(QUANTITIES):
                for si, sname in enumerate(H_SETS):
                    res, gl = rho_test(tab[qn], {'published': published}, base_h[sname], (di, ROW_INDEX['H'], qi, si),
                                       one_sided=True, n_deals=n_deals, seed=seed)
                    tid = f'H_{qn}' + ('' if sname == 'published' else f'_{sname}')
                    role = 'primary' if (sname == 'published' and vname == 'combined') else 'beside'
                    for x in res:
                        deals[f'{d}|{vname}|{tid}|{x["half"]}'] = x.pop('deals', None)
                        rows.append(dict(row='H', dataset=d, variant=vname, test=tid, quantity=qn,
                                         against='Hong and Wilson 2015, sensitivity to LN activation', rung='',
                                         norm='', reading='published', glomerulus_set=sname, sided='one (positive)',
                                         role=role, glomeruli=';'.join(gl), **x))
            # row E: E207's fitted values, both halves, two-sided
            for qi, qn in enumerate(QUANTITIES):
                for pairing, rung in (('site', SITE[qn]), ('cross', CROSS[qn])):
                    for norm in NORMS:
                        tid = f'E_{qn}_{rung}'
                        for reading in ('halves', 'all flies'):
                            if reading == 'halves':
                                ys = {h: e207_series(e207, norm, rung, c) for h, c in E207_HALF_COLUMNS.items()}
                            else:
                                ys = {'all': e207_series(e207, norm, rung, 'value')}
                            res, gl = rho_test(tab[qn], ys, base_e, (di, ROW_INDEX['E'], qi), one_sided=False,
                                               n_deals=n_deals, seed=seed)
                            role = 'primary' if (pairing == 'site' and norm == NORM_OF_RECORD and vname == 'combined'
                                                 and reading == 'halves') else 'beside'
                            for x in res:
                                key = f'{d}|{vname}|{tid}|{norm}|{reading}|{x["half"]}'
                                deals[key] = x.pop('deals', None)
                                rows.append(dict(row='E', dataset=d, variant=vname, test=tid, quantity=qn,
                                                 against=f"E207's rung {rung} ({WHICH[rung]}_g)", rung=rung, norm=norm,
                                                 reading=reading, glomerulus_set='recorded28', sided='two',
                                                 pairing=pairing, role=role, glomeruli=';'.join(gl), **x))
            # the values read, for checking
            gset = sorted(set(base_h['published']) | set(base_e))
            for g in gset:
                r = dict(dataset=d, variant=vname, glomerulus=g, ln_orn_per_orn=float(tab.loc[g, 'ln_orn_per_orn']),
                         ln_pn_per_pn=float(tab.loc[g, 'ln_pn_per_pn']), published=float(published.get(g, np.nan)),
                         in_recorded28=g in rec28)
                for norm in NORMS:
                    for rung in ('S', 'Q'):
                        for c in ('value', *E207_HALF_COLUMNS.values()):
                            r[f'{WHICH[rung]}_{norm}_{c}'] = float(e207_series(e207, norm, rung, c).get(g, np.nan))
                inputs.append(r)
    tests = pd.DataFrame(rows)
    verdicts, summary = verdicts_of(tests, datasets)
    return dict(tests=tests, deals=deals, inputs=pd.DataFrame(inputs), verdicts=verdicts, summary=summary)


def _dataset_read(both: pd.DataFrame, test: str, **match) -> Dict[str, dict]:
    sub = both[both.test == test]
    for k, v in match.items():
        sub = sub[sub[k] == v]
    return {r.dataset: dict(predicts=bool(r.predicts), stat=float(r.stat),
                            deals_rate_both=float(r.deals_rate_both)) for r in sub.itertuples()}


def _across(per: Mapping[str, dict], datasets: Sequence[str]) -> bool:
    """Predicts in every dataset, with one sign."""
    return (len(per) == len(datasets) and all(v['predicts'] for v in per.values())
            and len({np.sign(v['stat']) for v in per.values()}) == 1)


def verdicts_of(tests: pd.DataFrame, datasets: Sequence[str]) -> Tuple[List[dict], dict]:
    """The primary tests' verdicts across the datasets (the male CNS's sides combined) and the summary: row H's test
    predicts when it passes in every dataset (one-sided, so with the expected sign); row E's predicts at a normalization
    when it passes both halves in every dataset with one sign; it predicts when it does so at the normalization of
    record, a pass at the other only is a lead. Passes in one dataset only are leads too."""
    both = tests[(tests.half == 'both') & (tests.variant == 'combined')]
    verdicts, leads = [], []
    for qn in QUANTITIES:
        tid = f'H_{qn}'
        per = _dataset_read(both, tid, glomerulus_set='published')
        ok = _across(per, datasets)
        verdicts.append(dict(row='H', test=tid, quantity=qn, against='Hong and Wilson 2015', per_dataset=per,
                             predicts=bool(ok), sign=_sign_word(np.mean([v['stat'] for v in per.values()]))
                             if per else 'none'))
        if not ok and any(v['predicts'] for v in per.values()):
            leads.append(f'{tid}: passes in {", ".join(k for k, v in per.items() if v["predicts"])} only')
        for sname in H_SETS[1:]:
            pb = _dataset_read(both, f'{tid}_{sname}', glomerulus_set=sname)
            if _across(pb, datasets):
                leads.append(f'{tid}_{sname} (beside): passes in every dataset')
    for qn in QUANTITIES:
        rung = SITE[qn]
        tid = f'E_{qn}_{rung}'
        at = {}
        for norm in NORMS:
            per = _dataset_read(both, tid, norm=norm, reading='halves')
            at[norm] = dict(per_dataset=per, predicts=bool(_across(per, datasets)))
        rec = at[NORM_OF_RECORD]
        other = [n for n in NORMS if n != NORM_OF_RECORD]
        stat = np.mean([v['stat'] for v in rec['per_dataset'].values()]) if rec['per_dataset'] else np.nan
        verdicts.append(dict(row='E', test=tid, quantity=qn, against=f"E207's rung {rung} ({WHICH[rung]}_g)",
                             norm_of_record=NORM_OF_RECORD, at=at, predicts=bool(rec['predicts']),
                             at_both_norms=bool(all(at[n]['predicts'] for n in NORMS)),
                             sign=_sign_word(stat) if rec['predicts'] else 'none'))
        for n in other:
            if at[n]['predicts'] and not rec['predicts']:
                leads.append(f'{tid}: predicts at the {n} normalization only (a lead; it does not qualify)')
        for n in NORMS:
            per = at[n]['per_dataset']
            if not at[n]['predicts'] and any(v['predicts'] for v in per.values()):
                leads.append(f'{tid} ({n}): passes both halves in {", ".join(k for k, v in per.items() if v["predicts"])}'
                             ' only')
    # the crossed pairings and the fit to all flies, beside: named where they pass in every dataset
    side = both[(both.row == 'E') & ((both.pairing == 'cross') | (both.reading == 'all flies'))]
    for (tid, norm, reading), x in side.groupby(['test', 'norm', 'reading']):
        per = {r.dataset: dict(predicts=bool(r.predicts), stat=float(r.stat)) for r in x.itertuples()}
        if _across(per, datasets):
            leads.append(f'{tid} ({norm}, {reading}; beside): passes in every dataset')
    qualifies = [v['quantity'] for v in verdicts if v['predicts']]
    rows = {r: dict(tests=[v['test'] for v in verdicts if v['row'] == r],
                    predicts=bool(any(v['predicts'] for v in verdicts if v['row'] == r))) for r in ('H', 'E')}
    complete = not qualifies
    summary = dict(
        rows=rows, qualifies_for_step3=sorted(set(qualifies)), leads=leads,
        letter=dict(letter='d', rule="E209's lock: from step 1's primary tests (T1 orn_pn_per_pn, T2 pre, T2 post), "
                                     'not changed by these rows'),
        step3=('no rung: no quantity predicts in step 1, so the entry\'s step 3 has nothing to build from'
               if complete else f'{", ".join(sorted(set(qualifies)))} predicts in step 1 and is the quantity that '
                                'qualifies for step 3, which needs its own planning; no rung is built here'),
        complete=bool(complete),
        outcome=('(d): E209 is complete' if complete else
                 "(d) by E209's lock's primary tests; the experiment stays open on step 3 (the entry's (c), (b) or (a) "
                 'if a rung is read)'))
    return verdicts, summary


# ---------------------------------------------------------------------------
# the lock

def recorded28() -> List[str]:
    """E135's 28 recorded glomeruli, as E209's lock lists them (E207's are the same)."""
    return list(json.loads(W.LOCK_PATH.read_text())['names']['model']['recorded28'])


def glomerulus_sets(wiring: pd.DataFrame, published: pd.Series, e207: pd.DataFrame, rec28: Sequence[str]) -> dict:
    """Which glomeruli each test reads, per dataset and variant, from the names and the finite values alone (no value
    is read against another): row H's two sets and row E's."""
    out = {}
    for d in W.DATASETS:
        for vname in variants_of(wiring, d):
            tab = wiring_table(wiring, d, vname)
            fin = lambda base: [g for g in base if all(np.isfinite(tab[q].get(g, np.nan)) for q in QUANTITIES)]
            s = e207_series(e207, NORM_OF_RECORD, 'S', 'value')
            out[f'{d}|{vname}'] = dict(
                H_published=fin([g for g in published.index if g in tab.index]),
                H_recorded28=fin([g for g in published.index if g in tab.index and g in rec28]),
                E=fin([g for g in rec28 if g in tab.index and np.isfinite(s.get(g, np.nan))]))
    return out


def approx_threshold(n: int, q: float = PREDICT_Q) -> float:
    """About where the one-sided q quantile of a dealt Spearman ρ lies over n glomeruli (z_q / sqrt(n - 1))."""
    from scipy import stats
    return float(stats.norm.ppf(q) / np.sqrt(max(n - 1, 1)))


def lock_contents() -> dict:
    """The amendment's definitions, fixed before either row is read."""
    e209 = json.loads(W.LOCK_PATH.read_text())
    for k in ('MIN_PAIR_SYN', 'MIN_LOBE_SYN', 'COMPLETE_SHARE', 'N_DEALS', 'PREDICT_Q'):
        if e209['parameters'][k] != getattr(W, k):
            raise RuntimeError(f'E209\'s module has {k} = {getattr(W, k)}, its lock {e209["parameters"][k]}')
    wiring, pub, e207 = load_wiring(), load_published(), load_e207()
    rec28 = recorded28()
    sets = glomerulus_sets(wiring, pub, e207, rec28)
    n_h = {d: len(sets[f'{d}|combined']['H_published']) for d in W.DATASETS}
    n_h28 = {d: len(sets[f'{d}|combined']['H_recorded28']) for d in W.DATASETS}
    n_e = {d: len(sets[f'{d}|combined']['E']) for d in W.DATASETS}
    one_cell = pd.read_csv(published_path())
    one_cell = one_cell[one_cell.glomerulus.isin(sets['malecns|combined']['H_published'])]
    n_one = int((one_cell.n == 1).sum()) if 'n' in one_cell.columns else None
    th = {d: round(approx_threshold(n_h[d]), 2) for d in W.DATASETS}
    th28 = {d: round(approx_threshold(n_h28[d]), 2) for d in W.DATASETS}
    sh = lambda rel: W._sha(H.shared_dir() / rel)
    return dict(
        experiment=EXPERIMENT, amendment=AMENDMENT, status='final', written=W._now(), host=W._host(), script=SCRIPT,
        canonical_name=W.CANONICAL_NAME,
        brief="viki's brief to an Opus code subagent, 2026-12-31 about 16:45: step 1's two named, unread rows of E209's "
              "lock (its `not_readable`, the third and fourth entries), now that both inputs exist",
        e209_lock=dict(file='experiments/E209_lock.json', sha256=W._sha(W.LOCK_PATH),
                       why_a_file_of_its_own="E209_lock.json is not edited: its sha256 is recorded in E209's results "
                                             '(provenance.json), and its definitions hold here wherever they apply'),
        commits=H.code_commits(),
        inputs=dict(
            wiring=dict(file=WIRING_REL, sha256=sh(WIRING_REL),
                        what="E209's step-1 table (its run at ca0749f): ln_orn_per_orn and ln_pn_per_pn by glomerulus, "
                             'per dataset and variant (combined, each side)',
                        identity=f"recomputed from the connectome files (each file's sha256 checked against its "
                                 f"manifest) by E209's own build, part_inventory, whole_sets and dataset_tables, and "
                                 f'required equal to the saved table (to {ID_TOL} relative, the NaNs in the same '
                                 'places) before any test'),
            published=dict(file=PUBLISHED_REL, sha256=sh(PUBLISHED_REL), readme_sha256=sh(PUBLISHED_README_REL),
                           what='Hong and Wilson 2015, Supplemental Table 1, the sheet "sensitivity to LN activation": '
                                'the mean over a glomerulus\'s cells, each normalized to the most sensitive cell (no '
                                'unit: a fraction of the most sensitive cell); 16 glomeruli; one table, no halves',
                           names="matched by the model's names, exactly: VA7 is kept under the paper's name and "
                                 "matches neither VA7l nor VA7m (the README's and E207's rule); no other is renamed",
                           n_one_cell=n_one),
            e207=dict(file=E207_VALUES_REL, sha256=sh(E207_VALUES_REL), e207_lock=dict(
                file='experiments/E207_lock.json', sha256=W._sha(E207_LOCK)),
                what="E207's step1_values.csv: rung S's s_g (presynaptic: PN g's drive times pn_inhsc / (pn_inhadd + "
                     's_g L); the model has 1; no unit; 0 to 4) and rung Q\'s q_g (postsynaptic: q_g L subtracted from '
                     "PN g's rate; the model has 0; Hz per unit of L; 0 to 0.05), at the family's and the fitted "
                     "model's normalization; 'value' the fit to all seven PN flies, value_half_a and value_half_b the "
                     "mean of each half's six fold fits (E135's halves: 3 and 4 PN flies, all 9 ORN flies)",
                status="E207 is completed with outcome (d), no rung kept; its fitted values are read here as measured "
                       'quantities, as E209\'s lock named them')),
        definitions=dict(
            quantity="E209's (its lock's quantities.ln_orn_ln_pn): every LN's synapses onto the glomerulus's ORNs "
                     "(ln_orn_per_orn) or uniglomerular PNs (ln_pn_per_pn), per ORN or per uPN; a connection counts with "
                     f'{W.MIN_PAIR_SYN} or more synapses in the lobe and a neuron with {W.MIN_LOBE_SYN} or more there; '
                     "a glomerulus a lobe does not hold whole is NaN there (E209's held-whole rule); the hemibrain's "
                     "AL(R); the male CNS's AL(R) and AL(L) combined as the mean over the sides that hold the "
                     'glomerulus whole, each side beside',
            statistic='Spearman ρ (ties at their mean rank) over the glomeruli of the test\'s set with a finite value in '
                      'the quantity and in every reading of the measured one',
            control=f"E209's: the quantity's glomerulus labels dealt {N_DEALS} times over those glomeruli, one "
                    f'permutation per deal, from np.random.default_rng([{DEAL_SEED}, *tag]) (a1\'s own DEAL_SEED; '
                    "E209's 20900 is not reused); tags (the dataset's index in E209's DATASETS: hemibrain 0, malecns "
                    '1): row H (dataset, 1, the quantity\'s index in QUANTITIES, the set\'s index in H_SETS), row E '
                    '(dataset, 2, the quantity\'s index); the same deals on both halves, both normalizations, both '
                    'pairings, the fit to all flies and every side variant',
            expected_sign='positive in every test: more LN synapses per ORN, a larger s_g (more of the lateral signal '
                          "in the divisor of PN g's drive, i.e. more presynaptic inhibition); more LN synapses per "
                          'PN, a larger q_g (more of the lateral signal subtracted from the PN\'s rate, i.e. more '
                          'postsynaptic inhibition); and more of either, a higher published sensitivity to LN '
                          'activation (0 none)'),
        rows=dict(
            H=dict(
                tests=[f'H_{q}' for q in QUANTITIES], against='the published sensitivity to LN activation',
                glomeruli="every glomerulus of the published table the dataset's table holds whole (by exact name; VA7 "
                          'none), the male CNS\'s sides combined',
                predicts=f'in a dataset: ρ above the {PREDICT_Q} quantile of the deals\' ρ (one-sided, in the expected '
                         'sign: no halves, one table); a test predicts when it does so in both datasets; the row '
                         'predicts when either test does. A ρ beyond the deals in the other sign is reported beside '
                         "(two_sided_passes) and predicts nothing",
                beside="the same on the published glomeruli among E207's 28 (the 10 of the README; a dataset holds "
                       'fewer whole); each side of the male CNS alone',
                departure_from_brief="the brief speaks of 10 glomeruli (the published table's among E207's 28). E209's "
                                     "own definition deals the labels over the glomeruli the measured quantity was "
                                     'recorded in and the dataset holds whole; for the published table that is all of '
                                     "its glomeruli the wiring names, not only E207's 28, so those are primary and the "
                                     "10 are beside (no recording of E135's enters this row)",
                can_say=(f'The test reads {n_h["hemibrain"]} glomeruli in the hemibrain and {n_h["malecns"]} in the '
                         f"male CNS ({n_h28['hemibrain']} and {n_h28['malecns']} beside, among E207's 28). A pass "
                         f'needs ρ above about {th["hemibrain"]} and {th["malecns"]} (about {th28["hemibrain"]} and '
                         f'{th28["malecns"]} beside; z_0.95 / sqrt(n - 1), the deals give the exact values) in each '
                         'dataset. A pass would say that the LN synapse count orders these glomeruli as the published '
                         'sensitivity does, in a female and a male fly, beyond its dealt labels: against Hong and '
                         "Wilson's own finding that the density of LN release sites did not (R² 0.02). It would not "
                         "say that the count sets the sensitivity, nor at which site, since both quantities are read "
                         'against one published value per glomerulus. A miss says only that no strong monotone '
                         f'relation is there: a true ρ near 0.3 would seldom pass in both datasets, and {n_one} of the '
                         f"{n_h['malecns']} published values rest on one cell each, which lowers any ρ further.")),
            E=dict(
                tests=[f'E_{q}_{SITE[q]}' for q in QUANTITIES],
                pairing='by site: ln_orn_per_orn against rung S\'s s_g (the ORN terminals, presynaptic); ln_pn_per_pn '
                        "against rung Q's q_g (the PN dendrites, postsynaptic); the crossed pairings (ln_orn_per_orn "
                        'against q_g, ln_pn_per_pn against s_g) beside',
                glomeruli="E207's 28 that the dataset's table holds whole, the male CNS's sides combined",
                readings='value_half_a and value_half_b (each half\'s six fold fits, their mean); the fit to all seven '
                         "PN flies ('value') beside, one reading",
                predicts=f"E209's step-1 rule: in a dataset, |ρ| above the {PREDICT_Q} quantile of the deals' |ρ| on "
                         'both halves, with one sign; at a normalization, when so in both datasets with one sign. The '
                         'sign is named with it (as expected, or against the expected sign); a pass against the '
                         "expected sign still predicts under E209's two-sided rule, and is named so",
                norm_of_record=NORM_OF_RECORD,
                why_of_record="the fitted model's normalization (pn_inhadd 1017.3, pn_inhsc 598.9) is the queue's base "
                              "and is first in E207's own precedence (its lock's choices, 'step 2 rung': one at the "
                              "fitted model's normalization first); the family's (pn_inhadd 31.4, pn_inhsc 368.7) is "
                              'read as well, and named',
                pass_at_one_only="a test predicts when it predicts at the normalization of record. A pass at the "
                                 "family's normalization only is reported as 'predicts at the family normalization "
                                 "only': a lead, which does not qualify the quantity for step 3. A pass at both is "
                                 'named as such; a pass in one dataset only is a lead',
                beside='the crossed pairings, the fit to all flies, each side of the male CNS, the deals\' own rate of '
                       'passing both halves with one sign'),
            multiplicity='four primary tests (two per row). Under the deals, one test passes in both datasets with '
                         'probability about 0.05 x 0.05 for row H and about (the deals\' both-halves rate, 0.014 to '
                         "0.031 in E209's T1)² for row E; the four together about 0.01"),
        glomeruli=sets,
        letter="E209's lock gives the letter from step 1's primary tests (T1 orn_pn_per_pn, T2 pre, T2 post): (d), and "
               'these rows do not change it. They are step 1\'s named comparisons, and the entry\'s step 3 builds a '
               'rung only from a quantity that predicts in step 1',
        step3='if no test of either row predicts, step 3 has no rung and E209 is complete at (d). If one predicts, no '
              'rung is built here: its quantity is reported as the one that qualifies for step 3, which then needs '
              'its own planning, and E209 stays open',
        parameters=dict(MIN_PAIR_SYN=W.MIN_PAIR_SYN, MIN_LOBE_SYN=W.MIN_LOBE_SYN, COMPLETE_SHARE=W.COMPLETE_SHARE,
                        N_DEALS=N_DEALS, PREDICT_Q=PREDICT_Q, DEAL_SEED=DEAL_SEED, EXPECTED_SIGN=EXPECTED_SIGN,
                        NORM_OF_RECORD=NORM_OF_RECORD, ID_TOL=ID_TOL),
        concentrations='every value is at megamat\'s 10^-3 (E207\'s dendrites and terminals) or from the paper\'s own '
                       'stimuli (the published table); none involves paa, euc or -aPine',
        simulation=False,
    )


def write_lock(path: Path = LOCK_PATH, copy: bool = True) -> dict:
    """Writes the amendment lock (refuses an existing one) and its copy in the results folder (the same bytes)."""
    path = Path(path)
    if path.exists():
        raise RuntimeError(f'{path} exists: the lock is never rewritten')
    lock = lock_contents()
    text = json.dumps(lock, indent=1, ensure_ascii=False, default=str) + '\n'
    path.write_text(text)
    if copy:
        (out_dir() / 'a1_lock.json').write_text(text)
    return lock


def require_lock(path: Path = LOCK_PATH) -> dict:
    """The committed amendment lock, or an error: neither row is read before it."""
    path = Path(path)
    if not path.exists() or not W._E135()._committed(path):
        raise RuntimeError(f'{path} is missing or not committed: run --part lock and commit it first')
    lock = json.loads(path.read_text())
    if lock.get('status') != 'final':
        raise RuntimeError('the lock is not final')
    if lock['e209_lock']['sha256'] != W._sha(W.LOCK_PATH):
        raise RuntimeError("E209's lock differs from the one a1's lock quotes")
    for k, v in lock['inputs'].items():
        if v['sha256'] != W._sha(H.shared_dir() / v['file']):
            raise RuntimeError(f'{v["file"]} ({k}) differs from the one the lock records')
    return lock


def check_sets(tests: pd.DataFrame, sets: Mapping[str, Mapping[str, List[str]]]) -> None:
    """Every primary test reads exactly the lock's glomeruli (raises otherwise)."""
    for r in tests[tests.role == 'primary'].itertuples():
        want = sets[f'{r.dataset}|{r.variant}']['H_published' if r.row == 'H' else 'E']
        got = [g for g in str(r.glomeruli).split(';') if g]
        if got != list(want):
            raise RuntimeError(f'{r.dataset} {r.test} {r.half}: reads {got}, the lock {list(want)}')


# ---------------------------------------------------------------------------
# the part

def part_rows() -> dict:
    """The identity, then both rows with their deals, written to the results folder."""
    t0 = time.time()
    lock = require_lock()
    saved = load_wiring()
    ident = identity(saved)
    o = out_dir()
    W._write_json(o / 'a1_identity.json', ident)
    if not ident['passes']:
        raise RuntimeError('the identity failed: E209\'s step-1 table does not come out of the connectome again')
    pub, e207 = load_published(), load_e207()
    res = read_rows(saved, pub, e207, recorded28())
    sets = glomerulus_sets(saved, pub, e207, recorded28())
    if sets != lock['glomeruli']:
        raise RuntimeError('the glomeruli read differ from the lock\'s')
    check_sets(res['tests'], lock['glomeruli'])
    res['tests'].to_csv(o / 'a1_tests.csv', index=False)
    res['inputs'].to_csv(o / 'a1_inputs.csv', index=False)
    np.savez_compressed(o / 'a1_deals.npz', **{k: v for k, v in res['deals'].items() if v is not None})
    summ = dict(experiment=EXPERIMENT, amendment=AMENDMENT, part='rows', host=W._host(), time=W._now(),
                identity_passes=ident['passes'], verdicts=res['verdicts'], **res['summary'],
                seconds=round(time.time() - t0, 1))
    W._write_json(o / 'a1_summary.json', summ)
    prov = dict(experiment=EXPERIMENT, amendment=AMENDMENT, script=H.script_path(__file__), part='rows',
                host=W._host(), time=W._now(), seconds=round(time.time() - t0, 1), **H.code_commits(),
                lock=dict(path=str(LOCK_PATH), sha256=W._sha(LOCK_PATH)),
                e209_lock=dict(path=str(W.LOCK_PATH), sha256=W._sha(W.LOCK_PATH)),
                inputs={k: dict(path=str(H.shared_dir() / v['file']), sha256=v['sha256'])
                        for k, v in lock['inputs'].items()},
                datasets=ident['datasets'], parameters=lock['parameters'], simulation=False)
    W._write_json(o / 'a1_provenance.json', prov)
    return dict(summary=summ, tests=res['tests'])


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=['lock', 'rows'])
    args = ap.parse_args(argv)
    if args.part == 'lock':
        lock = write_lock()
        print(f'wrote {LOCK_PATH} and its copy in {out_dir()}: commit {LOCK_PATH} before --part rows', flush=True)
        print(json.dumps(lock['parameters']), flush=True)
    else:
        s = part_rows()['summary']
        print(json.dumps({k: s[k] for k in ('rows', 'qualifies_for_step3', 'leads', 'step3', 'outcome')},
                         default=str, indent=1), flush=True)


if __name__ == '__main__':
    main()
