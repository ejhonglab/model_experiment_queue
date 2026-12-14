#!/usr/bin/env python3
"""E181's descriptions, beside the classes and the letter of a bound on the late firing and the depletion at the fitted
model's calyx, at two additive terms (E181; notes/E181_rulings.md, the departure 'descriptions'; edit 5 of
notes/E181_rulings_draft.md, section 3; code by hal's Opus code subagent). They are in no class and no letter: no
class, rule or letter of experiments/E181_bound_and_depletion_terms.py reads them. They read saved runs and tables only
(E181's classes.json and score tables, the reads tables and saved runs of E181 and of its references) and simulate
nothing. This module is outside E181's code state (its CODE_FILES, whose digest every read records), so it may be
committed while the lanes read (point rulings_before); the descriptions are in before the first score that is quoted.

The descriptions (`part_describe`: descriptions.json and its tables, in results/E181_bound_and_depletion_terms/):
- the own change (`own_changes`, E177's `own_change`; score_own_change.csv): each arm at the flies' pulses against its
  own base (`reference_of`) on every held-out reading, on T with the pulse's spread; 'not read' for a panel without
  both on the eight wirings, so only step 2's arms are read there; for an arm at 3141 this is its own change from the
  cell (point b_pays);
- megamat against the own base (`own_megamat`, E136's `compare` on T of the stage error and of each stage;
  score_own_megamat.csv): every arm at the flies' pulses, and step 3's arms at 0.5 s against E136's A1, E177's
  fitted-dep0.01-p05 or E174's BK_a3141_g1 (point half_references);
- the hold's two factors against the base's at the same panel, wiring and pulse (`hold_rows`, score_holds.csv): the
  bases' factors from E175's, E177's and E178's reads tables, at 0.5 s from E136's, E177's and E174's; 'not on hand'
  where a table lacks them;
- the late-over-early signal with APL off relative to APL on, as E84 reads the models (`tnt_rows`, `tnt_records`;
  score_tnt_ratio.csv): per arm and base and wiring of the APL16 reads at 2 s, through E84's kernel (E180's
  `e84_interval` and `tnt_ratio`), for all entries and for the responders; per arm, T's mean against the flies' 1.07
  (0.94 to 1.23) in E180's words against its base ('inside', 'outside, as its base is', 'outside, where its base is
  inside'); 'not read' where E84's table is not on hand;
- the price on the APL effect as E139 reads it (`prices`): E139's `price_of` on the score's parts against the family,
  per arm and base read on the eight wirings; for one read on T alone, T's mean change of each calibrated pattern part
  from the family's, 'on T only';
- megamat's stages on each view (`megamat_views`, E174's `megamat_view_rows` against the held-out half;
  score_megamat_views.csv): every reference, and every arm read on the eight wirings, at each pulse;
- the near-ties, listed by code (`near_ties`, NEAR_TIE_CODES), each with its arm and the two readings that differ;
- the fall and its form (`fall_and_form`): E179's reader of other experiments' arms gives both (E179_COMMAND, under
  E179's gate). They are read here from E179's tables once those hold every megamat read of E181 at 3 s. Until then,
  or where E179's gate does not admit E181's reads, the fall is given by E175's `model_fall`, as E177's `fall_rows`
  gives it (score_fall.csv), and the form reads 'not read' with the reason.

The part runs under the committed lock and rulings and a classes.json made under them, and refuses otherwise
(PermissionError). It leaves classes.json byte for byte.

Concentrations: megamat at 10^-3. Every APL16 number involves paa, euc and -aPine, whose model input is the ORN data
within 1 log10 unit of the flies' concentrations (H.APPROX_CONC_NOTE).

Usage (from the repository root, after each `--part score` of experiments/E181_bound_and_depletion_terms.py):
    PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u -m experiments.E181_descriptions --part describe
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H
from experiments import E175_flies_pulse_stages as P
from experiments import E181_bound_and_depletion_terms as X

EXPERIMENT = X.EXPERIMENT
SCRIPT = 'experiments/E181_descriptions.py'
LABEL = 'E181 describe'
DESCRIPTIONS_NAME = 'descriptions.json'
CLASSES_NAME = 'classes.json'
TABLES: Dict[str, str] = {
    'own_change': 'score_own_change.csv', 'own_megamat': 'score_own_megamat.csv', 'holds': 'score_holds.csv',
    'tnt_ratio': 'score_tnt_ratio.csv', 'megamat_views': 'score_megamat_views.csv', 'fall': 'score_fall.csv'}
NOT_ON_HAND = 'not on hand'
TEXT = ("Beside, in no class and no letter (notes/E181_rulings.md, the departure 'descriptions', edit 5): read by no "
        "class, rule or letter, from saved runs and tables only")

# the arms' own bases (`reference_of`) and the experiment whose reads each is at the flies' pulses
BASE_EXPERIMENT: Dict[str, str] = {X.FITTED: X.E175_RESULTS, X.DEP_REF: X.E177_RESULTS, X.CELL_ARM: X.E178_RESULTS}
OWN_BASES: Tuple[str, ...] = (X.FITTED, X.DEP_REF, X.CELL_ARM)
E136_RESULTS = 'E136_stage_population_fit'
E174_RESULTS = 'E174_pn_gain_ladder'
# the bases' rows of the hold by (pulse key, base): (the experiment whose reads table holds them, its column naming the
# arm, the arm's name there)
BASE_HOLD_SOURCES: Dict[Tuple[str, str], Tuple[str, str, str]] = {
    ('flies', X.FITTED): (X.E175_RESULTS, 'arm', X.FITTED),
    ('flies', X.DEP_REF): (X.E177_RESULTS, 'arm', X.DEP_REF),
    ('flies', X.CELL_ARM): (X.E178_RESULTS, 'arm', X.CELL_ARM),
    ('half', X.FITTED): (E136_RESULTS, 'arm', 'A1'),
    ('half', X.DEP_REF): (X.E177_RESULTS, 'arm', f'{X.DEP_REF}-{X.HALF_SUFFIX}'),
    ('half', X.CELL_ARM): (E174_RESULTS, 'variant', X.CELL)}
HOLD_COLUMNS: Tuple[str, ...] = ('thr_factor', 'apl_factor')

# the near-ties, by code (the departure 'near_ties' as edit 5 lists them)
NEAR_TIE_CODES: Dict[str, str] = {
    'bar': "E139's class differs with and without the gate's bar ('cls' against 'cls_without_bar')",
    'adds': "'adds' under the bar by the mean and not by two standard errors, or the reverse (E178's near-tie)",
    'free_T_eight': "'free' differs between T and the eight wirings",
    'bounds_late_T_eight': "'bounds the late firing' differs between T and the eight wirings",
    'bounds_late_count': ("E175's own near-tie of 'bounds the late firing': the class and the count of wirings that "
                          "bound (3 of T's 4) differ"),
    'carries': "'the time course carries it' with a count at the need or one under it",
    'step2_order': "step 2's five differ between the held-out half and the fit half or all the flies"}

# E179's reader of other experiments' arms, for E181's megamat reads at 3 s (it writes E179's results)
E179_COMMAND = ('./venv/bin/python -u -m experiments.E179_fall_form --part models --external ' + EXPERIMENT
                + ' --external-only')


# ---------------------------------------------------------------------------
# the score's records and tables

def require_classes(lock: Mapping, rul: Mapping, path: Optional[Path] = None) -> Tuple[dict, bytes]:
    """The score's classes.json (default in E181's results) made under the lock and the rulings (its 'lock_sha256' and
    'rulings_sha256'), with its bytes; PermissionError otherwise."""
    p = X.out_dir() / CLASSES_NAME if path is None else Path(path)
    if not p.exists():
        raise PermissionError(f'{p.name}: no score yet (--part score of {X.SCRIPT})')
    raw = p.read_bytes()
    c = json.loads(raw)
    if c.get('lock_sha256') != lock['sha256']:
        raise PermissionError(f'{p.name} was made under another lock ({str(c.get("lock_sha256"))[:12]})')
    if c.get('rulings_sha256') != rul.get('sha256'):
        raise PermissionError(f'{p.name} was made under other rulings ({str(c.get("rulings_sha256"))[:12]})')
    return c, raw


def _read_csv(p: Path) -> pd.DataFrame:
    """A table as written (floats round-trip; an empty or missing file an empty frame)."""
    try:
        return pd.read_csv(p, float_precision='round_trip')
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return pd.DataFrame()


def _num(x) -> float:
    """A number as classes.json holds it (a NaN written as null)."""
    return float('nan') if x is None else float(x)


def _nums(d: Optional[Mapping]) -> Dict[str, float]:
    return {str(k): _num(v) for k, v in (d or {}).items() if v is None or isinstance(v, (int, float))}


def megamat_from_table(tab: pd.DataFrame, pk: str, stages: Sequence[str], wirings: Sequence[str]
                       ) -> Dict[str, Dict[str, Dict[str, float]]]:
    """score_megamat.csv's values at a pulse against the held-out half on the measure (the score's 'mega'): per
    registered name and wiring of `wirings` the stage error, the downstream error and each stage's ('common' rows left
    out)."""
    need = {'pulse', 'name', 'half', 'views', 'wiring'}
    if not len(tab) or not need <= set(tab.columns):
        return {}
    x = tab[(tab.pulse.astype(str) == pk) & (tab.half.astype(str) == 'held') & (tab.views.astype(str) == 'measure')
            & tab.wiring.astype(str).isin([str(w) for w in wirings])]
    cols = [c for c in ('stage', 'downstream', *stages) if c in x.columns]
    out: Dict[str, Dict[str, Dict[str, float]]] = {}
    for r in x.to_dict('records'):
        out.setdefault(str(r['name']), {})[str(r['wiring'])] = {c: float(r[c]) for c in cols}
    return out


def panels_from_table(F, tab: pd.DataFrame, pk: str) -> Dict[str, Dict[Tuple[str, str, str], Dict[str, float]]]:
    """score_panels.csv's KC somata errors at a pulse on the measure (the score's 'pv'): per registered name E136's
    `panel_values` of its rows."""
    need = {'pulse', 'views_kind', 'arm', 'input', 'panel', 'condition', 'wiring', 'error'}
    if not len(tab) or not need <= set(tab.columns):
        return {}
    x = tab[(tab.pulse.astype(str) == pk) & (tab.views_kind.astype(str) == 'measure')]
    x = x.assign(arm=x.arm.astype(str), wiring=x.wiring.astype(str), input=x.input.astype(str),
                 panel=x.panel.astype(str), condition=x.condition.astype(str))
    return {str(n): F.panel_values(g, str(n)) for n, g in x.groupby('arm')}


def half_arms(classes: Mapping) -> List[str]:
    """Step 3's arms by their names at 0.5 s (classes.json 'step3')."""
    return [X.parse_spec(a).half().name for a in (classes.get('step3') or {}).get('arms') or []]


def refs_at(classes: Mapping, pk: str) -> Dict[str, str]:
    """The references' registered names at a pulse, as the score kept them (else E181's `ref_names`)."""
    return dict((classes.get('refs') or {}).get(pk) or X.ref_names(pk))


# ---------------------------------------------------------------------------
# the own change, on the held-out readings and on megamat

def own_changes(F, classes: Mapping, pv: Mapping[str, Mapping], arms: Sequence[str] = X.ARM_NAMES) -> Dict[str, dict]:
    """Each arm against its own base on every held-out reading at the flies' pulses (E177's `own_change`: E136's
    `compare` on T with the pulse's spread, 'nearer', 'further' or 'within', the wirings under the base out of eight;
    'not read' for a panel without both on the eight wirings). `pv`: per registered name its panel values at the
    flies' pulses."""
    from experiments import E177_bouton_depletion_pulses as D
    refs = refs_at(classes, 'flies')
    sp = _nums((classes.get('spreads') or {}).get('flies'))
    out = {}
    for a in arms:
        base = X.reference_of(X.parse_spec(a))
        n, bn = X.variant_name(a), refs.get(base)
        out[a] = dict(base=base, base_name=bn, name=n,
                      readings=D.own_change(F, pv.get(n), pv.get(bn) if bn else None, sp, tuple(F.T_WIRINGS)))
    return out


def own_change_rows(rec: Mapping[str, Mapping]) -> List[dict]:
    """score_own_change.csv's rows: per arm and reading of `own_changes`."""
    rows = []
    for a, r in rec.items():
        for k, v in (r.get('readings') or {}).items():
            rows.append(dict(arm=a, base=r.get('base'), reading_of=k, status=v.get('status'), reading=v.get('reading'),
                             n_under=v.get('n_under'), n_wirings=v.get('n_wirings'), arm_T=v.get('arm'),
                             base_T=v.get('base'), change=v.get('change'), se=v.get('se'), spread=v.get('spread')))
    return rows


def own_megamat(F, classes: Mapping, mega: Mapping[str, Mapping], pk: str, arms: Sequence[str],
                stages: Sequence[str]) -> Dict[str, dict]:
    """Each arm against its own base on megamat at a pulse (E136's `compare` on T of the stage error and each stage,
    with the pulse's spreads as the score kept them): at the flies' pulses the bases of `reference_of`, at 0.5 s E136's
    A1, E177's fitted-dep0.01-p05 or E174's BK_a3141_g1 for the half-second names of step 3's arms (`refs_at`). 'not
    read' while either's values on T are missing."""
    refs = refs_at(classes, pk)
    sp = _nums((classes.get('spreads') or {}).get(pk))
    T = tuple(F.T_WIRINGS)
    out = {}
    for a in arms:
        base = X.reference_of(X.parse_spec(a))
        n, bn = X.variant_name(a), refs.get(base)
        av, bv = mega.get(n) or {}, (mega.get(bn) or {}) if bn else {}
        missing = [w for w in T if w not in av or w not in bv]
        rec = dict(pulse=pk, base=base, base_name=bn, name=n)
        if missing:
            out[a] = dict(rec, status=P.NOT_READ, missing=missing)
            continue
        rec['status'] = 'read'
        for k in ('stage', *stages):
            rec[k] = F.compare({w: av[w][k] for w in T}, {w: bv[w][k] for w in T}, sp.get(k, float('nan')), T)
        out[a] = rec
    return out


def own_megamat_rows(recs: Mapping[str, Mapping[str, Mapping]], stages: Sequence[str]) -> List[dict]:
    """score_own_megamat.csv's rows: per pulse, arm and value (the stage error, each stage) of `own_megamat`."""
    rows = []
    for pk, rec in recs.items():
        for a, r in rec.items():
            if r.get('status') != 'read':
                rows.append(dict(pulse=pk, arm=a, base=r.get('base'), value=None, status=r.get('status')))
                continue
            for k in ('stage', *stages):
                c = r[k]
                rows.append(dict(pulse=pk, arm=a, base=r.get('base'), value=k, status='read', arm_T=c.get('arm'),
                                 base_T=c.get('ref'), change=c.get('change'), se=c.get('se'), spread=c.get('spread'),
                                 under_by_2se=c.get('improves'), worse_than_spread=c.get('worse_than_spread')))
    return rows


# ---------------------------------------------------------------------------
# the hold's two factors against the base's

def base_hold_tables(F) -> Dict[Tuple[str, str], Tuple[Optional[pd.DataFrame], str]]:
    """The bases' reads for `hold_rows` by (pulse key, base) (BASE_HOLD_SOURCES): each experiment's reads table, the
    rows of the base's name, with their source; E136's under the measure in force (call it inside E175's `e136`)."""
    from experiments import E174_pn_gain_ladder as L
    tables = {}
    for e in {s for s, _, _ in BASE_HOLD_SOURCES.values()}:
        if e == E136_RESULTS:
            tables[e] = F.reads_table()
        elif e == E174_RESULTS:
            tables[e] = L.reads_table()
        else:
            tables[e] = P.reads_table(X._results(e))
    out = {}
    for k, (e, col, name) in BASE_HOLD_SOURCES.items():
        t = tables.get(e)
        rows = t[t[col].astype(str) == name] if t is not None and len(t) and col in t else None
        out[k] = (rows, f"{e}'s reads of {name}")
    return out


def _base_factors(rows: Optional[pd.DataFrame], pk: str, panel: str, wiring: str
                  ) -> Optional[Tuple[float, float]]:
    """A base's two factors at a panel, wiring and pulse (the last such row; at the flies' pulses the panel's pulse,
    E175's PULSES, at 0.5 s HALF_PULSE, where the table records the pulse); None where not on hand."""
    if rows is None or not len(rows) or not set(HOLD_COLUMNS) <= set(rows.columns):
        return None
    x = rows[(rows.panel.astype(str) == panel) & (rows.wiring.astype(str) == wiring)]
    if 'pulse' in x.columns:
        want = P.PULSES.get(panel) if pk == 'flies' else X.HALF_PULSE
        x = x[pd.to_numeric(x.pulse, errors='coerce') == want]
    if not len(x):
        return None
    r = x.iloc[-1]
    return float(r.thr_factor), float(r.apl_factor)


def _ratio(a: float, b: Optional[float]) -> float:
    return float(a) / float(b) if b is not None and np.isfinite(b) and b != 0 else float('nan')


def hold_rows(reads: pd.DataFrame, bases: Mapping[Tuple[str, str], Tuple[Optional[pd.DataFrame], str]]
              ) -> pd.DataFrame:
    """score_holds.csv: per read of an arm (E181's reads table `reads`), its `thr_factor` and `apl_factor`, its own
    base's (`reference_of`) at the same panel, wiring and pulse from `bases` (`base_hold_tables`), and their ratios
    (the arm's over the base's); 'not on hand' (and NaN) where the base's table lacks the read."""
    if not len(reads) or 'arm' not in reads or not set(HOLD_COLUMNS) <= set(reads.columns):
        return pd.DataFrame()
    rows = []
    for r in reads.to_dict('records'):
        try:
            spec = X.parse_spec(str(r['arm']))
        except ValueError:
            continue
        base = X.reference_of(spec)
        tab, src = bases.get((spec.pulse_key, base), (None, NOT_ON_HAND))
        panel, wiring = str(r['panel']), str(r['wiring'])
        b = _base_factors(tab, spec.pulse_key, panel, wiring)
        t, ap = float(r['thr_factor']), float(r['apl_factor'])
        rows.append(dict(arm=spec.name, pulse=spec.pulse_key, panel=panel, wiring=wiring, thr_factor=t,
                         apl_factor=ap, base=base, base_source=src if b is not None else NOT_ON_HAND,
                         base_thr_factor=b[0] if b else np.nan, base_apl_factor=b[1] if b else np.nan,
                         thr_ratio=_ratio(t, b[0] if b else None), apl_ratio=_ratio(ap, b[1] if b else None)))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# the late-over-early signal with APL off relative to APL on (E84's reading of the models)

def tnt_names(arms: Sequence[str] = X.ARM_NAMES) -> Dict[str, List[Path]]:
    """The names whose APL16 reads at 2 s are read, with their read folders: the arms (E181's) and their own bases
    (E175's fitted model, E177's fitted-dep0.01, E178's cell)."""
    out: Dict[str, List[Path]] = {a: X.read_dirs() for a in arms}
    for b in sorted({X.reference_of(X.parse_spec(a)) for a in arms}):
        out[b] = X.source_dirs(BASE_EXPERIMENT[b])
    return out


def tnt_rows(names: Mapping[str, Sequence[Path]], have: set, kernel: Optional[Mapping], wirings: Sequence[str],
             log=print) -> pd.DataFrame:
    """score_tnt_ratio.csv: per name (an arm or a base, with its read folders) and wiring of its APL16 reads at 2 s on
    hand (`have`), E84's model ratio through E84's kernel (E180's `tnt_ratio`; 'ratio' all KC x odor entries,
    'ratio_resp' the responders), from the saved spike times and responses; a read whose run or spike times are not
    found is 'not read'. Empty without the kernel (E84's table not on hand)."""
    from experiments import E180_building_inhibition as E180
    if not kernel:
        return pd.DataFrame()
    rows = []
    for a, dirs in names.items():
        for w in wirings:
            tag = P.read_tag(X.ReadPt(a, 'apl16', w))
            if tag not in have:
                continue
            run = P.load_read_run(tag, dirs=dirs, windows=False)
            sp = P.load_spike_times(tag, dirs=dirs)
            if run is None or sp is None:
                rows.append(dict(arm=a, wiring=w, tag=tag,
                                 status='not read: the run or its spike times are not on hand'))
                continue
            resp = {c: run.conditions[c]['responses'] for c in ('on', 'off')}
            rows.append(dict(arm=a, wiring=w, tag=tag, status='read',
                             ratio=E180.tnt_ratio(resp, sp, float(kernel['rise']), float(kernel['decay'])),
                             ratio_resp=E180.tnt_ratio(resp, sp, float(kernel['rise']), float(kernel['decay']),
                                                       'resp')))
            del run, sp
    log(f'{LABEL}: the late-over-early signal with APL off read for {len(names)} names ({len(rows)} reads)')
    return pd.DataFrame(rows)


def tnt_records(rows: pd.DataFrame, arms: Sequence[str], flies: Optional[Mapping], wirings: Sequence[str]) -> dict:
    """Per arm its ratio on T's mean (`wirings`) against the flies' interval and its own base's, in E180's words
    (E180's `tnt_record`: 'inside', 'outside, as its base is' or 'outside, where its base is inside'; no words while
    either mean is missing), with 'status' 'not read' while its own mean is; 'bases', each base's own record."""
    from experiments import E180_building_inhibition as E180
    bases = sorted({X.reference_of(X.parse_spec(a)) for a in arms})
    base_rec = {b: E180.tnt_record(rows, b, wirings, flies) for b in bases}
    out = {}
    for a in arms:
        b = X.reference_of(X.parse_spec(a))
        r = E180.tnt_record(rows, a, wirings, flies, base=base_rec[b])
        out[a] = dict(r, base=b, status='read' if r.get('t_mean') is not None else P.NOT_READ)
    for b, r in base_rec.items():
        r['status'] = 'read' if r.get('t_mean') is not None else P.NOT_READ
    return dict(arms=out, bases=base_rec)


# ---------------------------------------------------------------------------
# the price on the APL effect (E139's)

def _parts_of(classes: Mapping, pk: str) -> Dict[str, Dict[str, Dict[str, float]]]:
    """The score's APL-effect parts at a pulse (classes.json 'apl_effect'), each part a number (NaN for null)."""
    raw = (classes.get('apl_effect') or {}).get(pk) or {}
    return {str(n): {str(w): _nums(v) for w, v in (ws or {}).items()} for n, ws in raw.items()}


def price_on_t(parts: Mapping[str, Mapping[str, Mapping[str, float]]], name: str, family: str,
               wirings_t: Sequence[str]) -> dict:
    """The price for a name read on T alone, 'on T only': per target of E139's PRICE_TARGETS T's mean change of the
    calibrated pattern part from the family's ('change_T'), with 'value_T' and 'family_T'; 'price_value' the largest
    change and 'price' where it is above E139's PRICE (the T mean that `price_of` decides on, here without the eight).
    Incomplete where a wiring of T is missing."""
    from experiments import E139_normalization_ladder as E139
    a, f = parts.get(name, {}), parts.get(family, {})
    rec = dict(on='on T only', complete=all(w in a and w in f for w in wirings_t), threshold=E139.PRICE, by_target={})
    if not rec['complete']:
        rec.update(price=None, price_value=None, missing=[w for w in wirings_t if w not in a or w not in f])
        return rec
    for t in E139.PRICE_TARGETS:
        k = f'{t}_pattern'
        rec['by_target'][t] = dict(change_T=float(np.mean([a[w][k] - f[w][k] for w in wirings_t])),
                                   value_T=float(np.mean([a[w][k] for w in wirings_t])),
                                   family_T=float(np.mean([f[w][k] for w in wirings_t])))
    vals = [v['change_T'] for v in rec['by_target'].values()]
    rec.update(price=bool(max(vals) > E139.PRICE), price_value=float(max(vals)))
    return rec


def prices(parts: Mapping[str, Mapping[str, Mapping[str, float]]], names: Mapping[str, str], family: str,
           wirings: Sequence[str], wirings_t: Sequence[str]) -> Dict[str, dict]:
    """The price on the APL effect as E139 reads it, per arm or base (`names`: key -> registered name) against the
    family (`family`, its registered name): E139's `price_of` where both are read on the eight wirings ('on' 'the eight
    wirings'); `price_on_t` where they are on T; else 'not read'."""
    from experiments import E139_normalization_ladder as E139
    out = {}
    for k, n in names.items():
        a, f = parts.get(n, {}), parts.get(family, {})
        if all(w in a and w in f for w in wirings):
            out[k] = dict(E139.price_of(parts, n, family), on='the eight wirings', name=n, status='read')
        elif all(w in a and w in f for w in wirings_t):
            out[k] = dict(price_on_t(parts, n, family, wirings_t), name=n, status='read')
        else:
            out[k] = dict(name=n, status=P.NOT_READ, missing=[w for w in wirings if w not in a or w not in f])
    return out


def price_names(classes: Mapping, pk: str) -> Dict[str, str]:
    """The arms and bases priced at a pulse, by key: E181's arms (step 3's at 0.5 s) and the own bases, registered."""
    refs = refs_at(classes, pk)
    arms = list(X.ARM_NAMES) if pk == 'flies' else half_arms(classes)
    out = {a: X.variant_name(a) for a in arms}
    out.update({b: refs[b] for b in OWN_BASES if b in refs})
    return out


# ---------------------------------------------------------------------------
# megamat's stages on each view

def view_names(classes: Mapping, mega: Mapping[str, Mapping[str, Mapping]], pk: str, wirings: Sequence[str]
               ) -> Dict[str, str]:
    """The names whose megamat stages are read on each view at a pulse, by key: every reference, and every arm (step
    3's at 0.5 s) whose megamat values are on hand on all of `wirings` (the eight)."""
    out = dict(refs_at(classes, pk))
    arms = list(X.ARM_NAMES) if pk == 'flies' else half_arms(classes)
    for a in arms:
        n = X.variant_name(a)
        if all(w in (mega.get(n) or {}) for w in wirings):
            out[a] = n
    return out


def megamat_views(F, names_by_pulse: Mapping[str, Mapping[str, str]], stages: Sequence[str], log=print
                  ) -> pd.DataFrame:
    """score_megamat_views.csv: E174's `megamat_view_rows` against the held-out half (every view, per stage and wiring)
    of each name (`names_by_pulse`: pulse key -> key -> registered name), with 'pulse' and 'arm' (the key). Call it
    inside E175's `e136` with the names registered."""
    from experiments import E174_pn_gain_ladder as L
    rows = []
    for pk, names in names_by_pulse.items():
        for key, n in names.items():
            got = L.megamat_view_rows(F, n, stages, 'held')
            rows += [dict(r, pulse=pk, arm=key) for r in got]
            log(f'{LABEL}: megamat on each view, {pk} {key}: {len(got)} rows')
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# the near-ties

def near_ties(classes: Mapping) -> List[dict]:
    """The near-ties in the score's records, by code (NEAR_TIE_CODES), each with its pulse, its arm and the readings
    that differ: E139's class with and without the bar ('bar', at either pulse); E178's 'adds' near-tie ('adds');
    'free' and 'bounds the late firing' between T and the eight ('free_T_eight', 'bounds_late_T_eight'); E175's own
    near-tie of 'bounds the late firing' ('bounds_late_count'); the time course's count at the need or one under it,
    on the eight and on T ('carries'); step 2's five against the fit half or all the flies ('step2_order')."""
    out: List[dict] = []
    cl = classes.get('classes') or {}
    for pk in X.PULSE_KEYS:
        for a, r in (cl.get(pk) or {}).items():
            e = r.get('e139') or {}
            if e.get('status') == 'read' and 'cls_without_bar' in e and e.get('cls') != e.get('cls_without_bar'):
                out.append(dict(code='bar', pulse=pk, arm=a, readings={'with the bar': e.get('cls'),
                                                                       'without the bar': e.get('cls_without_bar')}))
            ad = r.get('adds') or {}
            if ad.get('near_tie'):
                out.append(dict(code='adds', pulse=pk, arm=a, readings={
                    f'under the fitted model by {X.ADDS_BAR:g}': ad.get('under_bar'),
                    'by two standard errors': ad.get('beyond_se')}, change=ad.get('change'), se=ad.get('se')))
            if r.get('free_near_tie'):
                out.append(dict(code='free_T_eight', pulse=pk, arm=a, readings={
                    'on T': (r.get('free') or {}).get('free'), 'on the eight': (r.get('free_8') or {}).get('free')}))
            if r.get('bounds_late_near_tie'):
                out.append(dict(code='bounds_late_T_eight', pulse=pk, arm=a, readings={
                    'on T': (r.get('bounds_late') or {}).get('bounds'),
                    'on the eight': (r.get('bounds_late_8') or {}).get('bounds')}))
            bl = r.get('bounds_late') or {}
            if bl.get('near_tie'):
                n = bl.get('n_wirings_bound')
                out.append(dict(code='bounds_late_count', pulse=pk, arm=a, readings={
                    'the class': bl.get('bounds'),
                    f'{X.BOUND_MIN_WIRINGS_T} of T bound': None if n is None else bool(n >= X.BOUND_MIN_WIRINGS_T)},
                    n_wirings_bound=n))
    c = classes.get('carries') or {}
    arm = X.make_spec(X.FITTED, X.FAST_RECOVERY).name
    for on, rec, need in (('the eight wirings', c, X.CARRY_MIN_WIRINGS), ('T', c.get('on_T') or {},
                                                                         X.CARRY_MIN_WIRINGS_T)):
        if rec.get('status') != 'read':
            continue
        for k in rec.get('near_tie') or []:
            mv = rec.get(k) or {}
            out.append(dict(code='carries', pulse='flies', arm=arm, on=on, reading=k, readings={
                'count': max(int(mv.get('n_up') or 0), int(mv.get('n_down') or 0)), 'need': need}))
    s2 = classes.get('step2') or {}
    if s2.get('order_near_tie'):
        held = list(s2.get('arms') or [])
        other = {h: list(s2.get(f'named_by_{h}') or []) for h in ('fit', 'all') if s2.get(f'named_by_{h}') is not None}
        diff = sorted({a for v in other.values() for a in set(v) ^ set(held)})
        out.append(dict(code='step2_order', pulse='flies', arm=diff, readings=dict(held=held, **other)))
    return out


# ---------------------------------------------------------------------------
# the fall and its form

def e179_tables() -> Tuple[Path, Path]:
    """E179's tables of E181's arms (its reader of other experiments' arms): models_index_<E181>.csv and
    models_fall_<E181>.csv in E179's results."""
    from experiments import E179_fall_form as E179m
    d = E179m.results_dir()
    return d / f'models_index_{EXPERIMENT}.csv', d / f'models_fall_{EXPERIMENT}.csv'


def e179_state() -> dict:
    """Whether E179's reader admits E181's reads (E179's `_gate`, then its `external_arm_reads` of E181: E181's lock and
    rulings committed) and whether its tables of E181 (`e179_tables`) hold every megamat read of E181 at 3 s on hand:
    'admits', 'reason' (where it does not, or its tables are not current), 'n_reads', 'n_in_tables', 'current'."""
    from experiments import E179_fall_form as E179m
    try:
        E179m._gate()
        rows = E179m.external_arm_reads(EXPERIMENT)
    except Exception as e:   # E179's refusal, whatever its kind, is the reason given (a description)
        return dict(admits=False, current=False,
                    reason=f"E179's gate does not admit E181's reads ({type(e).__name__}: {e})"[:500])
    tags = set(rows.tag.astype(str)) if len(rows) else set()
    ip, fp = e179_tables()
    idx = _read_csv(ip)
    have = set(idx.tag.astype(str)) if len(idx) and 'tag' in idx else set()
    current = bool(tags and tags <= have and fp.exists())
    if not tags:
        why = 'no megamat read of E181 at 3 s on hand'
    elif not current:
        why = (f"E179's tables of E181 hold {len(tags & have)} of its {len(tags)} megamat reads at 3 s: run "
               f'`{E179_COMMAND}`')
    else:
        why = None
    return dict(admits=True, current=current, reason=why, n_reads=len(tags), n_in_tables=len(tags & have),
                tables=[P._file_entry(ip), P._file_entry(fp)])


def fall_names(have: set, wirings: Sequence[str]) -> Dict[str, List[Path]]:
    """The names whose fall `fall_rows` reads, with their read folders: the arms with a megamat read at the flies'
    pulse on hand (`have`), and their own bases."""
    arms = [a for a in X.ARM_NAMES if any(P.read_tag(X.ReadPt(a, 'megamat', w)) in have for w in wirings)]
    out: Dict[str, List[Path]] = {a: X.read_dirs() for a in arms}
    out.update({b: X.source_dirs(BASE_EXPERIMENT[b]) for b in sorted({X.reference_of(X.parse_spec(a)) for a in arms})})
    return out


def fall_rows(names: Mapping[str, Sequence[Path]], have: set, wirings: Sequence[str], log=print) -> pd.DataFrame:
    """The responders late over early at the flies' pulses (E175's `model_fall`, APL on, the boutons and the claws) of
    each name's megamat reads on hand (`names`: name -> its read folders), as E177's `fall_rows`: one row per name,
    wiring and stage; a reading that fails is recorded ('not read'), not fatal."""
    from experiments import E136_stage_population_fit as F
    from kcq import stage_readings as R
    flies = R.FlyCache()
    rows = []
    for a, dirs in names.items():
        for w in wirings:
            tag = P.read_tag(X.ReadPt(a, 'megamat', w))
            if tag not in have:
                continue
            run = P.load_read_run(tag, dirs=dirs, windows=True)
            if run is None:
                rows += [dict(arm=a, wiring=w, stage=s, note='not read: the run is not on hand')
                         for s in P.FALL_STAGES]
                continue
            for s in P.FALL_STAGES:
                try:
                    rows.append(dict(arm=a, wiring=w, stage=s, **P.model_fall(run, s, F.WIRINGS.index(w), flies)))
                except Exception as e:   # a description: recorded, not fatal
                    rows.append(dict(arm=a, wiring=w, stage=s, note=f'not read: {e!r}'[:300]))
            del run
    log(f'{LABEL}: the fall over the pulse read for {len(names)} names')
    return pd.DataFrame(rows)


def form_from_e179(reads: pd.DataFrame) -> dict:
    """The form's classes from E179's tables of E181 (E180's `form_classes`: E179's `model_classes` on T's four, the
    windows' own noise and the eight beside) against E179's flies' index under its lock; 'not read' with the reason
    where that index is not on hand."""
    from experiments import E179_fall_form as E179m
    from experiments import E180_building_inhibition as E180
    lock179, _, _ = E179m._gate()
    fj = E179m._read_json(E179m.results_dir() / 'flies_index.json')
    if not fj or fj.get('lock_sha256') != lock179['sha256']:
        return dict(status="not read: E179's part flies has not run under its lock")
    ip, fp = e179_tables()
    idx, fall = _read_csv(ip), _read_csv(fp)
    failed = {EXPERIMENT: E179m.megamat_failed_holds(EXPERIMENT, reads if len(reads) else None)}
    fc = E180.form_classes(E179m, idx, fall, fj['stages'], failed, E179m.e173_values())
    return dict(status='read', e179_lock_sha256=lock179['sha256'], **fc)


def fall_and_form(reads: pd.DataFrame, have: set, wirings: Sequence[str], log=print) -> Tuple[dict, pd.DataFrame]:
    """The fall and its form: from E179's tables where its gate admits E181's reads and the tables hold every megamat
    read of E181 at 3 s (`e179_state`; the form by `form_from_e179`, the fall E179's rows); otherwise the fall by
    E175's `model_fall` (`fall_rows`, the arms' and their own bases' megamat reads) and the form 'not read' with the
    reason. Returns (the record, score_fall.csv's rows)."""
    st = e179_state()
    if st['current']:
        _, fp = e179_tables()
        fall = _read_csv(fp)
        return dict(e179=st, fall=dict(status='read', source=f"E179's {fp.name}"), form=form_from_e179(reads)), fall
    names = fall_names(have, wirings)
    fall = fall_rows(names, have, wirings, log)
    return dict(e179=st, fall=dict(status='read' if len(fall) else P.NOT_READ,
                                   source="E175's model_fall (as E177's fall_rows)"),
                form=dict(status=f"not read: {st.get('reason')}")), fall


# ---------------------------------------------------------------------------
# the part

def _write_csv(df: pd.DataFrame, path: Path) -> None:
    P._put(path, lambda q: df.to_csv(q, index=False))


def part_describe(log=print) -> dict:
    """The descriptions (the module's docstring) under the committed lock and rulings and a classes.json made under
    them (PermissionError otherwise): descriptions.json and its tables (TABLES) in E181's results. classes.json is left
    byte for byte (RuntimeError if it changed while this ran: a score ran beside it, and the part is made again)."""
    from experiments import E180_building_inhibition as E180
    t0 = time.time()
    lock = X.require_lock()
    rul = X.require_rulings(lock)
    d = X.out_dir()
    cpath = d / CLASSES_NAME
    classes, raw = require_classes(lock, rul, cpath)
    stages = tuple(classes.get('stages') or ())
    mtab, ptab = _read_csv(d / 'score_megamat.csv'), _read_csv(d / 'score_panels.csv')
    reads, refr = X.reads_table(), X.reference_reads()
    have = set(reads.tag.astype(str)) if len(reads) and 'tag' in reads else set()
    have |= set(refr.tag.astype(str)) if len(refr) and 'tag' in refr else set()
    halves = half_arms(classes)
    with P.e136() as F:
        W, T = tuple(F.WIRINGS), tuple(F.T_WIRINGS)
        mega = {pk: megamat_from_table(mtab, pk, stages, W) for pk in X.PULSE_KEYS}
        pv = {pk: panels_from_table(F, ptab, pk) for pk in X.PULSE_KEYS}
        own = own_changes(F, classes, pv['flies'])
        omm = {'flies': own_megamat(F, classes, mega['flies'], 'flies', X.ARM_NAMES, stages),
               'half': own_megamat(F, classes, mega['half'], 'half', halves, stages)}
        holds = hold_rows(reads, base_hold_tables(F))
        X.register_references(F)
        X.register(F, list(X.ARM_NAMES) + halves)
        vnames = {pk: view_names(classes, mega[pk], pk, W) for pk in X.PULSE_KEYS
                  if pk == 'flies' or (classes.get('refs') or {}).get(pk)}
        views = megamat_views(F, vnames, stages, log)
    kernel, e84_file = E180.e84_interval()
    tnt = tnt_rows(tnt_names(), have, kernel, W, log)
    tnt_rec = dict(tnt_records(tnt, X.ARM_NAMES, kernel, T), status='read', flies=kernel, file=e84_file) if kernel \
        else dict(status=f"not read: E84's table is not on hand ({e84_file.get('path')})", file=e84_file)
    price = {pk: prices(_parts_of(classes, pk), price_names(classes, pk), refs_at(classes, pk)[X.FAMILY], W, T)
             for pk in X.PULSE_KEYS if (classes.get('apl_effect') or {}).get(pk)}
    ties = near_ties(classes)
    ff, fall = fall_and_form(reads, have, W, log)
    tables = {'own_change': pd.DataFrame(own_change_rows(own)),
              'own_megamat': pd.DataFrame(own_megamat_rows(omm, stages)), 'holds': holds, 'tnt_ratio': tnt,
              'megamat_views': views, 'fall': fall}
    for k, df in tables.items():
        _write_csv(df, d / TABLES[k])
    if cpath.read_bytes() != raw:
        raise RuntimeError(f'{CLASSES_NAME} changed while the descriptions were made (a score ran beside them): make '
                           'them again')
    rec = dict(part='describe', script=SCRIPT, script_sha256=P._sha256_file(Path(__file__)), text=TEXT,
               lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'], classes_sha256=_sha256_bytes(raw),
               stages=list(stages), own_change=own, own_megamat=omm,
               holds=dict(file=TABLES['holds'], n_rows=int(len(holds)),
                          n_not_on_hand=int((holds.base_source == NOT_ON_HAND).sum()) if len(holds) else 0),
               tnt_ratio=tnt_rec, price=price, megamat_views=dict(file=TABLES['megamat_views'], names=vnames,
                                                                  n_rows=int(len(views))),
               near_ties=ties, near_tie_codes=NEAR_TIE_CODES, fall_and_form=ff, tables=dict(TABLES),
               concentrations=H.APPROX_CONC_NOTE, seconds=round(time.time() - t0, 1), host=P._host(), time=P._now(),
               **P._commits())
    P._write_json(d / DESCRIPTIONS_NAME, rec)
    log(f'{LABEL}: {DESCRIPTIONS_NAME} under classes.json {rec["classes_sha256"][:12]} ({len(ties)} near-ties; the '
        f"trace ratio {tnt_rec['status']}; the fall {ff['fall']['status']}, the form {ff['form']['status']}) "
        f'({time.time() - t0:.0f} s)')
    return rec


def _sha256_bytes(b: bytes) -> str:
    import hashlib
    return hashlib.sha256(b).hexdigest()


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('describe',))
    ap.parse_args(argv)
    part_describe()


if __name__ == '__main__':
    main()
