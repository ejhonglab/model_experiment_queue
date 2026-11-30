#!/usr/bin/env python3
"""E156 steps 5 and 6 (viki's part; experiment_priorities.md, E156, design steps 6 and 7; planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-11-29 21:33; viki's parts claimed 2026-11-29 21:57): each setting's own stage
before as the prediction for its next, and the model's bouton step taken apart. No simulation, no fit, no gate adopted:
saved views are read (E148's, through E155's `setting_parts`), and in step 6 saved runs are read again at the PN stages
(never run). On the pattern of sharing every class is a description.

It builds on disco's module, experiments/E156_yardstick_like_for_like.py (L: the lock, the pairing, the settings, the
folders), on E155's module (E: the steps, the settings' saved parts, the references, the split by term) and on E155's
steps 4 and 5 (experiments/E155_own_change.py, O: the identity of E148's parts, E148's saved views read directly), and
copies none of them.

Step 5, the settings' own steps (the lock's DEFINITIONS 'own_stage_before', CLASSES 'own_step'). For megamat's 23 (the
lock's megamat_23) at megamat's three later steps (dendrites to boutons, boutons to claws, claws to somata, all 17
odors), on the pattern of sharing and on strength by odor (the level beside):
- the setting's own stage before: its mean view over T of the stage before (each T wiring's saved parts at the upstream
  reading on the step's odors, E's `setting_parts` with `reading=up`, strength as multiples of each wiring's mean over
  the odors; then the mean over the four T wirings), a fixed prediction for the downstream flies;
- its own next stage: its mean view over T at the downstream reading (E's `setting_views`), the value as scored;
- the two against the same resampled downstream means (L's `pair`, E143's draws of the downstream flies): the values,
  the shares below and above, the ties within 1e-12 (in neither share) and the class, "nearer by its own step" (below on
  0.8 or more), "further by its own step" (above on 0.8 or more) or "level by its own step"; S keeps no class;
- beside: the recorded stage before (the yardstick as scored), E155's class against it (step2_settings.csv), E155's own
  change put onto the recorded stage before (steps45_own_change.csv: its class and whether it makes part of a step) and
  E155's (e) (steps45_classes.json); and, as a description deciding nothing, the mean over T of each wiring's own terms
  (E150's and E136's reading of a setting's value; the lock's revision 1 records a probe row that the mean view does
  not reproduce).
- (g): every one of the eleven that keeps a class (S keeps none) is further by its own step from the dendrites to the
  boutons, on the pattern and on strength, and nearer by its own step at the two later steps on the pattern (the
  classed, as the lock's judgment 6 reads (d) and (e)); 'not read' where none is classed at a cell (G_RULE).
- Guards: E155_own_change's `identity_e148_parts` (every setting's per-wiring parts at megamat's four stages through E's
  `setting_parts` equal E148's saved views read directly); the own next stage's terms equal E155's step-2 values at
  the step; the own stage before, put through E155's own change, gives E155's step-4 terms (steps45_own_change.csv
  'own:*'); a setting whose guard fails keeps no class.

Step 6, the bouton step taken apart (the lock's DEFINITIONS 'bouton_parts', CLASSES 'bouton_step'). For the family, F,
B and A1 (STEP6_SETTINGS) on T at megamat's dendrites-to-boutons step (17 odors), three predictions for the bouton
flies, by term:
- 'dendrites': the setting's own dendrites as read (E148's saved views at megamat's PN dendrites; step 5's own stage
  before);
- 'no_apl': its saved PN rates put on the bouton reading's units, each glomerulus counted by its boutons, with no APL:
  each of the run's boutons given its glomerulus's PN change (the PN window mean minus its settled pre-odor mean; the
  run's own boutons per glomerulus, `no_apl_run`), then read by the bouton reading (E134's default: the shared
  glomeruli's boutons, pool 1, the silent dropped, the curve, the noise and the criterion, the wiring's seed), as
  E148 reads a run's boutons (all the stage's flies);
- 'boutons': its own boutons as scored (E148's saved views at megamat's PN boutons; step 5's own next stage);
- per term the rise from its own dendrites to its own boutons (boutons minus dendrites), the part made before APL
  (no_apl minus dendrites), APL's part (boutons minus no_apl) and the share of the rise made before APL; the class
  "the counting's and the reading's" (two thirds or more), "APL's" (a third or less) or "both", and no class where the
  rise is within the setting's spread over T (CLASSES 'bouton_step'); each wiring's own values beside.
- (h): the bouton step is the counting's and the reading's for the family and A1 on strength (H_RULE).
- Two readings the entry and the lock leave open bear on step 6's classes (STEP6_CHOICES): the curve the no-APL boutons
  are read through, and the spread the rise is compared with. They were not decided in code: `part_step6` refuses until
  STEP6_RULING, STEP6_CURVE and STEP6_SPREAD record a ruling, which viki's planner gave before any step-6 statistic
  (notes/E156_rulings.md: their own curve, 'own'; the SD over T of the setting's boutons' term, 'boutons'; a rise
  within the spread, rise <= spread, so a fall keeps no class). Both curves' values and both spreads go in the table;
  the class and (h) are read under the ruled pair alone, and a class that would differ under the other curve, or that
  is kept under one spread and withheld under the other, is named in step6.json ('near_ties', rule 5).
- Guards: the four settings' runs on T read again through this module's reading equal E148's saved views at the PN
  dendrites and the PN boutons (identity_tol); each run's boutons per glomerulus equal the hemibrain's (E138's
  `wiring_counts` of 'hemibrain-first', E142's step-0 counting), so that the model's own counting is E142's; the
  no-APL boutons carry their glomerulus's PN change exactly; a run not saved is left out and named, and a setting not
  read on every T wiring, or whose guard fails, keeps no class.

Outputs (in <shared>/results/E156_yardstick_like_for_like/, each table with a `key` column of ASCII row names):
step5_own_steps.csv, step5_own_steps_wirings.csv, step5_guard_*.csv, step5.json; step6_bouton_parts.csv,
step6_bouton_parts_wirings.csv, step6_guard_*.csv, step6.json; provenance_step5.json, provenance_step6.json.
`score_steps_5_6(lock)` reads them back ('outcomes' among (g) and (h)).

Usage (from the repository root, with -m; after disco's step 0):
    ./venv/bin/python -u -m experiments.E156_own_steps --part step5      # minutes
    ./venv/bin/python -u -m experiments.E156_own_steps --part step6      # on the ruling (STEP6_RULING)
"""
from __future__ import annotations

import argparse
import dataclasses
import json
import socket
import time
from typing import Dict, List, Mapping, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd

from experiments import E155_no_step_by_term as E
from experiments import E156_yardstick_like_for_like as L
from kcq import harness as H

SCRIPT = 'experiments/E156_own_steps.py'
T_WIRINGS: Tuple[str, ...] = tuple(E.T_WIRINGS)
LATER_STEPS: Tuple[str, ...] = tuple(E.LATER_STEPS)
BOUTON_STEP = 'pn_dendrite->pn_bouton'
CLASS_TERMS: Tuple[str, ...] = tuple(L.CLASS_TERMS)
IDENTITY_TOL, N_BOOT = L.IDENTITY_TOL, L.N_BOOT
FAMILY, A1 = 'family', 'E136:A1'
OWN_CLASS: Dict[str, str] = {'nearer than no step': 'nearer by its own step',
                             'further than no step': 'further by its own step',
                             'level with no step': 'level by its own step', 'no class': 'no class'}
NEARER_OWN, FURTHER_OWN = OWN_CLASS['nearer than no step'], OWN_CLASS['further than no step']
# (g): the cells and the class each must hold (step, term, class)
G_CELLS: Tuple[Tuple[str, str, str], ...] = ((BOUTON_STEP, 'pattern', FURTHER_OWN),
                                             (BOUTON_STEP, 'strength', FURTHER_OWN),
                                             ('pn_bouton->kc_claw', 'pattern', NEARER_OWN),
                                             ('kc_claw->kc_soma', 'pattern', NEARER_OWN))
G_RULE = ("(g) applies where every one of the eleven that keeps a class (S keeps none; a setting whose guard fails "
          "keeps none and is named) is further by its own step at the dendrites to the boutons on the pattern and on "
          "strength, and nearer by its own step at the boutons to the claws and at the claws to the somata on the "
          "pattern; 'not read' (None) where a cell has no classed setting")
# step 6: F and B are the eight at pn_inhadd 1000's (the entry's "F, B" beside "F at 314"; "B against F at pn_inhadd
# 1000" in its probe), A1 E136's
STEP6_SETTINGS: Tuple[str, ...] = (FAMILY, 'E139:F_inhadd1000', 'E139:B_inhadd1000', A1)
H_SETTINGS: Tuple[str, ...] = (FAMILY, A1)
H_TERM = 'strength'
COUNTING_SHARE, APL_SHARE = 2.0 / 3.0, 1.0 / 3.0
COUNTING, APLS, BOTH = "the counting's and the reading's", "APL's", 'both'
H_RULE = ("(h) applies where the bouton step is the counting's and the reading's for both the family and A1 on "
          "strength (two thirds or more of the rise from its own dendrites to its own boutons made before APL); it "
          "does not apply where either is classed APL's or both, whatever the other; 'not read' (None) only where "
          "neither is classed otherwise and one or both keep no class (the ruling's item 5, notes/E156_rulings.md)")
STEP6_CURVES: Dict[str, str] = {
    'own': "the bouton reading applied whole to the no-APL boutons, as to any run: its curve set on their own pooled "
           "values against the bouton flies (kcq.stage_readings' `read_run` of the no-APL run)",
    'boutons': "the setting's own bouton curve on that wiring (the bouton reading's curve set on its own boutons, APL "
               "on) applied unchanged to the no-APL boutons, so that the three predictions share one scale"}
STEP6_SPREADS: Dict[str, str] = {
    'rise': "the SD (ddof 1) over the four T wirings of each wiring's own rise (its boutons' term minus its "
            "dendrites' term against the bouton flies)",
    'boutons': "the SD (ddof 1) over the four T wirings of each wiring's own boutons' term (E136's spread of a setting "
               "over wirings at the stage)"}
STEP6_CHOICES: Tuple[str, ...] = (
    "Step 6's readings that the entry and the lock leave open and that bear on its classes (viki's code subagent, "
    "claude-opus-5-5, 2026-11-29; to be ruled before any step-6 statistic):",
    "1. 'its saved PN rates put on the bouton reading's units': through which curve are the no-APL boutons read? "
    f"'own': {STEP6_CURVES['own']}; 'boutons': {STEP6_CURVES['boutons']}. With 'own' a quantile curve absorbs any "
    "monotone change APL makes, and only what APL changes odor by odor and bouton by bouton is APL's part; with "
    "'boutons' APL's overall cut of the boutons is in APL's part too.",
    f"2. 'no class where the rise is within the setting's spread over T': 'rise': {STEP6_SPREADS['rise']}; 'boutons': "
    f"{STEP6_SPREADS['boutons']}.",
    "Read here as direct consequences (not class-bearing for (h)): F and B are E139's F and B at pn_inhadd 1000; the "
    "counts are the run's own boutons per glomerulus (the entry's limits), checked equal to the hemibrain's (E142's "
    "step-0 counting) by a guard; the three predictions are mean views over T and the share is read on their terms.")
# the ruling of STEP6_CHOICES (notes/E156_rulings.md, "Ruling on E156's step 6 readings"), committed before step 6 ran
STEP6_RULING: Optional[str] = (
    "viki's planner (a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-29 22:32), notes/E156_rulings.md: "
    "the no-APL boutons through their own curve, the spread the SD over T of the setting's boutons' term; ruled from "
    "the text before any step-6 statistic")
STEP6_CURVE: Optional[str] = 'own'      # one of STEP6_CURVES
STEP6_SPREAD: Optional[str] = 'boutons'  # one of STEP6_SPREADS
_C: Dict[object, object] = {}


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _describe(cls: str, term: str) -> str:
    """A class's wording: on strength as it is; on the pattern (a view that does not gate) as a description."""
    if term in E.GATING_TERMS or cls.startswith('no class'):
        return cls
    return f'reads {cls} on the {term} (a description; the {term} does not gate)'


def _sd(x) -> float:
    x = np.asarray(list(x), dtype=float)
    x = x[np.isfinite(x)]
    return float(np.std(x, ddof=1)) if len(x) > 1 else np.nan


def _provenance(part: str, lock: Mapping, commits: Mapping, **extra) -> None:
    L._write(f'provenance_{part}.json', dict(part=part, script=SCRIPT, **commits, host=_host(), time=_now(),
                                             lock_sha256=lock.get('sha256'), **extra))


# ---------------------------------------------------------------------------
# step 5: the settings' own steps

def own_stage_before(step_name: str, setting: str, wirings: Sequence[str] = T_WIRINGS
                     ) -> Optional[Dict[str, pd.Series]]:
    """The setting's own mean view over `wirings` of the stage before, on the step's odors; None unless every wiring
    is saved."""
    s = E.STEPS[step_name]
    sp = E.setting_parts(step_name, setting, wirings, reading=s.up)
    if not sp or any(len(df) != len(wirings) for df in sp.values()):
        return None
    return {q: E._weighted_mean(df) for q, df in sp.items()}


def own_next_stage(step_name: str, setting: str, wirings: Sequence[str] = T_WIRINGS
                   ) -> Optional[Dict[str, pd.Series]]:
    """The setting's own mean view over `wirings` of the next stage on the step's odors (the value as scored)."""
    return E.setting_views(step_name, setting, wirings)


def stage_views(step_name: str, setting: str) -> Tuple[Optional[Dict[str, pd.Series]], Optional[Dict[str, pd.Series]]]:
    """(own stage before, own next stage) on T."""
    return own_stage_before(step_name, setting), own_next_stage(step_name, setting)


def wiring_terms(step_name: str, setting: str, reading: Optional[str] = None,
                 wirings: Sequence[str] = T_WIRINGS) -> pd.DataFrame:
    """Each wiring's own terms against the step's downstream flies, of its saved parts at `reading` (default the
    downstream one) on the step's odors (index the wirings saved)."""
    sp = E.setting_parts(step_name, setting, wirings, reading=reading)
    if not sp or not len(next(iter(sp.values()))):
        return pd.DataFrame()
    ws = list(next(iter(sp.values())).index)
    return E.terms([{q: df.loc[w] for q, df in sp.items()} for w in ws], E.reference(step_name)).set_axis(ws, axis=0)


def own_step_row(step_name: str, setting: str, before: Optional[Mapping[str, pd.Series]],
                 nxt: Optional[Mapping[str, pd.Series]], no_class: Sequence[str] = (), n_boot: int = N_BOOT) -> dict:
    """One setting at one later step: its own next stage against its own stage before (L's `pair`: the next as `a`,
    the before as `b`), the class per term."""
    rec = dict(key=L._key('own_step', step_name, setting), step=step_name, setting=setting,
               eleven=setting in L.ELEVEN, n_odors=len(E.step_odors(step_name)))
    if before is None or nxt is None:
        rec.update(read=False, why='not every T wiring saved at both stages')
        return rec
    p = L.pair(nxt, before, step_name, n_boot=n_boot)
    nc = setting in set(no_class)
    rec['read'] = True
    for c in CLASS_TERMS:
        cls = 'no class' if nc else OWN_CLASS[p[f'{c}:cls']]
        rec.update({f'before:{c}': p[f'{c}:b'], f'next:{c}': p[f'{c}:a'], f'{c}:below': p[f'{c}:below'],
                    f'{c}:above': p[f'{c}:above'], f'{c}:ties': int(p[f'{c}:ties']), f'{c}:cls': cls,
                    f'{c}:wording': _describe(cls, c)})
    rec['before:level'], rec['next:level'] = p['level:b'], p['level:a']
    return rec


def _e155_tables() -> Dict[str, object]:
    if 'e155' not in _C:
        rd = E.results_dir()
        s2 = pd.read_csv(rd / 'step2_settings.csv', float_precision='round_trip')
        oc = pd.read_csv(rd / 'steps45_own_change.csv', float_precision='round_trip')
        cl = json.loads((rd / 'steps45_classes.json').read_text())
        _C['e155'] = dict(step2=s2.drop_duplicates(['step', 'name']).set_index(['step', 'name']),
                          own=oc.drop_duplicates(['step', 'name']).set_index(['step', 'name']), classes=cl)
    return _C['e155']


def beside_e155(rec: dict, e155: Optional[Mapping[str, object]]) -> dict:
    """E155's class against the recorded stage before and its own change put onto it (with 'makes part'), beside."""
    if e155 is None:
        return rec
    k = (rec['step'], rec['setting'])
    s2, oc = e155['step2'], e155['own']
    for c in CLASS_TERMS:
        rec[f'e155_vs_recorded:{c}'] = s2[f'fixed:{c}:cls'].get(k) if k in s2.index else None
        rec[f'e155_own_change:{c}'] = oc[f'fixed:{c}:cls'].get(k) if k in oc.index else None
        rec[f'e155_makes_part:{c}'] = oc[f'fixed:{c}:makes_part'].get(k) if k in oc.index else None
    return rec


def step5_rows(settings: Sequence[str] = L.MEGAMAT_23, steps: Sequence[str] = LATER_STEPS,
               no_class: Sequence[str] = (), n_boot: int = N_BOOT,
               e155: Optional[Mapping[str, object]] = None, with_wirings: bool = True
               ) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Step 5's rows (one per step and setting) and each wiring's own terms beside (one per step, setting, wiring and
    stage), with the recorded stage before and the means over T of the wirings' terms beside."""
    rows, wrows = [], []
    for n in steps:
        y = E.yardstick(n)
        s = E.STEPS[n]
        for st in settings:
            before, nxt = stage_views(n, st)
            rec = own_step_row(n, st, before, nxt, no_class, n_boot)
            rec.update({f'recorded_before:{c}': float(y[c]) for c in CLASS_TERMS + ('level',)})
            if with_wirings and rec.get('read'):
                for side, rd in (('before', s.up), ('next', None)):
                    wt = wiring_terms(n, st, reading=rd)
                    for c in CLASS_TERMS:
                        rec[f'{side}_mean_over_wirings:{c}'] = float(wt[c].mean()) if len(wt) else np.nan
                    for w, r in wt.iterrows():
                        wrows.append(dict(key=L._key('own_step_wiring', n, st, side, w), step=n, setting=st,
                                          side=side, wiring=w, **{c: float(r[c]) for c in CLASS_TERMS + ('level',)}))
            rows.append(beside_e155(rec, e155))
    return pd.DataFrame(rows), pd.DataFrame(wrows)


def without_class(t5: pd.DataFrame, names: Sequence[str]) -> pd.DataFrame:
    """Step 5's rows with the settings of `names` (a failing guard) given no class on every term."""
    t5 = t5.copy()
    m = t5['setting'].isin(list(names)) & t5['read'].astype(bool) if len(t5) else []
    for c in CLASS_TERMS:
        if f'{c}:cls' in t5:
            t5.loc[m, f'{c}:cls'] = 'no class'
            t5.loc[m, f'{c}:wording'] = 'no class'
    return t5


def letter_g(t5: pd.DataFrame, eleven: Sequence[str] = L.ELEVEN, no_class_band: Sequence[str] = L.NO_CLASS) -> dict:
    """(g) (G_RULE): per cell the settings not of the wanted class among the classed eleven, the unclassed named."""
    names = [x for x in eleven if x not in set(no_class_band)]
    x = t5[t5['setting'].isin(names)] if len(t5) else t5
    cells, off, unclassed, read = {}, [], [], True
    for n, c, want in G_CELLS:
        y = x[x['step'] == n] if len(x) else x
        got = {r['setting']: r.get(f'{c}:cls') for r in y.to_dict('records')} if len(y) else {}
        classed = {k: v for k, v in got.items() if isinstance(v, str) and v != 'no class'}
        unclassed += [f'{k}@{n}|{c}' for k in names if k not in classed]
        bad = sorted(k for k, v in classed.items() if v != want)
        off += [f'{k}@{n}|{c}: {classed[k]}' for k in bad]
        cells[f'{n}|{c}'] = dict(want=want, classed=len(classed), off=bad)
        if not classed:
            read = False
    return dict(applies=(None if not read else not off), cells=cells, off=off, unclassed=sorted(set(unclassed)),
                rule=G_RULE)


def guard_e148_parts(settings: Sequence[str] = L.MEGAMAT_23) -> pd.DataFrame:
    """E155_own_change's `identity_e148_parts` on `settings` (per-wiring parts at megamat's four stages equal E148's
    saved views read directly)."""
    from experiments import E155_own_change as O
    df = O.identity_e148_parts(names=list(settings))
    df['passed'] = df['passed'] & (df['max_abs_diff'] <= IDENTITY_TOL)
    return df


def guard_e155_values(t5: pd.DataFrame, e155: Mapping[str, object], steps: Sequence[str] = LATER_STEPS
                      ) -> pd.DataFrame:
    """The own next stage's terms are E155's step-2 values at the step (`value:<term>`); the own stage before put
    through E155's own change gives E155's step-4 terms (`own:<term>`); each within identity_tol."""
    s2, oc = e155['step2'], e155['own']
    rows = []
    for r in t5.to_dict('records'):
        if not r.get('read'):
            continue
        n, st = r['step'], r['setting']
        d2 = max(E._diff(r[f'next:{c}'], s2.loc[(n, st), f'value:{c}']) for c in CLASS_TERMS) \
            if (n, st) in s2.index else np.inf
        before, nxt = stage_views(n, st)
        t = E.terms([E.own_change_views(n, before, nxt)], E.reference(n)).iloc[0]
        d4 = max(E._diff(t[c], oc.loc[(n, st), f'own:{c}']) for c in CLASS_TERMS) if (n, st) in oc.index else np.inf
        rows.append(dict(key=L._key('e155_step5', n, st), step=n, setting=st, step2_diff=d2, own_change_diff=d4,
                         max_abs_diff=max(d2, d4), passed=bool(max(d2, d4) <= IDENTITY_TOL)))
    return pd.DataFrame(rows) if rows else pd.DataFrame(columns=['key', 'passed'])


def failed_settings(guards: Mapping[str, pd.DataFrame]) -> List[str]:
    out: Set[str] = set()
    for name, df in guards.items():
        if not len(df):
            continue
        col = 'name' if 'name' in df else 'setting'
        out |= set(df.loc[~df['passed'].astype(bool), col].dropna().astype(str))
    return sorted(out)


def part_step5(n_boot: int = N_BOOT) -> dict:
    """Step 5 on the lock, after disco's step 0: the guards, the own steps, (g) (step5.json)."""
    lock = L.require_lock()
    L.require_step0()
    commits = H.code_commits()
    t0 = time.time()
    e155 = _e155_tables()
    t5, w5 = step5_rows(no_class=L.NO_CLASS, n_boot=n_boot, e155=e155)
    guards = {'e148_parts': guard_e148_parts(), 'e155_values': guard_e155_values(t5, e155)}
    for nm, df in guards.items():
        L._write_csv(df, f'step5_guard_{nm}.csv')
        print(f"step 5 guard {nm}: {bool(df['passed'].all())} {time.time() - t0:.0f} s", flush=True)
    bad = failed_settings(guards)
    no_class = sorted(set(L.NO_CLASS) | set(bad))
    t5 = without_class(t5, bad)
    L._write_csv(t5, 'step5_own_steps.csv')
    L._write_csv(w5, 'step5_own_steps_wirings.csv')
    g = letter_g(t5)
    rec = dict(part='step5', script=SCRIPT, g=g, outcomes=['g'] if g['applies'] else [], no_class=no_class,
               guards_failed=[f'{k}:{x}' for k, df in guards.items() if len(df)
                              for x in df.loc[~df['passed'].astype(bool), 'key'].astype(str)],
               e155_e=dict(applies=(e155['classes'].get('e') or {}).get('applies')),
               unread=t5.loc[~t5['read'].astype(bool), 'key'].tolist() if len(t5) else [],
               tables=['step5_own_steps.csv', 'step5_own_steps_wirings.csv'] + [f'step5_guard_{k}.csv' for k in guards],
               n_boot=n_boot, seconds=round(time.time() - t0, 1), host=_host(), time=_now(),
               lock_sha256=lock.get('sha256'))
    L._write('step5.json', rec)
    _provenance('step5', lock, commits, seconds=rec['seconds'])
    return {k: rec[k] for k in ('g', 'no_class', 'guards_failed', 'unread', 'seconds')}


# ---------------------------------------------------------------------------
# step 6: the bouton step taken apart

def no_apl_run(run):
    """The run with its boutons replaced by their PN's rates, APL on condition only: each bouton's window and settled
    pre-odor means are its glomerulus's PN window and pre-odor means (the run's own boutons per glomerulus,
    `meta['bouton_glomerulus']`), every other matrix and the metadata unchanged. KeyError where a bouton's glomerulus
    has no PN."""
    on = run.conditions['on']
    g = np.asarray(run.meta['bouton_glomerulus']).astype(str)
    new = dict(on)
    for k in ('win', 'pre'):
        pn = on[f'pn_{k}'].copy()
        pn.index = [str(x) for x in pn.index]
        missing = sorted(set(g) - set(pn.index))
        if missing:
            raise KeyError(f'{run.tag}: boutons of glomeruli without a PN: {missing[:5]}')
        b = pn.loc[list(g)]
        b.index = on[f'bouton_{k}'].index if f'bouton_{k}' in on and len(on[f'bouton_{k}']) == len(g) else \
            pd.RangeIndex(len(g))
        new[f'bouton_{k}'] = b
    return dataclasses.replace(run, tag=f'{run.tag}__no_apl', conditions={'on': new})


def pn_rates_on_boutons(run, odors: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """The no-APL boutons before the reading: each bouton's change is its glomerulus's PN change (boutons x odors)."""
    from kcq import stage_readings as R
    r2 = no_apl_run(run)
    return R.stage_changes(r2, 'pn_bouton', 'on', list(odors or R.run_odors(r2)))


def _e134_lock() -> Mapping:
    if 'e134_lock' not in _C:
        from kcq import stage_readings as R
        _C['e134_lock'] = R.require_lock()
    return _C['e134_lock']


def read_rows(run, wiring: str, stages: Sequence[str], name: str, curves: Optional[Mapping] = None,
              lock: Optional[Mapping] = None) -> Tuple[pd.DataFrame, Dict[str, object]]:
    """A run read at megamat `stages` as E148 reads a run (E134's default readings, all the stage's flies, the wiring's
    seed index; E143's references): long rows (name, wiring, stage, part, entry, value) and the curves used per stage;
    `curves` ((stage, panel) -> curve) replaces a stage's curve (`read_run`'s)."""
    from experiments import E136_stage_population_fit as F
    from experiments import E143_megamat_fly_sampling as E143m
    from experiments import E148_megamat_other_views as M
    from kcq import population_fit as PF
    from kcq import stage_readings as R
    cache = M._cache_of({st: 'all' for st in stages})
    rows, used = [], {}
    with M._in_views():
        rd = R.read_run(run, stages=list(stages), lock=_e134_lock() if lock is None else lock, flies=cache,
                        seed_index=F.seed_index(wiring), curves=curves)
        for st in stages:
            key = (st, M.PANEL, 'on')
            if key not in rd.populations:
                continue
            pop = rd.populations[key]
            used[st] = rd.curves.get(key)
            ref = E143m._reference('/'.join(key), list(pop.values.columns))
            for q, x in PF.reference_views(pop, ref).items():
                if q in ref.parts:
                    rows.append(pd.DataFrame(dict(name=name, wiring=wiring, stage=st, part=q,
                                                  entry=[str(e) for e in x.index], value=x.to_numpy(dtype=float))))
    cols = ['name', 'wiring', 'stage', 'part', 'entry', 'value']
    return (pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=cols)), used


def parts_from_rows(rows: pd.DataFrame, reading: str, odors: Sequence[str], wirings: Sequence[str] = T_WIRINGS
                    ) -> Dict[str, pd.DataFrame]:
    """Long rows of one stage laid out as E's `setting_parts` lays out E148's (wirings x the flies' entries, then
    restricted to `odors`, strength as multiples of each wiring's mean over them)."""
    stage = E.P.READINGS[reading].stage
    x = rows[rows['stage'] == stage] if len(rows) else rows
    flies = E.P.table_of(reading).fly_parts
    out = {}
    for q in E.PARTS:
        y = x[x['part'] == q] if len(x) else x
        if not len(y) or q not in flies:
            continue
        wide = y.pivot(index='wiring', columns='entry', values='value').reindex(columns=flies[q].columns)
        wide = wide.reindex([w for w in wirings if w in set(wide.index)])
        wide.index.name, wide.columns.name = None, None
        out[q] = E.P.restrict(wide.astype(float), q, odors)
    return out


def _hemibrain_counts() -> pd.Series:
    if 'hb_counts' not in _C:
        from experiments import E138_strength_by_odor_entries as E138
        c = E138.wiring_counts(E138.calyx_wiring('hemibrain-first'))
        _C['hb_counts'] = c['n_boutons'].astype(int).rename(index=str)
    return _C['hb_counts']


def step6_runs(setting: str, wirings: Sequence[str] = T_WIRINGS) -> Dict[str, object]:
    """A setting's saved megamat runs per wiring (E143's `setting_runs`: E134's held runs for the family, E136's,
    E139's and E141's reads); a wiring not saved left out."""
    from experiments import E143_megamat_fly_sampling as E143
    return E143.setting_runs(E143.SETTING_BY_NAME[setting], 'megamat', list(wirings))


def step6_read(settings: Sequence[str] = STEP6_SETTINGS, wirings: Sequence[str] = T_WIRINGS,
               runs_of=None) -> dict:
    """Every setting's runs read again: the run's own PN dendrites and boutons (for the guard), and its no-APL boutons
    under both curves (STEP6_CURVES); the counts and the PN-change check per run; the runs not saved, named."""
    runs_of = step6_runs if runs_of is None else runs_of
    actual, noapl = [], {k: [] for k in STEP6_CURVES}
    counts, pncheck, missing = [], [], []
    for st in settings:
        runs = runs_of(st, wirings)
        for w in wirings:
            if w not in runs:
                missing.append(dict(setting=st, wiring=w, reason='run not saved'))
                continue
            run = runs[w]
            a, cv = read_rows(run, w, ['pn_dendrite', 'pn_bouton'], st)
            actual.append(a)
            r2 = no_apl_run(run)
            own, _ = read_rows(r2, w, ['pn_bouton'], st)
            noapl['own'].append(own)
            bc = cv.get('pn_bouton')
            fixed, _ = read_rows(r2, w, ['pn_bouton'], st, curves={('pn_bouton', 'megamat'): bc}) if bc is not None \
                else (pd.DataFrame(columns=a.columns), {})
            noapl['boutons'].append(fixed)
            g = pd.Series(np.asarray(run.meta['bouton_glomerulus']).astype(str)).value_counts()
            hb = _hemibrain_counts()
            allg = sorted(set(g.index) | set(hb.index))
            diff = [x for x in allg if int(g.get(x, 0)) != int(hb.get(x, 0))]
            counts.append(dict(key=L._key('counts', st, w), setting=st, wiring=w, n_boutons=int(g.sum()),
                               n_glomeruli=int(len(g)), differ_from_hemibrain=';'.join(diff[:10]),
                               passed=not diff))
            X = pn_rates_on_boutons(run)
            from kcq import stage_readings as R
            P_ = R.stage_changes(run, 'pn_dendrite', 'on', list(X.columns))
            P_.index = [str(x) for x in P_.index]
            gl = np.asarray(run.meta['bouton_glomerulus']).astype(str)
            d = float(np.max(np.abs(X.to_numpy(dtype=float) - P_.loc[list(gl)].to_numpy(dtype=float))))
            pncheck.append(dict(key=L._key('pn_rates', st, w), setting=st, wiring=w, max_abs_diff=d,
                                passed=bool(d == 0.0)))
            print(f'step 6 read {st} {w}', flush=True)
    cat = lambda xs: pd.concat(xs, ignore_index=True) if xs else pd.DataFrame(  # noqa: E731
        columns=['name', 'wiring', 'stage', 'part', 'entry', 'value'])
    return dict(actual=cat(actual), noapl={k: cat(v) for k, v in noapl.items()}, counts=pd.DataFrame(counts),
                pn_rates=pd.DataFrame(pncheck), missing=missing)


def guard_reread(actual: pd.DataFrame, settings: Sequence[str] = STEP6_SETTINGS,
                 wirings: Sequence[str] = T_WIRINGS) -> pd.DataFrame:
    """The runs read again at the PN dendrites and boutons equal E148's saved views (read directly; its strength and
    sharing parts, E's PARTS), per setting, wiring and stage, within identity_tol (the same entries, NaN where NaN)."""
    from experiments import E155_own_change as O
    rows = []
    for st in settings:
        for stage in ('pn_dendrite', 'pn_bouton'):
            saved = O._e148_direct(st, stage, wirings)
            mine = actual[(actual['name'] == st) & (actual['stage'] == stage)] if len(actual) else actual
            for w in wirings:
                m = mine[mine['wiring'] == w] if len(mine) else mine
                if not len(m):
                    rows.append(dict(key=L._key('reread', st, stage, w), setting=st, stage=stage, wiring=w, n=0,
                                     max_abs_diff=np.inf, passed=False))
                    continue
                d, n = 0.0, 0
                for q, g in m.groupby('part'):
                    if q not in E.PARTS:            # E148's saved parts are the strength and sharing parts
                        continue
                    if q not in saved or w not in saved[q].index:
                        d = np.inf
                        continue
                    sv = saved[q].loc[w]
                    a = g.set_index('entry')['value'].astype(float)
                    b = sv.reindex(a.index).to_numpy(dtype=float)
                    av = a.to_numpy(dtype=float)
                    n += len(av)
                    if (np.isnan(av) != np.isnan(b)).any() or set(sv.dropna().index) - set(a.index):
                        d = np.inf
                    elif np.isfinite(av).any():
                        d = max(d, float(np.nanmax(np.abs(av - b))))
                rows.append(dict(key=L._key('reread', st, stage, w), setting=st, stage=stage, wiring=w, n=n,
                                 max_abs_diff=d, passed=bool(d <= IDENTITY_TOL)))
    return pd.DataFrame(rows)


def bouton_class(share: float, rise: float, spread: float) -> str:
    """CLASSES 'bouton_step': no class where the rise is within the spread, read as written, rise <= spread, so that a
    fall keeps no class too (the ruling's item 2), or where a value is undefined; else the counting's and the reading's
    at two thirds or more of the rise made before APL, APL's at a third or less, both otherwise."""
    if not (np.isfinite(share) and np.isfinite(rise) and np.isfinite(spread)):
        return 'no class'
    if rise <= spread:
        return "no class (the rise is within the setting's spread over T)"
    if share >= COUNTING_SHARE:
        return COUNTING
    if share <= APL_SHARE:
        return APLS
    return BOTH


def _terms_of(parts: Mapping[str, pd.DataFrame], ref) -> Tuple[Optional[pd.Series], pd.DataFrame]:
    if not parts or any(len(df) != len(T_WIRINGS) for df in parts.values()):
        return None, pd.DataFrame()
    mv = {q: E._weighted_mean(df) for q, df in parts.items()}
    ws = list(next(iter(parts.values())).index)
    wt = E.terms([{q: df.loc[w] for q, df in parts.items()} for w in ws], ref).set_axis(ws, axis=0)
    return E.terms([mv], ref).iloc[0], wt


def step6_rows(noapl: Optional[Mapping[str, pd.DataFrame]], curve: str, spread: str,
               settings: Sequence[str] = STEP6_SETTINGS, no_class: Sequence[str] = (),
               saved_parts=None, noapl_parts=None) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Per setting and term the three predictions' values (both curves' no-APL values beside), the rise, the parts
    before APL and APL's, the share before APL, both spreads, and the class under (`curve`, `spread`); each wiring's
    own values beside. `saved_parts(setting, reading)` gives the saved parts (default E's `setting_parts` on T) and
    `noapl_parts(setting, curve)` the no-APL boutons' (default laid out from `noapl`'s rows, `parts_from_rows`)."""
    if curve not in STEP6_CURVES or spread not in STEP6_SPREADS:
        raise ValueError(f'{curve=} {spread=}')
    n = BOUTON_STEP
    s = E.STEPS[n]
    od = E.step_odors(n)
    ref = E.reference(n)
    saved_parts = saved_parts or (lambda st, rd: E.setting_parts(n, st, T_WIRINGS, reading=rd))

    def _noapl(st, k):
        df = noapl[k]
        return parts_from_rows(df[df['name'] == st] if len(df) else df, s.down, od)
    noapl_parts = noapl_parts or _noapl
    rows, wrows = [], []
    for st in settings:
        dv, dw = _terms_of(saved_parts(st, s.up), ref)
        bv, bw = _terms_of(saved_parts(st, s.down), ref)
        nv = {k: _terms_of(noapl_parts(st, k), ref) for k in STEP6_CURVES}
        if dv is None or bv is None or any(v[0] is None for v in nv.values()):
            rows.append(dict(key=L._key('bouton_parts', st), setting=st, read=False,
                             why='not every T wiring read at the three predictions'))
            continue
        for c in CLASS_TERMS + ('level',):
            if c not in dv.index:
                continue
            rise = float(bv[c] - dv[c])
            rec = dict(key=L._key('bouton_parts', st, c), setting=st, read=True, term=c, dendrites=float(dv[c]),
                       boutons=float(bv[c]), rise=rise, class_term=c in CLASS_TERMS)
            wr = (bw[c] - dw[c].reindex(bw.index)).to_numpy(dtype=float)
            spreads = dict(rise=_sd(wr), boutons=_sd(bw[c]))
            rec.update({f'spread_{k}': v for k, v in spreads.items()})
            for k, (v, w) in nv.items():
                before = float(v[c] - dv[c])
                rec.update({f'no_apl_{k}': float(v[c]), f'before_apl_{k}': before, f'apl_{k}': float(bv[c] - v[c]),
                            f'share_before_apl_{k}': before / rise if rise != 0 else np.nan})
                for wi in w.index:
                    wrows.append(dict(key=L._key('bouton_parts_wiring', st, c, wi, k), setting=st, term=c, wiring=wi,
                                      curve=k, dendrites=float(dw.loc[wi, c]), no_apl=float(w.loc[wi, c]),
                                      boutons=float(bw.loc[wi, c])))
            if c in CLASS_TERMS:
                nc = st in set(no_class)
                oc = next(k for k in STEP6_CURVES if k != curve)
                osp = next(k for k in STEP6_SPREADS if k != spread)
                cls = 'no class' if nc else bouton_class(rec[f'share_before_apl_{curve}'], rise, spreads[spread])
                # beside: the class under the other curve (the ruled spread) and under the other spread (the ruled
                # curve), descriptions deciding nothing
                cls_oc = 'no class' if nc else bouton_class(rec[f'share_before_apl_{oc}'], rise, spreads[spread])
                cls_os = 'no class' if nc else bouton_class(rec[f'share_before_apl_{curve}'], rise, spreads[osp])
                rec.update(curve=curve, spread=spread, share_before_apl=rec[f'share_before_apl_{curve}'],
                           spread_used=spreads[spread], cls=cls, wording=_describe(cls, c),
                           cls_other_curve=cls_oc, cls_other_spread=cls_os,
                           differs_under_other_curve=bool(not nc and cls_oc != cls),
                           kept_under_one_spread_only=bool(not nc and _kept(cls) != _kept(cls_os)))
            rows.append(rec)
    return pd.DataFrame(rows), pd.DataFrame(wrows)


def _kept(cls) -> bool:
    """Whether a class is kept (not a 'no class' of any kind)."""
    return isinstance(cls, str) and not cls.startswith('no class')


def near_ties(t6: pd.DataFrame) -> List[dict]:
    """The classes that would differ under the other curve, or that are kept under one spread and withheld under the
    other: near-ties on the reading (rule 5), named in step6.json."""
    if not len(t6) or 'cls' not in t6:
        return []
    x = t6[t6['cls'].notna()]
    m = x['differs_under_other_curve'].astype(bool) | x['kept_under_one_spread_only'].astype(bool)
    return [dict(key=r['key'], setting=r['setting'], term=r['term'], cls=r['cls'],
                 cls_other_curve=r['cls_other_curve'], cls_other_spread=r['cls_other_spread'],
                 differs_under_other_curve=bool(r['differs_under_other_curve']),
                 kept_under_one_spread_only=bool(r['kept_under_one_spread_only'])) for r in x[m].to_dict('records')]


def letter_h(t6: pd.DataFrame, settings: Sequence[str] = H_SETTINGS, term: str = H_TERM) -> dict:
    """(h) (H_RULE): False where the family or A1 is classed APL's or both, whatever the other; True where both are the
    counting's and the reading's; None ('not read') otherwise (one or both keep no class, neither classed otherwise)."""
    x = t6[(t6['term'] == term) & t6['setting'].isin(list(settings))] if len(t6) and 'term' in t6 else pd.DataFrame()
    by = {r['setting']: r.get('cls') for r in x.to_dict('records')}
    if any(_kept(by.get(s)) and by[s] != COUNTING for s in settings):
        applies = False
    elif all(by.get(s) == COUNTING for s in settings):
        applies = True
    else:
        applies = None
    return dict(applies=applies, by={s: by.get(s) for s in settings}, rule=H_RULE)


def require_step6_ruling() -> Tuple[str, str, str]:
    """(the ruling, the curve, the spread); RuntimeError until STEP6_CHOICES are ruled (STEP6_RULING set, the curve
    and the spread among their options)."""
    if not STEP6_RULING or STEP6_CURVE not in STEP6_CURVES or STEP6_SPREAD not in STEP6_SPREADS:
        raise RuntimeError("step 6's readings are not ruled: STEP6_CHOICES 1 and 2 (the no-APL boutons' curve, the "
                           "spread of the rise) wait for a planner's ruling (set STEP6_RULING, STEP6_CURVE, "
                           "STEP6_SPREAD and commit, before any step-6 statistic)")
    return STEP6_RULING, STEP6_CURVE, STEP6_SPREAD


def part_step6() -> dict:
    """Step 6 on the lock, after disco's step 0 and the ruling of STEP6_CHOICES: the reads, the guards, the bouton
    step's parts and (h) (step6.json)."""
    ruling, curve, spread = require_step6_ruling()
    lock = L.require_lock()
    L.require_step0()
    commits = H.code_commits()
    t0 = time.time()
    rd = step6_read()
    guards = {'reread': guard_reread(rd['actual']), 'counts': rd['counts'], 'pn_rates': rd['pn_rates']}
    for nm, df in guards.items():
        L._write_csv(df, f'step6_guard_{nm}.csv')
        print(f"step 6 guard {nm}: {bool(df['passed'].all()) if len(df) else 'empty'} {time.time() - t0:.0f} s",
              flush=True)
    bad = failed_settings(guards) + sorted({m['setting'] for m in rd['missing']})
    t6, w6 = step6_rows(rd['noapl'], curve, spread, no_class=bad)
    L._write_csv(t6, 'step6_bouton_parts.csv')
    L._write_csv(w6, 'step6_bouton_parts_wirings.csv')
    h = letter_h(t6)
    rec = dict(part='step6', script=SCRIPT, h=h, outcomes=['h'] if h['applies'] else [], ruling=ruling,
               curve=curve, spread=spread, near_ties=near_ties(t6), choices=list(STEP6_CHOICES),
               no_class=sorted(set(bad)),
               missing=rd['missing'], guards_failed=[f'{k}:{x}' for k, df in guards.items() if len(df)
                                                     for x in df.loc[~df['passed'].astype(bool), 'key'].astype(str)],
               tables=['step6_bouton_parts.csv', 'step6_bouton_parts_wirings.csv'] +
               [f'step6_guard_{k}.csv' for k in guards], seconds=round(time.time() - t0, 1), host=_host(),
               time=_now(), lock_sha256=lock.get('sha256'))
    L._write('step6.json', rec)
    _provenance('step6', lock, commits, seconds=rec['seconds'], ruling=ruling)
    return {k: rec[k] for k in ('h', 'near_ties', 'no_class', 'missing', 'guards_failed', 'seconds')}


# ---------------------------------------------------------------------------
# the score's call

def _read_part(name: str, lock: Mapping) -> Tuple[Optional[dict], Optional[str]]:
    p = L.results_dir() / f'{name}.json'
    if not p.exists():
        return None, f'{name} has not run (--part {name})'
    rec = json.loads(p.read_text())
    if rec.get('lock_sha256') != lock.get('sha256'):
        return None, f'{name}.json was written on another lock'
    return rec, None


def score_steps_5_6(lock: Mapping) -> dict:
    """The score's call (disco's `part_score`): (g) from step5.json and (h) from step6.json, each when written on this
    lock; 'outcomes' the letters among (g) and (h) that apply, 'waits' why a letter is not read. RuntimeError when
    neither has run."""
    r5, w5 = _read_part('step5', lock)
    r6, w6 = _read_part('step6', lock)
    if r5 is None and r6 is None:
        raise RuntimeError(f'steps 5 and 6 have not run: {w5}; {w6}')
    g = (r5 or {}).get('g') or dict(applies=None, why=w5)
    h = (r6 or {}).get('h') or dict(applies=None, why=w6)
    outcomes = [x for x, v in (('g', g), ('h', h)) if v.get('applies')]
    return dict(outcomes=outcomes, g=g, h=h, waits={k: v for k, v in (('step5', w5), ('step6', w6)) if v},
                step5_no_class=(r5 or {}).get('no_class'), step6_no_class=(r6 or {}).get('no_class'),
                step6_ruling=(r6 or {}).get('ruling'), guards_failed=list((r5 or {}).get('guards_failed') or []) +
                list((r6 or {}).get('guards_failed') or []))


PARTS_CLI: Tuple[str, ...] = ('step5', 'step6')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS_CLI)
    a = ap.parse_args(argv)
    print(json.dumps(globals()[f'part_{a.part}'](), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()
