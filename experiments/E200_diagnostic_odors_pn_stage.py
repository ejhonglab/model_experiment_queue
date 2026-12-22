#!/usr/bin/env python3
"""E200, the antennal lobe's stage on the diagnostic odors, at the ORN terminals and the PN dendrites: the lab's
diagnostic odors, recorded in megamat's own flies at both stages and never read at the dendrites, read as a panel, and
the PN stage alone at saved values against them (experiment_priorities.md E200; planned by a Fable subagent,
claude-fable-5-2, spawned from hal 2026-12-21 19:31; moved in and claimed by hal 2026-12-21 19:50; the planner's full
text in the shared directory's notes/E200_to_E202_entries_planner.md). No mushroom-body run, no fit, no search, no input
factor, no olfsysm change.

The design (the entry's, under the planner's rulings of 2026-12-21 on the draft lock's 13 open points, notes/E200_rulings.md
in the shared directory; the lock, experiments/E200_lock.json, fixes every definition before any response value of the
diagnostic rows is read):
- step 0, the inventory (labels only): the `glomeruli_diagnostics` and `megamat` rows of al_analysis's
  sent_to_remy/2023-10-29 tables (GH146: the PN dendrites; pebbled: the ORN terminals), read through E134's copies
  (data_prep/stage_population_data.py's `gh146_copy`); the flies at each stage, the odors and concentrations of each
  panel, the glomeruli both stages share with the model's input, the odors given in both panels and at which
  concentrations, the order of the two panels in each fly where the tables tell it, and which odors E98's input path
  gives a model input for. No response value is read (`labels_only` guards it).
- step R, readability (no model): the floor and the halves of the diagnostics at both stages, by the entry's
  "readable" (`readable`): one half of the dendrite flies as the prediction for the other reads under 1 (one-fly
  units, both directions; ruling 4); 12 or more stimuli have a response in 5 of 7 flies, a response being one of the
  fly's glomeruli among the 28 shared above 2.0 trial-noise SD in reading (i)'s unit (ruling 5); the ORN terminals on
  the stimuli every ORN fly was given (ruling 10). Stop rule: not readable at the dendrites gives outcome (z).
- Part I, the identity: megamat's rows through this path return megamat's PN-dendrite values of record (E135's step 1,
  the family's and the fitted model's) within the lock's tolerance; otherwise outcome (z).
- step 1: each saved setting's PN stage alone (E135's `PNStage`, olfsysm's ORN, LN and PN layers, no KC) at the
  half-second pulse and at 3 s with E175's reading of the dendrites, on readings (i) the diagnostics alone, (ii)
  megamat and the diagnostics as one panel in the same flies, (iii) the concentration pairs, low over high per
  glomerulus responding at both stages; the ORN terminals as the no-step yardstick (on the 28 shared, the stimuli every
  ORN fly was given); the bar the larger of the SD over the nine model flies with each ORN fly's own input (E147's
  rule extended to the diagnostics) and the same SD on megamat alone (ruling 2); the halves' order of the settings per
  reading and pulse (ruling 3); the 28 shared beside, a reversal a near-tie (ruling 6); every reading also without
  aphe @ -4 (ruling 10).
- step 2, beside: E135's rungs R1 and R3 on the diagnostics, (d); the diagnostics' dendrite responses as a multiple of
  megamat's in the same flies on the dendrites' every-fly glomeruli, at each setting against the flies' interval, (e);
  the ms check at both stages (ruling 9).

Lock amendment a1 (ruled by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 21:43; applied by hal
2026-12-21 21:51; the shared directory's notes/E200_part_i_ruling_planner.md; AMENDMENT_A1): as locked, Part I failed
on check (0) at the ORN terminals (4.55e-5 trial-noise SD against an absolute 1e-5) and the entry ended at (z). Under
a1 that check is two tests, both needed: E134's trial check of record of the two copies (1e-6 dF/F, every trial
matched) and every entry within the lock's 1e-5 relative to its size (`recordings_identity`). Part I is made again in
full, its record as locked kept as identity_as_locked.json; a failure under a1 is (z), and every letter is written
"(x) under amendment a1" with the as-locked (z) beside (`a1_marking`).

Parts (CLI `--part`):
- inventory: step 0 (labels and counts only), its tables in results/E200_diagnostic_odors_pn_stage/;
- lock: the lock (final: the rulings in place of the open points) to experiments/E200_lock.json and
  results/.../lock.json, the same bytes; commit the copy;
- amend_a1: amendment a1 appended to the committed lock (both copies, the same bytes), once; commit the copy;
- readability: step R (needs the final, committed lock);
- identity: Part I (needs the final lock and a readable step R; under a1, its record as locked kept first);
- step1: the settings' PN stages and every reading (needs Part I passed under the current lock; step1.json,
  step1_errors.csv);
- step2: step 2's records from step1.json (step2.json);
- score: the outcome letters at each pulse from step1.json (score.json, score_table.csv);
- variants: the parameters of every saved PN table, for the model-output archive (variants.csv, provenance.json; no
  simulation).

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E200_diagnostic_odors_pn_stage --part inventory
    ./venv/bin/python -u -m experiments.E200_diagnostic_odors_pn_stage --part lock     # then commit the lock
    ./venv/bin/python -u -m experiments.E200_diagnostic_odors_pn_stage --part readability
    ./venv/bin/python -u -m experiments.E200_diagnostic_odors_pn_stage --part amend_a1  # then commit the lock
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E200_diagnostic_odors_pn_stage --part identity    # then step1, step2, score
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E200_diagnostic_odors_pn_stage'
SCRIPT = 'experiments/E200_diagnostic_odors_pn_stage.py'
LOCK_COPY = H.HERE / 'experiments' / 'E200_lock.json'
LOCK_NAME = 'lock.json'
LABEL = 'E200'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 19:31'
CANONICAL_NAME = "the antennal lobe's stage on the diagnostic odors, at the ORN terminals and the PN dendrites"
SPEC_NOTE = 'notes/E200_to_E202_entries_planner.md'
RULINGS_NOTE = 'notes/E200_rulings.md'
RULINGS_BY = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 20:49; saved by hal 2026-12-21 21:05'

DIAG = 'glomeruli_diagnostics'
MEGAMAT = 'megamat'
KINDS: Dict[str, str] = {'pn_dendrite': 'GH146', 'orn': 'pebbled'}

# "readable" (the entry's)
READABLE_HALF_MAX = 1.0
READABLE_MIN_ODORS = 12
READABLE_MIN_FLIES = 5
READABLE_ORDER_MIN = 0.8
APHE4 = 'aphe @ -4'

# ---------------------------------------------------------------------------
# step 0: labels only

def sent_to_remy_copy(kind: str) -> Path:
    """E134's copy of al_analysis's sent_to_remy/2023-10-29 table `kind` ('GH146' / 'pebbled';
    data_prep/stage_population_data.py's `gh146_copy`, whose sha256 E134's lock records)."""
    from data_prep import stage_population_data as D
    if kind not in KINDS.values():
        raise ValueError(f'{kind=}')
    return D.gh146_copy(kind)


def _fly_label(date, fly_num) -> str:
    return f'{pd.Timestamp(date).date()}/{int(fly_num)}'


def parse_label(label: str) -> Tuple[str, float]:
    """'2h @ -6' -> ('2h', -6.0)."""
    o, c = str(label).split(' @ ')
    return o.strip(), float(c)


def labels_only(kind: str, table: Optional[pd.DataFrame] = None) -> Dict[str, pd.DataFrame]:
    """The labels of the sent_to_remy table `kind` and where it has an entry, never a response value: 'rows' (the
    index as a frame: panel, is_pair, odor1, odor2, repeat), 'cols' (date, fly_num, roi and the fly's label) and
    'present' (rows x cols booleans, `notna`). `table` is a planted table in place of the file (tests)."""
    t = pd.read_pickle(sent_to_remy_copy(kind)) if table is None else table
    rows = t.index.to_frame(index=False)
    cols = t.columns.to_frame(index=False)
    cols['fly'] = [_fly_label(d, f) for d, f in zip(cols['date'], cols['fly_num'])]
    cols['roi'] = cols['roi'].astype(str)
    present = pd.DataFrame(t.notna().to_numpy(), index=pd.RangeIndex(len(rows)), columns=pd.RangeIndex(len(cols)))
    del t
    return dict(rows=rows, cols=cols, present=present)


def _given(lab: Mapping[str, pd.DataFrame]) -> pd.DataFrame:
    """Long rows (panel, label, fly, n_trials, n_rois): per panel, stimulus and fly, the trials with an entry and the
    ROIs with one, from `labels_only`'s presence (no value)."""
    rows, cols, pres = lab['rows'], lab['cols'], lab['present'].to_numpy()
    out = []
    keep = (rows['odor2'] == 'solvent').to_numpy() & ~rows['is_pair'].astype(bool).to_numpy()
    for (panel, label), r in rows[keep].groupby(['panel', 'odor1'], sort=False):
        P_ = pres[r.index.to_numpy()]                       # trials x cols
        for fly, c in cols.groupby('fly', sort=True):
            sub = P_[:, c.index.to_numpy()]
            out.append(dict(panel=panel, label=label, fly=fly, n_trials=int(sub.any(axis=1).sum()),
                            n_rois=int(sub.any(axis=0).sum())))
    return pd.DataFrame(out)


def e98_input_coverage(labels: Sequence[str]) -> pd.DataFrame:
    """Which diagnostic stimuli E98's input path gives a model input for: the megamat session's
    'glomeruli_diagnostics' columns of olfsysm's megamat_mean_est_spike_deltas.csv (E100's `session_inputs`, which
    E98's `b1_input` reads), on the lab input's 36 glomeruli and on the 28 shared; the number of glomeruli with an
    entry (no value)."""
    from experiments import E90_model_stages as E90
    from experiments import E100_apl_weak_odors as E100
    s = E100.session_inputs(('megamat',))['megamat']
    gl36 = [str(g) for g in H.apl16_orn_deltas().index]
    g28 = list(E90.shared_glomeruli())
    out = []
    for lab in labels:
        col = (DIAG, lab)
        have = col in s.columns
        pres = s[col].notna() if have else None
        out.append(dict(label=lab, e98_input=bool(have),
                        n_glomeruli_36=int(pres.reindex(gl36).fillna(False).sum()) if have else 0,
                        n_glomeruli_28=int(pres.reindex(g28).fillna(False).sum()) if have else 0,
                        source=f"olfsysm pyolfsysm/data/internal/megamat_mean_est_spike_deltas.csv ({DIAG}, '{lab}')"))
    return pd.DataFrame(out)


def inventory(labs: Optional[Mapping[str, Mapping[str, pd.DataFrame]]] = None, with_input: bool = True,
              shared: Optional[Sequence[str]] = None, model_glomeruli: Optional[Sequence[str]] = None,
              halves: Optional[Mapping[str, Mapping[str, List[str]]]] = None,
              orn_labels: Optional[Sequence[str]] = None) -> Dict[str, pd.DataFrame]:
    """Step 0's tables (labels and counts only; `labs` per stage `labels_only`'s, planted in tests):
    - 'flies': per stage and fly, its ROIs, the shared ones, the stimuli given in each panel, E136's half and (ORN
      terminals) E147's input-fly label;
    - 'odors': per panel and stimulus, the odor, its log10 concentration, the flies given it at each stage, whether both
      stages hold it, the other panel's concentrations of the odor and (diagnostics) E98's input coverage;
    - 'glomeruli': per glomerulus, the flies with it at each stage, whether the model's input and the 28 shared have it,
      whether every fly of each stage has it;
    - 'pairs': the odors given in both panels, at which concentrations, and in how many flies of each stage;
    - 'order': per stage and fly, the order of the two panels if the tables tell it (they hold no time or recording
      label: 'not in the tables')."""
    from experiments import E90_model_stages as E90
    if labs is None:
        labs = {st: labels_only(k) for st, k in KINDS.items()}
    shared = list(E90.shared_glomeruli()) if shared is None else list(shared)
    model_glomeruli = ([str(g) for g in H.apl16_orn_deltas().index] if model_glomeruli is None
                       else list(model_glomeruli))
    if halves is None:
        from experiments import E136_stage_population_fit as E136
        halves = E136.fly_halves(stages=tuple(KINDS))
    if orn_labels is None:
        from experiments import E147_megamat_input_flies as A147
        orn_labels = list(A147.orn_flies()['keys'])
    given = {st: _given(lab) for st, lab in labs.items()}
    # flies
    frows = []
    for st, lab in labs.items():
        cols = lab['cols']
        g = given[st]
        for fly, c in cols.groupby('fly', sort=True):
            rois = sorted(c['roi'])
            rec = dict(stage=st, kind=KINDS[st], fly=fly, n_rois=len(rois),
                       n_shared28=len(set(rois) & set(shared)),
                       half=next((h for h, fl in (halves.get(st) or {}).items() if fly in fl), ''),
                       e147_label=(f'f{list(orn_labels).index(fly)}' if st == 'orn' and fly in orn_labels else ''))
            for panel in (MEGAMAT, DIAG):
                gp = g[(g.panel == panel) & (g.fly == fly)]
                rec[f'n_given_{panel}'] = int((gp.n_trials > 0).sum())
                rec[f'n_trials_{panel}'] = int(gp.n_trials.sum())
            frows.append(rec)
    flies = pd.DataFrame(frows)
    # odors
    orows = []
    labels_by_panel = {p: list(dict.fromkeys(x for st in given for x in given[st][given[st].panel == p].label))
                       for p in (MEGAMAT, DIAG)}
    for panel, labels in labels_by_panel.items():
        for lab_ in labels:
            o, c = parse_label(lab_)
            rec = dict(panel=panel, label=lab_, odor=o, log10_conc=c)
            for st in labs:
                g = given[st]
                gp = g[(g.panel == panel) & (g.label == lab_)]
                rec[f'n_flies_{st}'] = int((gp.n_trials > 0).sum())
                rec[f'n_trials_{st}'] = int(gp.n_trials.sum())
            rec['both_stages'] = bool(all(rec[f'n_flies_{st}'] > 0 for st in labs))
            other = [parse_label(x)[1] for p2, ls in labels_by_panel.items() if p2 != panel for x in ls
                     if parse_label(x)[0] == o]
            rec['other_panel_log10_conc'] = ';'.join(f'{x:g}' for x in other)
            orows.append(rec)
    odors = pd.DataFrame(orows)
    if with_input:
        cov = e98_input_coverage(list(odors.loc[odors.panel == DIAG, 'label']))
        odors = odors.merge(cov, on='label', how='left')
        odors.loc[odors.panel == MEGAMAT, ['e98_input', 'n_glomeruli_36', 'n_glomeruli_28', 'source']] = np.nan
    # glomeruli
    allg = sorted(set().union(*[set(lab['cols']['roi']) for lab in labs.values()]) | set(model_glomeruli))
    grows = []
    for gname in allg:
        rec = dict(glomerulus=gname)
        for st, lab in labs.items():
            fl = lab['cols'].loc[lab['cols'].roi == gname, 'fly'].unique()
            rec[f'n_flies_{st}'] = int(len(fl))
            rec[f'every_fly_{st}'] = bool(len(fl) == lab['cols'].fly.nunique())
        rec['model_input'] = gname in set(model_glomeruli)
        rec['shared28'] = gname in set(shared)
        grows.append(rec)
    glomeruli = pd.DataFrame(grows)
    # pairs
    prow = []
    dodors = {parse_label(x)[0]: parse_label(x)[1] for x in labels_by_panel[DIAG]}
    for lab_ in labels_by_panel[MEGAMAT]:
        o, c = parse_label(lab_)
        if o not in dodors:
            continue
        rec = dict(odor=o, log10_conc_diagnostics=dodors[o], log10_conc_megamat=c,
                   kind='repeat' if dodors[o] == c else 'pair')
        for st in labs:
            g = given[st]
            a = set(g[(g.panel == DIAG) & (g.label == f'{o} @ {dodors[o]:g}') & (g.n_trials > 0)].fly)
            b = set(g[(g.panel == MEGAMAT) & (g.label == lab_) & (g.n_trials > 0)].fly)
            rec[f'n_flies_both_{st}'] = len(a & b)
        prow.append(rec)
    pairs = pd.DataFrame(prow)
    # order
    order = pd.DataFrame([dict(stage=r.stage, fly=r.fly, order='not in the tables',
                               note='the tables hold panel, odor, repeat, date, fly and ROI labels only')
                          for r in flies.itertuples()])
    return dict(flies=flies, odors=odors, glomeruli=glomeruli, pairs=pairs, order=order)


def out_dir() -> Path:
    """results/E200_diagnostic_odors_pn_stage/ in the shared directory (DIRS['results'] in tests)."""
    d = DIRS.get('results') or H.results_dir(EXPERIMENT)
    Path(d).mkdir(parents=True, exist_ok=True)
    return Path(d)


DIRS: Dict[str, Path] = {}


def _write_json(path: Path, obj) -> None:
    import json
    Path(path).write_text(json.dumps(_js(obj), indent=1) + '\n')


def _js(x):
    if isinstance(x, dict):
        return {str(k): _js(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_js(v) for v in x]
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, float) and not np.isfinite(x):
        return None
    if isinstance(x, (np.bool_,)):
        return bool(x)
    return x


def _now() -> str:
    import time
    return time.strftime('%Y-%m-%d %H:%M')


def _host() -> str:
    import socket
    return socket.gethostname().split('.')[0]


def _sha256_file(path: Path) -> str:
    import hashlib
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def inventory_summary(inv: Mapping[str, pd.DataFrame]) -> dict:
    """The inventory's counts and lists for the lock (from `inventory`'s tables)."""
    fl, od, gl, pr = inv['flies'], inv['odors'], inv['glomeruli'], inv['pairs']
    out = dict(flies={st: list(fl.loc[fl.stage == st, 'fly']) for st in KINDS},
               halves={st: {h: list(fl.loc[(fl.stage == st) & (fl.half == h), 'fly']) for h in ('fit', 'held')}
                       for st in KINDS},
               e147_labels=dict(zip(fl.loc[fl.stage == 'orn', 'fly'], fl.loc[fl.stage == 'orn', 'e147_label'])))
    for panel in (MEGAMAT, DIAG):
        o = od[od.panel == panel]
        out[f'{panel}_stimuli'] = {st: list(o.loc[o[f'n_flies_{st}'] > 0, 'label']) for st in KINDS}
        out[f'{panel}_both_stages'] = list(o.loc[o.both_stages, 'label'])
    d = od[od.panel == DIAG]
    out['diagnostics_one_stage_only'] = {st: list(d.loc[(d[f'n_flies_{st}'] > 0) & ~d.both_stages, 'label'])
                                         for st in KINDS}
    if 'e98_input' in d.columns:
        both = d[d.both_stages]
        out['e98_input'] = dict(covered=list(both.loc[both.e98_input.astype(bool), 'label']),
                                not_covered=list(both.loc[~both.e98_input.astype(bool), 'label']),
                                n_glomeruli_36=dict(zip(both.label, both.n_glomeruli_36)),
                                n_glomeruli_28=dict(zip(both.label, both.n_glomeruli_28)))
    out['shared28'] = list(gl.loc[gl.shared28, 'glomerulus'])
    out['every_fly_shared28'] = {st: list(gl.loc[gl.shared28 & gl[f'every_fly_{st}'], 'glomerulus']) for st in KINDS}
    out['pairs'] = pr.to_dict(orient='records')
    out['order'] = sorted(set(inv['order']['order']))
    return out


def _every_fly_rois(lab: Mapping[str, pd.DataFrame], keep: Sequence[Tuple[str, str]], flies: Sequence[str],
                    within: Optional[Sequence[str]] = None) -> List[str]:
    """The ROIs every fly of `flies` has an entry for on the rows `keep` ((panel, label) pairs; odor2 'solvent', no
    pairs), within `within`, sorted (labels and presence only)."""
    rows, cols, pres = lab['rows'], lab['cols'], lab['present'].to_numpy()
    ks = set(keep)
    ok = ((rows['odor2'] == 'solvent').to_numpy() & ~rows['is_pair'].astype(bool).to_numpy()
          & np.array([(p, o) in ks for p, o in zip(rows['panel'], rows['odor1'])], dtype=bool))
    r = np.flatnonzero(ok)
    sets = []
    for fly in flies:
        c = cols.index[cols.fly == fly].to_numpy()
        have = pres[np.ix_(r, c)].any(axis=0)
        sets.append(set(cols.loc[c[have], 'roi'].astype(str)))
    out = set.intersection(*sets) if sets else set()
    if within is not None:
        out &= set(str(g) for g in within)
    return sorted(out)


def label_sets(labs: Mapping[str, Mapping[str, pd.DataFrame]], halves: Mapping[str, Mapping[str, Sequence[str]]],
               shared: Sequence[str], model_glomeruli: Sequence[str], diag: Sequence[str],
               megamat_labels: Sequence[str]) -> dict:
    """The rulings' lists from the tables' labels and where they have an entry (no value; `labs` per stage
    `labels_only`'s):
    - 'aphe4_orn_flies': the ORN flies given aphe @ -4 (ruling 10);
    - 'orn_every_fly_stimuli': per panel the stimuli every ORN fly was given, by `stimulus_name` (ruling 10: the
      no-step yardstick and the ORN terminals' own readings use them);
    - 'every_fly': per stage the glomeruli every fly of the stage has on both panels' rows, within the 28 shared
      (each stage's every-fly glomeruli: the rulings' "every-fly 22", the inventory's every_fly_shared28),
      'every_fly_model' the same within the model's beside, and 'common19' those of both stages (ruling 6: reading
      (iii) and (e)'s stage comparison);
    - 'every_fly_halves': per stage, half and reading ('i': the diagnostics' rows, 'ii': both panels'), the glomeruli
      every fly of the half has within the model's: the glomeruli the model is read on against that half (ruling 6)."""
    rows_i = [(DIAG, x) for x in diag]
    rows_ii = [(MEGAMAT, x) for x in megamat_labels] + rows_i
    g_orn = _given(labs['orn'])
    aphe = sorted(g_orn[(g_orn.panel == DIAG) & (g_orn.label == APHE4) & (g_orn.n_trials > 0)].fly)
    orn_flies = sorted(labs['orn']['cols'].fly.unique())
    every_stim = {}
    for panel, labels in ((MEGAMAT, megamat_labels), (DIAG, diag)):
        gp = g_orn[(g_orn.panel == panel) & (g_orn.n_trials > 0)]
        n = gp.groupby('label').fly.nunique()
        every_stim[panel] = [stimulus_name(panel, x) for x in labels if int(n.get(x, 0)) == len(orn_flies)]
    every_m = {st: _every_fly_rois(lab, rows_ii, sorted(lab['cols'].fly.unique()), model_glomeruli)
               for st, lab in labs.items()}
    every = {st: sorted(set(v) & set(shared)) for st, v in every_m.items()}
    common = sorted(set(every['pn_dendrite']) & set(every['orn']))
    eh = {st: {h: {rd: _every_fly_rois(labs[st], rr, fl, model_glomeruli) for rd, rr in (('i', rows_i), ('ii', rows_ii))}
               for h, fl in (halves.get(st) or {}).items()} for st in labs}
    return dict(aphe4_orn_flies=aphe, orn_every_fly_stimuli=every_stim, every_fly=every, every_fly_model=every_m,
                common19=common, every_fly_halves=eh)


def part_inventory() -> dict:
    """Step 0: `inventory`'s tables to results/E200_diagnostic_odors_pn_stage/inventory_<name>.csv and
    inventory.json (the summary with `label_sets`' lists, the sources' sha256, the reads before the lock)."""
    from experiments import E90_model_stages as E90
    from experiments import E136_stage_population_fit as E136
    labs = {st: labels_only(k) for st, k in KINDS.items()}
    halves = E136.fly_halves(stages=tuple(KINDS))
    inv = inventory(labs, halves=halves)
    d = out_dir()
    for name, t in inv.items():
        t.to_csv(d / f'inventory_{name}.csv', index=False)
    summ = inventory_summary(inv)
    od = inv['odors']
    meg_labels = list(od.loc[(od.panel == MEGAMAT) & od.both_stages, 'label'])
    summ.update(label_sets(labs, halves, list(E90.shared_glomeruli()), [str(g) for g in H.apl16_orn_deltas().index],
                           summ[f'{DIAG}_both_stages'], meg_labels))
    rec = dict(experiment=EXPERIMENT, part='inventory', summary=summ,
               sources={k: dict(path=str(sent_to_remy_copy(k)), sha256=_sha256_file(sent_to_remy_copy(k)))
                        for k in KINDS.values()},
               labels_only=("no response value of the diagnostic rows is read: the tables' index, columns and where "
                            "they have an entry (`labels_only`); E98's input path's columns and entry counts"),
               reads_before_lock=list(READS_BEFORE_LOCK), time=_now(), host=_host(), **H.code_commits())
    _write_json(d / 'inventory.json', rec)
    return rec


# every response value of the diagnostic rows seen before the lock (none was used for any definition)
READS_BEFORE_LOCK: Tuple[dict, ...] = (
    dict(when='2026-12-21 about 19:57 (the clock read after the fact; 20:20 was a guess)', host='hal', by="E200's code subagent (claude-opus-5-5)",
         what=("a `head -c 600` of the shared directory's data/stage_populations/sources/olfdb/ds1_long.csv to see its "
               "header printed its first 11 data rows: fly 2023-04-22/2, glomerulus D, ORN terminals (pebbled), "
               "diagnostics 3mtp @ -5, t2h @ -6, ms @ -3 (three trials each) and a-terp @ -3 (two trials), in dF/F"),
         used='for nothing: no definition, threshold or choice of the lock rests on them; the header is all that was '
              'needed, and every later read of that file named its columns without the value column'),
)


# ---------------------------------------------------------------------------
# the lock

PRIORITIES = 'experiment_priorities.md'
ENTRY = ("experiment_priorities.md item E200 (planned by " + PLANNER + "; moved in and claimed by hal 2026-12-21 "
         "19:50 as third, under the idle-host rule with Tom's word of 2026-12-21 about 10:33 in hal's terminal behind it)")
STATUS_DRAFT, STATUS_FINAL = 'draft', 'final'

# the entry's settings, each with its PN parameters' source (E174's `Cell.pn_kws`, E136's A1 through E174's
# `setting_labels`, E135's fit to all flies and odors); the LN's and the PN's other parameters are the family's except
# in R1 and R3, which fitted them
SETTING_NAMES: Tuple[str, ...] = ('a31.4', 'a100', 'a314', 'a1000', 'a1017fit', 'a3141', 'a10000',
                                  'a1000_g0.36', 'a1000_g2.4', 'a1000_g6', 'a3141_g0.36', 'a3141_g2.4', 'a3141_g6',
                                  'R1', 'R3')
FAMILY_SETTING = 'a31.4'
FITTED_SETTING = 'a1017fit'
TERM_100 = 'a100'
HALF_SECOND, FLIES_PULSE = 'half_second', 'flies'
PULSE_SECONDS: Dict[str, float] = {HALF_SECOND: 0.5, FLIES_PULSE: 3.0}
FLIES_PN_WINDOW: Tuple[float, float] = (0.0, 3.0)        # E175's 'lab' window of the dendrites at megamat's 3 s pulse
TAIL = 0.25                                             # E80's / E175's simulation end after the pulse
# Part I's values of record (megamat, PN dendrites, strength by odor, T against the held-out half; the entry's table,
# three decimals) and the tolerance
IDENTITY_RECORD: Dict[str, dict] = {
    'family_half_second': dict(setting='a31.4', pulse=HALF_SECOND, value=1.012,
                               source="E136's unrefitted family (E142's and E197's tables, the entry's table)"),
    'fitted_half_second': dict(setting='a1017fit', pulse=HALF_SECOND, value=0.858,
                               source="E136's A1 at its classed point (E142's and E197's tables, the entry's table)"),
    'fitted_flies': dict(setting='a1017fit', pulse=FLIES_PULSE, value=0.941,
                         source="E175's fitted model at megamat's 3 s pulse (the entry's table)"),
    'a3141_flies': dict(setting='a3141', pulse=FLIES_PULSE, value=0.830,
                        source="E181's / E198's fitted model's calyx at 3141, the family's PN at 3141 with gain x1, at "
                               "the flies' pulses (the entry's table)"),
}
IDENTITY_TOL = 0.0005            # half the last quoted digit of the record (three decimals)
IDENTITY_E135_TOL = 1e-9         # E135's step-1 R0 point and its two directions, recomputed by E135's own cross-fit
IDENTITY_RATES_TOL = 1e-9        # megamat's PN rates from the panels run together against megamat run alone (Hz)
IDENTITY_RECORDINGS_TOL: Dict[str, float] = {'pn_dendrite': 1e-9, 'orn': 1e-5}
E135_R0_RECORD = dict(point=0.9984082898662937, **{'half_a->half_b': 0.9364136778798164,
                                                    'half_b->half_a': 1.060402901852771})
N_BOOT = 1000
SEED = 0
CI = 0.9

DEFINITIONS: Dict[str, str] = {
    'recordings': (
        "The rows 'glomeruli_diagnostics' and 'megamat' (odor2 'solvent', no pairs) of al_analysis's "
        "sent_to_remy/2023-10-29 tables, read from E134's copies (sha256 below): GH146 for the PN dendrites (7 flies), "
        "pebbled for the ORN terminals (9 flies, olfdb dataset 1's file). They are read on the 24 diagnostic stimuli "
        "both stages hold (aphe @ -5 and CO2 @ 0 are at the ORN terminals only and are left out) and on megamat's 17. "
        "aphe @ -4 stays: its two ORN flies are the inventory's aphe4_orn_flies, and every reading is also made "
        "without it, beside, a letter that differs being named (ruling 10)."),
    'glomeruli': (
        "The universe is the 28 glomeruli the GH146 and pebbled tables and the model's 36 input glomeruli share (E90's "
        "`shared_glomeruli`). Letters use the reading of record (E134's DEFAULT_READINGS 'curve_noise', glomeruli "
        "'every_fly'): the model on the glomeruli every fly of the half it is read against has, within the model's 36 "
        "(the inventory's every_fly_halves), the flies on their own glomeruli (ruling 6). The 28 shared "
        "('curve_noise_shared28', the same reading on E90's 28) go beside with their own bar; a comparison the 28 "
        "reverses ('a' on the 28 where the reading of record gives 'b', or the reverse) is a near-tie, which turns no "
        "letter. The no-step yardstick on (i) and (ii) reads the ORN flies on the 28 shared, with E134's way (each ORN "
        "fly on all its own glomeruli) beside. Reading (iii) and (e)'s stage comparison use the 19 glomeruli every fly "
        "of both stages has (the inventory's common19). Each stage's every-fly glomeruli, where a ruling reads them "
        "(the counts beside in step R, each stage's own entries in reading (iii), the ms check beside), are those every "
        "fly of the stage has among the 28 (the inventory's every_fly: the rulings' \"every-fly 22\", 22 at each "
        "stage; at the dendrites the same 22 as within the model's 36, at the ORN terminals 29 within the model's, "
        "every_fly_model, beside in the inventory)."),
    'input': (
        "Megamat: E107's `panel_input('megamat')` (the model's megamat input of record, 36 glomeruli). The diagnostics: "
        "E98's path, the megamat session's 'glomeruli_diagnostics' columns of olfsysm's "
        "pyolfsysm/data/internal/megamat_mean_est_spike_deltas.csv (E100's `session_inputs`), on the same 36 glomeruli; "
        "it covers all 24 stimuli, every glomerulus with an entry. Nothing is fitted or scaled. The two panels run as "
        "one input: the LN layer reads each odor alone, so no odor's PN rates depend on another's (checked in Part I). "
        "The nine model flies (ruling 2, (A)): megamat's columns E147's `input_fly(f, 'megamat')`; the diagnostics' "
        "E98's input plus E147's 'repro' rule extended unchanged (each fly's diagnostic trial means scaled as E147's "
        "`orn_flies` scales megamat's, times E85's slope 99.77, minus the mean over the flies that have the entry, times "
        "megamat's r_g; 0 where a fly was not given the stimulus). Beside on reading (ii): (B), the diagnostics at the "
        "lab's input in every model fly."),
    'pn_stage': (
        "The PN stage alone: E135's `PNStage` (olfsysm's ORN, LN and PN layers, checked against olfsysm by its "
        "`check_identity`), built from the family's model (E135's `family_stage('megamat', 'real')`), no KC. At the "
        "half-second pulse the PN dendrites' reading of record (E135's 'stage' window: 0 to 0.5 s closed, minus the "
        "settled pre-odor mean over -0.25 to 0 s). At megamat's 3 s pulse (E175's reading of the dendrites: the "
        "simulation to 3.25 s, the PN rates' mean over 0 to 3 s closed minus the same settled pre-odor mean). A 3 s "
        "pulse is assumed for both panels; the order of the two panels in a fly is not known (ruling 9)."),
    'settings': (
        "pn_inhadd at 31.4088 (the family: olfsysm's default, pn_inhsc 368.6631), 100, 314, 1000, 3141 and 10,000, "
        "each with pn_inhsc = E77's `inhsc_for(term)` (gain x1; E174's `Cell.pn_kws`); 1017 with the fitted PN gain "
        "(E136's A1 at its classed point: pn_inhadd 1017.303, pn_inhsc 598.854, through E174's `setting_labels`); "
        "E174's gains x0.36, x2.4 and x6 on `inhsc_for` at 1000 and at 3141; E135's R1 (its five global parameters) "
        "and R3 (R1 with its 28 gains and 4 lateral terms) as fitted to all 7 dendrite flies and all 17 megamat odors "
        "(E135's step1_fits.json 'all_flies'/'all', as E135 took the odors outside megamat). Fifteen settings, every "
        "one at both pulses. No scale factor: the stage's curve is set on pooled values and absorbs a scale."),
    'readings': (
        "(i) the diagnostics alone (24 stimuli), in the diagnostics' own unit (each fly's glomerulus's robust SD of its "
        "single trials about their means over the 24 stimuli's trials); (ii) megamat and the diagnostics as one panel in "
        "the same flies (41 stimuli, ms @ -3 once in each panel, labelled by panel), in megamat's unit of record for "
        "both panels' rows (ruling 1). Beside: reading (i) in megamat's unit, unit (B) (one SD over both panels' "
        "trials) on (ii), and every reading without aphe @ -4 (the units as with it; the stimulus left out of the "
        "reading). Each model table is read as the dendrites' reading of record reads a run (E134's 'curve_noise' for "
        "'pn_dendrite': one quantile curve set on the pooled values of the reading's stimuli against the half's flies', "
        "then the half's measurement noise and criterion, seed index the wiring's). Strength by odor classes (E136's "
        "measure 'strength'); the matrix view and the population error go beside. The ORN terminals' own readings use "
        "the stimuli every ORN fly was given: megamat's 15 (not va, aa) and 22 diagnostics (not va @ -4, aphe @ -4) "
        "(ruling 10)."),
    'units_halves_spread': (
        "Errors in one-fly units of all the stage's flies (E136's convention: each half's curve and noise, all flies' "
        "units). The halves are E136's of record (= E135's): dendrites fit 2023-06-24/1, 2023-07-19/1, 2023-07-19/2 "
        "and held 2023-06-22/2, 2023-06-23/1, 2023-07-28/1, 2023-07-28/2; ORN terminals fit 2023-04-26/2, "
        "2023-05-08/1, 2023-05-08/3, 2023-05-09/1 and held the other five. The seed index of a reading is the T "
        "wiring's (E136's WIRINGS order: P3, P4, M2, M3), the error the mean over the four, as the record reads the "
        "PN dendrites. The bar on a reading, half and pulse (rulings 2 and 11): the larger of that reading's SD "
        "(ddof 1) over the family's nine model flies (the PN stage at a31.4 with each ORN fly's own input, E147's f0 "
        "to f8) of a model fly's strength error against that half, and the same SD on megamat's 17 alone by this path "
        "(the nine flies' megamat columns read against the half's megamat rows); the 28 shared with their own bar (the "
        "same two SDs on the 28)."),
    'readable': (
        "Step R, at each stage, by reading (i) (the dendrites decide): one half of the flies as the prediction for the "
        "other reads under 1 on strength by odor, both directions, in all the stage's flies' one-fly units (E136's "
        "'half_to_half'; in all flies' units the two directions are one number; the matrix view beside; ruling 4); 12 "
        "or more of the reading's diagnostic stimuli have a response in 5 or more of the 7 dendrite flies (7 or more of "
        "the 9 ORN flies), a response in a fly being at least one of the fly's glomeruli among the 28 shared with a "
        "trial mean above 2.0 trial-noise SD in reading (i)'s unit, the counts on all the fly's glomeruli and on the "
        "stage's every-fly glomeruli beside (ruling 5). The ORN terminals are read on the stimuli every ORN fly was "
        "given (ruling 10). The halves' order of the settings (ruling 3) is read at step 1."),
    'order': (
        "Ruling 3: at step 1, per reading and pulse, Spearman's ρ over the 15 settings between their strength errors "
        "against the fit half and against the held-out half, 0.8 or more. A letter rests on a reading only where that "
        "reading passes: (b) needs reading (ii), (a) needs (i) and (ii), (d) needs (i). Reading (ii) failing gives (z) "
        "at that pulse, written \"(z) by the order test, after step 1\"."),
    'nearer': (
        "Setting A is nearer the dendrites than B on a reading when A's strength error is lower than B's by more than "
        "the bar against both halves (each half as the target, each half's own bar). Halves that disagree (one beyond "
        "the bar, the other not, or opposite) are a near-tie, which turns no letter; both within the bar is 'not told "
        "apart'. A comparison the 28 shared reverses is a near-tie (ruling 6)."),
    'reading_iii': (
        "Ruling 7 (it turns no letter): entries are a pair (2h, t2h, 2-but, 1-6ol at 10^-6 over 10^-3; va at 10^-4 "
        "over 10^-3) and a glomerulus of the 19 common, where the flies' mean at the high concentration is above 2.0 at "
        "both stages (reading (ii)'s unit, megamat's). A fly's entry is read where its own high value is above 2.0 "
        "(and its low value is finite); an entry needs 4 dendrite flies and 5 ORN flies so read. The flies' ratio, low "
        "over high, is the mean over the flies that read the entry. The error: the root mean square over entries of "
        "the model's ratio minus the dendrite flies' mean ratio, over the one-fly unit (the root mean square over flies "
        "and entries of a fly's ratio minus the other flies' mean). The model's ratio is from its PN rates after "
        "reading (ii)'s curve set against all 7 dendrite flies, without noise (seed index 0); a model entry whose high "
        "value after the curve is at or under 2.0 is left out and counted. The model's error, the ORN terminals' "
        "yardstick (their mean ratios as the prediction) and the one-fly unit are read on the same entries: those the "
        "model keeps (all the entries where it leaves none out); the yardstick on all the entries beside. Fewer than 8 "
        "entries (or fewer than 8 kept by a model): listed entry by entry, with no error. Each stage's own entries (the "
        "stage's every-fly glomeruli, its own fly minimum) go beside. No log ratios, since a low value may be at or "
        "under 0."),
    'ratio_e': (
        "Ruling 13: per fly, the mean over the 24 diagnostics and the dendrites' every-fly 22 glomeruli of the trial "
        "means (megamat's unit) over the same mean over megamat's 17; the flies' mean and its 90 % interval from 1000 "
        "resamples of the 7 flies (seed 0). The model's the same ratio of its PN rates after reading (ii)'s curve "
        "without noise on the same 22 glomeruli (raw Hz beside). (e): the fitted model's (a1017fit's) ratio under the "
        "flies' interval's lower end. Beside: the ratios of both stages' flies and of the model on the 19 common "
        "glomeruli and the 37 stimuli every ORN fly has (megamat's 15, the 22 diagnostics)."),
    'ms_check': (
        "Ruling 9: per stage, the flies' mean of the diagnostics' ms @ -3 over megamat's ms, a fly's value being the "
        "mean over the 19 common glomeruli where the fly's megamat ms is above 2.0 (megamat's unit) of the glomerulus's "
        "ratio, with a 90 % interval (1000 resamples of the flies, seed 0); each stage's every-fly glomeruli beside. "
        "Where the two stages' intervals do not overlap, every statement of (a), (b) or (e) names it and the letter it "
        "favours: (b) and (e) where the dendrites' ratio is the higher, (a) where it is the lower. No letter is "
        "withheld on it."),
    'identity': (
        "Part I: (0) megamat's rows read by this path in megamat's unit equal E134's populations of record (the "
        "dendrites to 1e-9; the ORN terminals, whose record is olfdb's CSV copy of the same file, to 1e-5); (1) "
        "megamat's PN rates from the panels run together equal megamat run alone (to 1e-9 Hz), at every "
        "setting and pulse; (2) E135's step-1 R0 point and its two directions, recomputed by E135's own cross-fit on "
        "this path's megamat table, equal the record to 1e-9; (3) through this path's reading, megamat's PN dendrites' "
        "strength error at the family's and the fitted model's settings at the half-second pulse, and at the fitted "
        "model's and a3141 at 3 s, are within 0.0005 of the record (IDENTITY_RECORD). A failure is first checked as an "
        "error of the path (E181's ruling); if it stands, outcome (z)."),
    'outcomes': (
        "The first of (z), (a), (b), (c) that applies, at each pulse; the half-second pulse's is the entry's letter, the "
        "3 s letter beside it in every statement, a difference named (ruling 8). (d) and (e) beside, never at a pulse "
        "whose letter is (z). (z): not readable at step R, the identity fails (Part I), or the halves' order of the "
        "settings on reading (ii) fails, read after step 1. (a): a1017fit nearer than a31.4 on readings (i) and (ii), "
        "and a100 not nearer than a1017fit on (ii). (b): a31.4 or a100 nearer than a1017fit on reading (ii); where (a) "
        "would hold but a100 is nearer than a1017fit on (ii), the letter is (b), written \"by 100\". (c): neither. "
        "(d): R3 nearer than R1 and nearer than a31.4 on reading (i) (ruling 12); R1 against a31.4 and R3 against "
        "a1017fit beside. (e): ratio_e. Every reading without aphe @ -4 gives its own letters beside; a letter that "
        "differs is named."),
    'stop_rules': (
        "Step R: not readable at the dendrites (the two tests) gives (z) and the entry ends. Part I: a failure "
        "that stands gives (z). The order test on reading (ii), after step 1: (z) at that pulse. Nothing is fitted, "
        "searched or run in a mushroom body."),
    'realism': (
        "No KC is run and no APL16 read is made, so no band can be left. Both stages were given each stimulus at the "
        "same concentration, so no number rests on a stand-in (aphe @ -4 rests on 2 ORN flies, ruling 10); paa is "
        "at 10^-5 on both sides. Hard to defend, named in advance: glomeruli named by the odors that are read, and dF/F "
        "in two compartments read as rates through one curve per stage."),
}

# the draft lock's open points as listed (fdb288f), each ruled in RULINGS
DRAFT_POINTS: List[dict] = [
    dict(id=1, topic="the diagnostics' trial-noise unit",
         found=("E134's unit for both stages is each fly's glomerulus's robust SD of its single trials about their odor "
                "means over the panel's trials. Readings (ii), (iii) and step 2's ratio need one unit for both panels' "
                "rows of a fly."),
         options=["(A) megamat's unit of record for both panels' rows (megamat stays the values of record); the "
                  "diagnostics' own panel unit for reading (i)",
                  "(B) one SD over both panels' trials (megamat's values then move from the record)",
                  "(C) each panel its own unit, also in (ii)"],
         proposed="(A), with (B) beside"),
    dict(id=2, topic="E147's inputs do not cover the diagnostics",
         found=("E147's input flies hold megamat's 17 odors only (olfdb dataset 1's megamat rows). The diagnostics' "
                "rows of the same nine flies are in the same file, so the rule extends, but E147's code does not "
                "make them."),
         options=["(A) extend E147's 'repro' rule unchanged in form: each fly's diagnostic trial means, scaled as "
                  "E147's `orn_flies` scales them (its fly_max is already over all panels), times E85's slope "
                  "(99.77), minus the mean over the flies that have the entry, times megamat's r_g; added to E98's "
                  "lab diagnostic input",
                  "(B) the diagnostics at the lab's input in every model fly (no spread on reading (i) or (iii))",
                  "(C) (A) with r_g pooled over the diagnostics' own stimuli"],
         proposed=("(A); (B) beside. E85's slope was fitted on megamat's odors at 10^-3, while E98's diagnostic input "
                   "comes through olfsysm's nonlinear dF/F to spike-delta table, so weak stimuli's deviations may be "
                   "scaled unlike their input")),
    dict(id=3, topic="readable's third test needs model runs",
         found="The halves' order of the settings cannot be read at step R, which runs no model.",
         options=["(A) step R's stop rule acts on the first two tests; the third is read at step 1 (Spearman over "
                  "the 15 settings, per reading and pulse; the decisive one reading (i) at the half-second pulse) and "
                  "a failure there gives (z) after step 1",
                  "(B) as (A), but a failure of the third gives (c), not (z)"],
         proposed="(A)"),
    dict(id=4, topic="'one half as the prediction for the other'",
         found="The entry names neither the direction nor the units.",
         options=["(A) both directions, each in all the stage's flies' one-fly units (E136's 'half_to_half'), on "
                  "strength by odor, each under 1; the matrix view beside",
                  "(B) the fit half as the prediction of the held-out half only, as E136's yardstick"],
         proposed="(A)"),
    dict(id=5, topic="'an odor has a response' in a fly",
         found="The stage's criterion is per glomerulus and stimulus (above 2.0 trial-noise SD).",
         options=["(A) at least one of the reading's glomeruli above the criterion in that fly",
                  "(B) a response rate over the glomeruli above the panel's median"],
         proposed="(A), in open point 1's unit for reading (i)"),
    dict(id=6, topic="which glomeruli",
         found=("The entry reads 'the 28 glomeruli both share with the model's input'. The readings of record sample "
                "the model on the glomeruli every fly of the stage has: 22 at the dendrites and a different 22 at the "
                "ORN terminals (DM5, VA3, VM3 at the dendrites only; DP1m, VA7m, VC2 at the ORN terminals only). The "
                "flies' side is read as E134 reads every population: each fly's own glomeruli (VA4, outside the "
                "model's input, included at the dendrites)."),
         options=["(A) the readings of record decide (each stage its own 22), the 28 beside; the no-step yardstick as "
                  "E134's flies_no_step reads it (`P.no_step_score` of the ORN flies on the dendrites' reference)",
                  "(B) the 28 decide, the 22 beside"],
         proposed="(A)"),
    dict(id=7, topic="reading (iii) in full",
         found="The entry gives 'low over high for each responding glomerulus', no error or scale.",
         options=["(A) responding: above the criterion at the high concentration in that stage's flies' mean; the "
                  "flies' ratio per fly then the mean over flies, entries with a high value at or under 0 left out; "
                  "the model's ratio from its PN rates after reading (ii)'s curve without noise (raw Hz beside); the "
                  "error the root mean square over (odor, glomerulus) entries of the model's ratio minus the flies' "
                  "mean, over the root mean square distance of one fly's ratios from the others' mean; the ORN "
                  "terminals' mean ratios as the no-step yardstick; ms's repeat beside as the check that the panels "
                  "are on one footing",
                  "(B) as (A) on log ratios"],
         proposed="(A)"),
    dict(id=8, topic="which pulse the letters read",
         found="The settings are read at both pulses; the entry does not say which decides.",
         options=["(A) letters at each pulse side by side, the half-second first (the reading of record, as the "
                  "planner recommends to Tom and Yang); a letter that differs between pulses is named so",
                  "(B) a letter only where both pulses give it"],
         proposed="(A)"),
    dict(id=9, topic="the panels' order and the diagnostics' pulse in these flies",
         found=("The tables hold no time or recording label, so the order of the two panels in each fly cannot be "
                "told. Tom's thesis gives a 3 s pulse for the megamat ORN and PN recordings, and for the kiwi ORN "
                "recordings says the diagnostics came first; it says neither for these flies' diagnostics."),
         options=["(A) assume a 3 s pulse for both panels, name the order as not known, and read ms's repeat as the "
                  "check that the panels are on one footing in each fly",
                  "(B) ask Tom for the order before step 1"],
         proposed="(A)"),
    dict(id=10, topic="aphe @ -4 and va @ -4 at the ORN terminals",
         found=("aphe @ -4 is at the dendrites in 7 flies and at the ORN terminals in 2 (the other 7 ORN flies had "
                "aphe @ -5), so E98's input for it is the mean of 2 flies. va @ -4 is in 7 ORN flies (f0 and f1 lack "
                "it, as they lack va and aa on megamat)."),
         options=["(A) keep aphe @ -4 (the same concentration at both stages), name its 2 ORN flies, and read every "
                  "reading without it beside",
                  "(B) leave aphe out (23 stimuli)"],
         proposed="(A)"),
    dict(id=11, topic="the spread in 'nearer'",
         found="'Lower by more than the spread against both halves' does not say whose spread.",
         options=["(A) each half's own: the SD over the nine model flies of their errors against that half",
                  "(B) one spread against all the flies for both halves"],
         proposed="(A)"),
    dict(id=12, topic="(d)'s comparison",
         found="'A rung with terms per glomerulus carries to the diagnostics' does not name the comparator.",
         options=["(A) R3 nearer than R1 on reading (i) (the terms per glomerulus beyond the global parameters), with "
                  "R3 against a31.4 and a1017fit beside",
                  "(B) R3 nearer than a31.4"],
         proposed="(A)"),
    dict(id=13, topic="(e)'s ratio and the flies' interval",
         found="'The diagnostics' dendrite responses as a multiple of megamat's in the same flies' needs a scale.",
         options=["(A) per fly the mean over the diagnostics' stimuli and the reading's glomeruli of the trial means "
                  "(open point 1's unit) over the same mean over megamat's 17; the flies' 90 % interval from 1000 "
                  "resamples of the 7 flies (seed 0); the model's the same ratio of its PN rates after reading (ii)'s "
                  "curve without noise (raw Hz beside); at the ORN terminals the same beside",
                  "(B) as (A) on the responding entries only"],
         proposed="(A)"),
]


# the draft's open points are ruled (RULINGS_NOTE); none is open
OPEN_POINTS: List[dict] = []

# the planner's rulings, in its words (RULINGS_NOTE section 1), each with how the code reads it (section 2)
RULINGS: List[dict] = [
    dict(id=1, topic=DRAFT_POINTS[0]['topic'], verdict='(A), as drafted',
         ruling=("Megamat's unit of record for both panels' rows in readings (ii), (iii) and (e); the diagnostics' own "
                 "unit in reading (i). Beside: the pooled unit (B) on (ii), and reading (i) in megamat's unit."),
         coded="`step1_readings`: 'i' (own), 'ii' (megamat); beside 'i_megamat_unit' and 'ii_both_unit'."),
    dict(id=2, topic=DRAFT_POINTS[1]['topic'], verdict='(A), with a floor (differs)',
         ruling=("The nine model flies' diagnostic input is E147's rule extended unchanged (megamat's r_g, E85's slope "
                 "99.77); (B) beside on reading (ii). The bar on a reading, half and pulse is the larger of that "
                 "reading's SD over the nine model flies and the same SD on megamat's 17 odors alone by this path. "
                 "Reason: the rule's scale on weak stimuli is untested."),
         coded=("`diag_deviations`, `input_flies_combined` ((B): `dev_diag` 0); `bar_of` over `spread_of` of the "
                "reading and of 'megamat' (the 28: 'megamat_28')."),),
    dict(id=3, topic=DRAFT_POINTS[2]['topic'], verdict='differs',
         ruling=("It is read at step 1, per reading and pulse: Spearman's ρ over the 15 settings' strength errors "
                 "against the two halves, 0.8 or more. A letter rests on a reading only where that reading passes: (b) "
                 "needs reading (ii), (a) needs (i) and (ii), (d) needs (i). Reading (ii) failing gives (z) at that "
                 "pulse, written \"(z) by the order test, after step 1\"."),
         coded="`order_agreement` per reading and pulse; `outcome_letters` gates each letter by `order`."),
    dict(id=4, topic=DRAFT_POINTS[3]['topic'], verdict='(A), as drafted',
         ruling=("Both directions in all flies' units, strength by odor under 1, the matrix view beside. In all flies' "
                 "units the two directions are one number (megamat's is 0.798, lower is better)."),
         coded='`half_to_half`, `readable`.'),
    dict(id=5, topic=DRAFT_POINTS[4]['topic'], verdict='(A), made precise',
         ruling=("A stimulus has a response in a fly where at least one of the fly's glomeruli among the 28 shared has "
                 "a trial mean above 2.0 trial-noise SD, in reading (i)'s unit. The counts on all the fly's glomeruli "
                 "and on the every-fly 22 go beside."),
         coded="`responding_flies(pop, odors, glomeruli)` on reading (i)'s population; `step_r_record`'s 'count'."),
    dict(id=6, topic=DRAFT_POINTS[5]['topic'], verdict='(A), with three additions',
         ruling=("Letters use the reading of record: the model on the glomeruli every fly of the half it is read "
                 "against has, the flies on their own. The 28 go beside, with their own bar. A comparison that the 28 "
                 "reverses turns no letter. The no-step yardstick on (i) and (ii) reads the ORN flies on the 28 shared "
                 "glomeruli, with E134's way beside. Reading (iii) and (e)'s stage comparison use the 19 glomeruli every "
                 "fly of both stages has."),
         coded=("`read_table` (reading of record) and 'curve_noise_shared28' (kcq.stage_readings, read through the same "
                "path) for every setting and model fly; `with_shared28`: a reversal ('a' against 'b') is a near-tie; "
                "`no_step(..., glomeruli=28)` with E134's way (`glomeruli=None`) beside; common19 in the inventory.")),
    dict(id=7, topic=DRAFT_POINTS[6]['topic'], verdict='differs; it turns no letter',
         ruling=("Entries: a pair and a glomerulus of the 19, where the flies' mean at the high concentration is above "
                 "2.0 at both stages. A fly's entry is read where its own high value is above 2.0 (not above 0). An "
                 "entry needs 4 dendrite flies and 5 ORN flies. The model, the ORN terminals' yardstick and the "
                 "one-fly unit are read on the same entries. A model entry whose high value after the curve is at or "
                 "under 2.0 is left out and counted. Fewer than 8 entries: listed entry by entry, with no error. Each "
                 "stage's own entries go beside. No log ratios, since a low value may be at or under 0."),
         coded=("`pair_flies`, `pair_entries`, `pair_model`, `pair_error`: a setting's error, the yardstick and the "
                "one-fly unit on the entries the setting keeps (8 kept or more for an error); the yardstick on all "
                "the entries beside.")),
    dict(id=8, topic=DRAFT_POINTS[7]['topic'], verdict='(A), as drafted',
         ruling=("Letters at each pulse side by side. The entry's letter is the half-second pulse's; the 3 s letter "
                 "stands beside it in every statement, and a difference is named."),
         coded="`part_score`: 'outcome' 'letter' the half-second's, 'letter_3s' beside, 'pulses_differ'."),
    dict(id=9, topic=DRAFT_POINTS[8]['topic'], verdict='(A), with the check defined',
         ruling=("A 3 s pulse is assumed for both panels and the order is written as not known. hal asks Tom in one "
                 "line; no step waits. The check: per stage, the flies' mean of the diagnostics' ms over megamat's ms, "
                 "on the glomeruli where the fly's megamat ms is above 2.0, with a 90 % interval (1000 resamples of the "
                 "flies, seed 0). Where the two stages' intervals do not overlap, every statement of (a), (b) or (e) "
                 "names it and the letter it favours: (b) and (e) where the dendrites' ratio is the higher, (a) where it "
                 "is the lower. No letter is withheld on it."),
         coded=("`ms_check` on the 19 common (each stage's every-fly glomeruli beside), a fly's value the mean of its "
                "glomeruli's ratios; `ms_flag`.")),
    dict(id=10, topic=DRAFT_POINTS[9]['topic'], verdict='(A), made precise',
         ruling=("aphe @ -4 stays, its two ORN flies named in the lock; every reading is also made without it, beside, "
                 "and a letter that differs is named. The no-step yardstick and the ORN terminals' own readings use "
                 "the stimuli every ORN fly was given: megamat's 15 (not va, aa) and 22 diagnostics (not va @ -4, "
                 "aphe @ -4), as megamat's yardstick of record does."),
         coded=("inventory aphe4_orn_flies and orn_every_fly_stimuli; readings '<r>_noaphe' (and their 28) with their "
                "own letters; `no_step` refuses a stimulus some ORN fly lacks.")),
    dict(id=11, topic=DRAFT_POINTS[10]['topic'], verdict='(A), as drafted',
         ruling="Each half's own, with ruling 2's floor against the same half.",
         coded='`bar_of` per half.'),
    dict(id=12, topic=DRAFT_POINTS[11]['topic'], verdict='differs',
         ruling=("R3 is nearer than R1 and nearer than the family's own stage (a31.4) on reading (i). R1 against a31.4 "
                 "and R3 against a1017fit go beside."),
         coded="COMPARISONS 'R3_vs_R1', 'R3_vs_family' (the letter), 'R1_vs_family', 'R3_vs_fitted' (beside)."),
    dict(id=13, topic=DRAFT_POINTS[12]['topic'], verdict='(A), like for like on glomeruli (differs)',
         ruling=("The flies' ratio and the model's are both read on the dendrites' every-fly 22 glomeruli, on all 24 "
                 "and 17 stimuli. Beside: both stages' ratios on the 19 common glomeruli and the 37 stimuli every ORN "
                 "fly has."),
         coded='`panel_ratio_flies`, `panel_ratio_model` with their glomeruli and stimuli.'),
    dict(id='a_and_b', topic='(a) and (b) together (not a listed point)', verdict='ruled',
         ruling=("(a) is not given where a100 is nearer than a1017fit on reading (ii). The letter is then (b), written "
                 "\"by 100\"."),
         coded="`outcome_letters`: 'by' '100'."),
    dict(id='slip', topic='the read before the lock (about 19:57)', verdict='changes nothing',
         ruling=("It showed 11 ORN-terminal trials of one fly (f0) and one glomerulus. No dendrite value was seen, and "
                 "the ORN diagnostics have been model input since E98. No threshold in the lock was chosen by the code "
                 "subagent: 2.0 is E134's, and 12, 5 of 7, 0.8 and 1 are the entry's. These rulings were made without "
                 "the values. The record stays in the final lock, and no row is dropped."),
         coded='READS_BEFORE_LOCK, unchanged; inventory.json rewritten with the same record.'),
]

# where a ruling could not be coded as written (none): each with the ruling, what the code reads and why
DEPARTURES: List[dict] = []

# the outcomes under the rulings (RULINGS_NOTE section 3; the planner's chances are estimates)
OUTCOMES_TEXT = (
    "The first of (z), (a), (b), (c) that applies, at each pulse; the half-second pulse's is the entry's letter. (d) "
    "and (e) beside. (z) Not readable, or the identity fails (3 in 10): step R's two tests at the dendrites, Part I, or "
    "the halves' order of the settings on reading (ii), read after step 1. It stops. (a) The diagnostics read the "
    "weaker normalization (1 in 10): the fitted model's antennal lobe is nearer the dendrites than the family's on "
    "readings (i) and (ii), and 100 is not nearer than it on (ii). (b) They read a stronger one (3 in 10): the family's "
    "term, or 100, is nearer than 1017 on reading (ii). (c) The settings are not told apart (3 in 10). (d) A rung with "
    "terms per glomerulus carries to the diagnostics (1 in 10): R3 is nearer than R1 and than the family's own stage on "
    "reading (i). (e) The weak odors are lost before the dendrites (1 in 4): at the fitted model's antennal lobe the "
    "diagnostics' responses as a multiple of megamat's lie under the flies' 90 % interval, on the same 22 glomeruli. "
    "With (b): it goes to Tom and Yang beside the pulse decision and the mixtures' rise. It gates nothing: megamat's "
    "fit at the flies' pulses (E202) ended at its step 0 under its amendment a1 (2026-12-21 20:38).")
LIMITS_TEXT: Tuple[str, ...] = (
    "Reading (i) cannot see the diagnostics' level against megamat's, so (a)'s \"alone\" tests the pattern only.",
    "Megamat's rows of the fit half were in the fitted model's loss, and R1 and R3 were fitted to all seven flies' "
    "megamat rows.",
    "The flies are the same, so R3's gains may carry a glomerulus's scale in these recordings and not its physiology.",
    "The 3 s letters rest on the assumed pulse.",
)

def entry_text(path: Optional[Path] = None) -> str:
    """E200's entry in experiment_priorities.md as it stands, from its numbered line to the next item, without its
    Status paragraph (E198's `entry_text`)."""
    import re
    p = Path(path) if path is not None else H.shared_dir() / PRIORITIES
    lines = p.read_text().splitlines()
    start = next((i for i, s_ in enumerate(lines) if re.match(r'^\d+\. \*\*E200\b', s_)), None)
    if start is None:
        raise RuntimeError(f'{p.name}: no entry E200')
    end = next((i for i in range(start + 1, len(lines)) if re.match(r'^(\d+\. \*\*E\d+\b|## )', lines[i])), len(lines))
    body = lines[start:end]
    st = next((i for i, s_ in enumerate(body) if re.match(r'^\s*Status:', s_)), None)
    if st is not None:
        body = body[:st]
    return '\n'.join(body).rstrip() + '\n'


def _sha_text(t: str) -> str:
    import hashlib
    return hashlib.sha256(t.encode()).hexdigest()


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


def lock_contents(inv: Optional[Mapping] = None) -> dict:
    """Every definition the entry fixes under the rulings (DEFINITIONS), step 0's inventory, the settings and their
    parameters, the readings, Part I's record and tolerances, the outcomes, the stop rules, the rulings (RULINGS, with
    the draft's open points they rule and any departure), the open points left (OPEN_POINTS) and the reads before the
    lock; 'status' 'draft' while open points remain, 'final' otherwise."""
    import json
    if inv is None:
        f = out_dir() / 'inventory.json'
        inv = json.loads(f.read_text()) if f.exists() else part_inventory()
    et = entry_text()
    note = H.shared_dir() / SPEC_NOTE
    rnote = H.shared_dir() / RULINGS_NOTE
    status = STATUS_DRAFT if OPEN_POINTS else STATUS_FINAL
    return _js(dict(
        experiment=EXPERIMENT, status=status, canonical_name=CANONICAL_NAME, planner=PLANNER, entry=ENTRY,
        script=SCRIPT, entry_text=dict(source=PRIORITIES, sha256=_sha_text(et)),
        spec_note=dict(path=SPEC_NOTE, sha256=_sha256_file(note)),
        rulings_note=dict(path=RULINGS_NOTE, by=RULINGS_BY, sha256=_sha256_file(rnote) if rnote.exists() else None),
        definitions=DEFINITIONS,
        rulings=[dict(r, draft_proposed=next((d['proposed'] for d in DRAFT_POINTS if d['id'] == r['id']), None))
                 for r in RULINGS],
        departures=DEPARTURES, outcomes_text=OUTCOMES_TEXT, limits=list(LIMITS_TEXT),
        constants=dict(criterion=CRITERION, pair_min_flies=PAIR_MIN_FLIES, pair_min_entries=PAIR_MIN_ENTRIES,
                       pairs=[list(p) for p in PAIRS], repeat=list(REPEAT), aphe=APHE4,
                       comparisons={k: list(v) for k, v in COMPARISONS.items()}, letter_comparisons=LETTER_COMPARISONS,
                       shared28_reading=SHARED28_READING, model_curve_seed_index=CURVE_SEED_INDEX),
        inventory=dict(summary=inv['summary'], sources=inv['sources'],
                       tables=[f'results/{EXPERIMENT}/inventory_{n}.csv'
                               for n in ('flies', 'odors', 'glomeruli', 'pairs', 'order')]),
        settings=dict(names=list(SETTING_NAMES), family=FAMILY_SETTING, fitted=FITTED_SETTING,
                      params=setting_params_record()),
        pulses=dict(seconds=PULSE_SECONDS, flies_pn_window=list(FLIES_PN_WINDOW), tail=TAIL),
        identity=dict(record=IDENTITY_RECORD, tol=IDENTITY_TOL, e135_r0=E135_R0_RECORD, e135_tol=IDENTITY_E135_TOL,
                      rates_tol=IDENTITY_RATES_TOL, recordings_tol=IDENTITY_RECORDINGS_TOL),
        readable=dict(half_max=READABLE_HALF_MAX, min_odors=READABLE_MIN_ODORS, min_flies=READABLE_MIN_FLIES,
                      order_min=READABLE_ORDER_MIN),
        resampling=dict(n_boot=N_BOOT, seed=SEED, ci=CI),
        open_points=OPEN_POINTS, draft_open_points=len(DRAFT_POINTS), reads_before_lock=list(READS_BEFORE_LOCK),
        holds=("no mushroom-body run, no fit, no search, no input factor, no olfsysm change; Pratyush's hemibrain only "
               "(the family's model, for its ORN, LN and PN layers); nothing from Tom/2p_data or any raw trace"),
        time=_now(), host=_host(), **H.code_commits()))


def setting_params_record() -> Dict[str, dict]:
    """Each setting's PN and LN parameters as the PN stage takes them (`setting_params`), for the lock."""
    return {n: setting_params(n) for n in SETTING_NAMES}


def write_lock() -> dict:
    """The lock (`lock_contents`) to experiments/E200_lock.json and results/.../lock.json, the same bytes. A final
    lock is never rewritten (PermissionError); a draft may be."""
    import json
    import os
    if LOCK_COPY.exists():
        old = json.loads(LOCK_COPY.read_text())
        if old.get('status') == STATUS_FINAL:
            raise PermissionError(f'{LOCK_COPY.name} is final; it is not rewritten')
    rec = lock_contents()
    text = json.dumps(rec, indent=1) + '\n'
    LOCK_COPY.write_text(text)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, lock_path())
    print(f"{LOCK_COPY.name}: {rec['status']}, sha256 {_sha256_file(LOCK_COPY)}, {len(rec['open_points'])} open "
          'points (commit it)', flush=True)
    return rec


def require_lock(final: bool = True, check_git: bool = True) -> dict:
    """The committed lock (PermissionError unless committed without uncommitted changes, the shared copy the same
    bytes and, if `final`, its status final); its sha256 in 'sha256'."""
    import json
    from kcq import stage_readings as R
    if not LOCK_COPY.exists():
        raise PermissionError(f'{LOCK_COPY.name}: no lock yet (--part lock, then commit it)')
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    text = LOCK_COPY.read_text()
    if not lock_path().exists() or lock_path().read_text() != text:
        raise PermissionError(f'{lock_path()} is not {LOCK_COPY.name}')
    lock = json.loads(text)
    if final and lock.get('status') != STATUS_FINAL:
        raise PermissionError(f"{LOCK_COPY.name} is a {lock.get('status')}, with {len(lock.get('open_points') or [])} "
                              'open points: no response value of the diagnostics is read before it is final')
    lock['sha256'] = _sha256_file(LOCK_COPY)
    return lock


# ---------------------------------------------------------------------------
# lock amendment a1 (ruled by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 21:43; applied by hal
# 2026-12-21 21:51; notes/E200_part_i_ruling_planner.md in the shared directory): Part I's check (0) at the ORN
# terminals, and nothing else, written after Part I failed as locked (21:41) and before any run of steps 1 and 2. The
# record is section 2, item 1 of the saved note, word for word, with its placeholders filled as A1_FILLS gives them
# (the spawn stamp from hal's own record, at the planner's request; 'text' is section 1's lock text, A1_TEXT).

A1_NOTE = 'notes/E200_part_i_ruling_planner.md'
A1_NOTE_SHA256 = '62a878b71d159f2cf4e7c8a846b8edee1db508bbc1fc72e8b48a57c5a062ecdb'
A1_TEXT = (
    "Part I, check (0), the ORN terminals, under amendment a1 (both needed). (0a) Megamat's single trials in dF/F "
    "in the pebbled table and in olfdb dataset 1's megamat rows match one to one on fly, glomerulus, odor and "
    "repeat, with none unmatched on either side, and differ by at most 1e-6 dF/F (E134's check of record of the two"
    " files, `check_orn_megamat_vs_pebbled`, its tolerance of 2026-11-24 unchanged). (0b) Megamat's rows read by "
    "this path in megamat's unit equal E134's population of record, no fly or entry missing, with every entry "
    'within 1e-5 of the record relative to its size: |path - record| <= 1e-5 x max(|record|, 1), in trial-noise SD.'
    " The lock's 1e-5 is kept; as locked and coded it was absolute at every entry. The dendrites (1e-9, absolute) "
    'and checks (1) to (3) stand as locked. A failure of Part I under a1, on any check, is outcome (z); no second '
    'amendment of a tolerance is made.')
A1_FILLS: Tuple[Tuple[str, str], ...] = (
    ('"provenance": "(ruled by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 21:50)"',
     '"provenance": "(ruled by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 21:43)"'),
    ('"applied": "by hal 2026-12-21 <TIME>, as returned"', '"applied": "by hal 2026-12-21 21:51, as returned"'),
    ('"sha256": "<sha256 of the saved text>"', f'"sha256": "{A1_NOTE_SHA256}"'),
    ('"the ruling": "planner spawned 2026-12-21 21:50; returned <TIME>"',
     '"the ruling": "planner spawned 2026-12-21 21:43; returned 2026-12-21 21:50"'),
    ('"text": "<the lock\'s text of section 1, as returned>"', f'"text": "{A1_TEXT}"'))
A1_RECORD_TEXT = r'''"amendment_a1": {
 "id": "a1",
 "provenance": "(ruled by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 21:43)",
 "applied": "by hal 2026-12-21 21:51, as returned",
 "note": {"path": "notes/E200_part_i_ruling_planner.md", "sha256": "62a878b71d159f2cf4e7c8a846b8edee1db508bbc1fc72e8b48a57c5a062ecdb"},
 "amends": "Part I's check (0) at the ORN terminals, and nothing else: identity.recordings_tol.orn and the clause 'the ORN terminals ... to 1e-5' of definitions.identity. The dendrites' 1e-9, checks (1) to (3) with their tolerances, step R's record and every other entry of the lock stand as locked",
 "in_view": "Part I's record of 21:41 (identity.json); step R's verdict and the two half-to-half numbers in the Status (0.638, 0.716); megamat's ORN-terminal rows of the two copies, read by the planner (16,188 trials). No diagnostic response value was read by the planner, and no record of step 1, step 2 or the score existed: no setting's error on the diagnostics",
 "written": "after Part I failed as locked (2026-12-21 21:41), before any run of steps 1 and 2 or the score",
 "sequence": {
  "check (0) and its 1e-5 written": "the draft lock d42d9e1, 2026-12-21 20:46, by the code subagent; not one of the 13 open points ruled at 21:05",
  "this lock final": "2b986e9, 2026-12-21 21:36, sha256 3141b56822cce4c9b4d4a0bf98d10bdcf58c0534e0e047c40b6c0395612d61b7",
  "step R": "2026-12-21 21:37, readable",
  "Part I as locked": "2026-12-21 21:41, failed on check (0) at the ORN terminals only",
  "the ruling": "planner spawned 2026-12-21 21:43; returned 2026-12-21 21:50"
 },
 "values": {
  "orn max_abs_diff, trial-noise SD": 4.554823903291094e-05,
  "on an entry of, SD": 23.88,
  "orn max relative difference, |diff| / max(|record|, 1)": 1.95e-06,
  "noise SD of a glomerulus, max relative difference": 1.9e-06,
  "trials matched": "16188 of 16188 (olfdb), 16188 of 16188 (pebbled)",
  "trials max_abs_diff, dF/F": 1.9968846265427942e-07,
  "trials max relative difference": 1.09e-07,
  "an error of the path, smallest largest-difference on megamat's rows, SD": {"two glomeruli of a fly exchanged": 1.53, "one repeat left out of a fly": 2.94, "another fly": 15.6},
  "by": "the planner's count on megamat's rows; identity.json and E134's checks.json are the record"
 },
 "tolerance": {
  "orn": {"trials_dff": 1e-06, "trials_all_matched": true, "entries_relative": 1e-05, "relative_floor_sd": 1.0},
  "pn_dendrite": "as locked (1e-9, absolute)",
  "checks_1_to_3": "as locked"
 },
 "text": "Part I, check (0), the ORN terminals, under amendment a1 (both needed). (0a) Megamat's single trials in dF/F in the pebbled table and in olfdb dataset 1's megamat rows match one to one on fly, glomerulus, odor and repeat, with none unmatched on either side, and differ by at most 1e-6 dF/F (E134's check of record of the two files, `check_orn_megamat_vs_pebbled`, its tolerance of 2026-11-24 unchanged). (0b) Megamat's rows read by this path in megamat's unit equal E134's population of record, no fly or entry missing, with every entry within 1e-5 of the record relative to its size: |path - record| <= 1e-5 x max(|record|, 1), in trial-noise SD. The lock's 1e-5 is kept; as locked and coded it was absolute at every entry. The dendrites (1e-9, absolute) and checks (1) to (3) stand as locked. A failure of Part I under a1, on any check, is outcome (z); no second amendment of a tolerance is made.",
 "verdict_as_locked": {"passed": false, "letter": "z", "words": "check (0) at the ORN terminals: 4.55e-5 trial-noise SD against an absolute 1e-5; every other check passes"},
 "verdict": {"words": "the failure is not an error of the path; Part I is made again in full under a1, and its own record gives the verdict"},
 "reason": "the two copies hold the same trials to single precision; the difference of an entry is the copy's precision carried through the noise unit, in proportion to the entry; an absolute 1e-5 SD is tighter than the record's own identity of the two files (1e-6 dF/F, 7e-5 SD at the smallest unit of 0.0135 dF/F)",
 "no_new_rule": "the lock's 1e-5 is kept and E134's 1e-6 dF/F is of record since 2026-11-24 (4cf2c9f); no reading, bar, threshold, source, setting or letter rule changes",
 "if_values_differ": "where Part I made again returns an as-locked number that differs from the 21:41 record's by more than 1e-9, the files or the path changed between the two: Part I stops and waits for planning",
 "if_it_fails": "a failure under a1, on any check, is outcome (z); no second amendment of a tolerance",
 "marking": "every letter is written '(x) under amendment a1', with 'as locked, Part I failed on check (0) at the ORN terminals and the entry ended at (z)' beside; also the note's title and In brief, the index row and the Summary",
 "may_not": "say that Part I passed as locked, or that the path returns the ORN terminals' record exactly"
}'''
AMENDMENT_A1: Dict[str, object] = json.loads('{' + A1_RECORD_TEXT + '}')['amendment_a1']
A1_ID = 'a1'
A1_KEY = f'amendment_{A1_ID}'
A1_MARK = 'under amendment a1'
# a letter's as-locked verdict (the note's section 2, item 5) and the words beside every letter (a1's 'marking')
A1_AS_LOCKED: Dict[str, str] = dict(letter='z', why='Part I failed on check (0) at the ORN terminals: 4.55e-5 '
                                                    'trial-noise SD against 1e-5')
A1_AS_LOCKED_WORDS = 'as locked, Part I failed on check (0) at the ORN terminals and the entry ended at (z)'
A1_VALUES_TOL = 1e-9                  # a1's 'if_values_differ': an as-locked number of Part I made again
IDENTITY_AS_LOCKED = 'identity_as_locked.json'


def amended_lock_text(old_text: str, amendment: Mapping, previous_sha256: str) -> str:
    """The lock text `old_text` with `amendment` appended (E190's `amended_lock`: every earlier entry byte for byte,
    one 'amendment_<id>' entry with its writing: time, host, commits, the previous lock's sha256); an id used before is
    refused (RuntimeError), and so is a text that would change an earlier entry (E190's `amended_from`)."""
    from experiments import E190_glomerulus_apl_site_fits as M
    rec = M.amended_lock(json.loads(old_text), amendment, previous_sha256)
    text = json.dumps(_js(rec), indent=1) + '\n'
    if not text.startswith(old_text.rstrip()[:-1].rstrip()) or not M.amended_from(text, old_text):
        raise RuntimeError('the amendment would change an earlier entry of the lock')
    return text


def write_amendment(amendment: Mapping) -> dict:
    """An amendment written over the lock (`amended_lock_text`) to experiments/E200_lock.json and results/.../lock.json
    with the same bytes; refused unless both copies hold the same lock before it. Commit the copy."""
    import os
    old_text = LOCK_COPY.read_text()
    if not lock_path().exists() or lock_path().read_text() != old_text:
        raise RuntimeError(f'{lock_path()} is not {LOCK_COPY.name}: not amended')
    text = amended_lock_text(old_text, amendment, _sha256_file(LOCK_COPY))
    LOCK_COPY.write_text(text)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, lock_path())
    return json.loads(text)


def part_amend_a1() -> dict:
    """Amendment a1 (AMENDMENT_A1) written over the committed final lock, once (refused where the lock holds it); then
    commit experiments/E200_lock.json before Part I is made again."""
    lock = require_lock(final=True)
    if A1_KEY in lock:
        raise RuntimeError('amendment a1 is in the lock already')
    rec = write_amendment(AMENDMENT_A1)
    print(f"{LABEL}: amendment a1 written to {LOCK_COPY} and {lock_path()} (sha256 {_sha256_file(LOCK_COPY)}, over "
          f"{rec[A1_KEY]['writing']['previous_lock_sha256']}); commit {LOCK_COPY.name} before Part I", flush=True)
    return rec


# ---------------------------------------------------------------------------
# the recordings (after the lock)

UNIT_OWN, UNIT_MEGAMAT, UNIT_BOTH = 'own', 'megamat', 'both'
UNIT_RULES: Tuple[str, ...] = (UNIT_OWN, UNIT_MEGAMAT, UNIT_BOTH)
CRITERION = 2.0                  # E134's glomerulus stages' criterion, trial-noise SD (D.CRITERIA)
PAIRS: Tuple[Tuple[str, float, float], ...] = (('2h', -6.0, -3.0), ('t2h', -6.0, -3.0), ('2-but', -6.0, -3.0),
                                               ('1-6ol', -6.0, -3.0), ('va', -4.0, -3.0))
REPEAT: Tuple[str, float] = ('ms', -3.0)
DIAG_ONLY_ORN: Tuple[str, ...] = ('aphe @ -5', 'CO2 @ 0')
# reading (iii) (ruling 7): the flies an entry needs at each stage, and the entries an error needs
PAIR_MIN_FLIES: Dict[str, int] = {'pn_dendrite': 4, 'orn': 5}
PAIR_MIN_ENTRIES = 8
# the 28 shared beside the reading of record (ruling 6; kcq.stage_readings' alternative reading of the dendrites)
SHARED28_READING = 'curve_noise_shared28'
# the seed index of the model's values after reading (ii)'s curve, without noise (reading (iii), (e))
CURVE_SEED_INDEX = 0


def stimulus_name(panel: str, label: str) -> str:
    """A stimulus's name in this experiment's tables: megamat's by its abbreviation (as E134's populations name it),
    a diagnostic by its full label ('2h @ -6'), so that the panels' names never collide."""
    return parse_label(label)[0] if panel == MEGAMAT else str(label)


def diag_stimuli(lock: Optional[Mapping] = None) -> List[str]:
    """The 24 diagnostic stimuli both stages hold (the lock's inventory; the inventory file before the lock)."""
    import json
    if lock is None:
        f = out_dir() / 'inventory.json'
        summ = json.loads(f.read_text())['summary']
    else:
        summ = lock['inventory']['summary']
    return list(summ[f'{DIAG}_both_stages'])


def megamat_stimuli() -> List[str]:
    from data_prep import stage_population_data as D
    return list(D.MEGAMAT_ODORS)


def trials_long(kind: str, panel: str, table: Optional[pd.DataFrame] = None) -> pd.DataFrame:
    """The single trials of one panel of the sent_to_remy table `kind` (odor2 'solvent', no pairs), in dF/F: long rows
    fly, unit, odor (`stimulus_name`), repeat, value. Without a planted `table` it refuses before the lock is final
    (`require_lock`): no response value of the diagnostics is read before."""
    if table is None:
        require_lock(final=True)
        table = pd.read_pickle(sent_to_remy_copy(kind))
    m = table.loc[panel]
    keep = (m.index.get_level_values('odor2') == 'solvent') & ~np.asarray(m.index.get_level_values('is_pair'), bool)
    m = m[keep].droplevel(['is_pair', 'odor2'])
    st = m.stack(level=list(range(m.columns.nlevels)), future_stack=True).dropna()
    st.name = 'value'
    d = st.reset_index()
    return pd.DataFrame(dict(fly=[_fly_label(a, b) for a, b in zip(d['date'], d['fly_num'])],
                             unit=d['roi'].astype(str).to_numpy(),
                             odor=[stimulus_name(panel, o) for o in d['odor1']],
                             repeat=d['repeat'].astype(int).to_numpy(), value=d['value'].astype(float).to_numpy()))


def unit_sds(long: pd.DataFrame, odors: Sequence[str]) -> pd.Series:
    """E134's trial-noise SD of each fly's unit over the trials of `odors` (data_prep's `robust_trial_sd`), indexed
    (fly, unit); units without a finite positive SD are left out."""
    from data_prep import stage_population_data as D
    out = {}
    for fly, sub in long[long.odor.isin(list(odors))].groupby('fly', sort=True):
        X, units = D.trials_from_long(sub, list(odors))
        sd = D.robust_trial_sd(X)
        for u, v in zip(units, sd):
            if np.isfinite(v) and v > 0:
                out[(fly, str(u))] = float(v)
    return pd.Series(out, dtype=float).rename_axis(['fly', 'unit'])


def population_from(stage: str, panel: str, long: pd.DataFrame, odors: Sequence[str], sd: pd.Series,
                    criterion: float = CRITERION):
    """A `D.Population` (stage, `panel`, 'wild_type') of the trials `long` (dF/F) over `sd` (per fly and unit): per fly
    units x `odors` of trial means and the single trials, in trial-noise units, units without an SD left out."""
    from data_prep import stage_population_data as D
    d = long[long.odor.isin(list(odors))]
    key = list(zip(d.fly, d.unit))
    sdv = sd.reindex(pd.MultiIndex.from_tuples(key, names=['fly', 'unit'])).to_numpy(dtype=float)
    d = d.assign(value=d.value.to_numpy(dtype=float) / sdv)
    d = d[np.isfinite(d.value)]
    tables, trials = {}, {}
    for fly in sorted(d.fly.unique()):
        sub = d[d.fly == fly]
        units = list(pd.unique(sub.unit))
        t = sub.groupby(['unit', 'odor'], sort=False).value.mean().unstack('odor').reindex(index=units,
                                                                                         columns=list(odors))
        t.columns.name, t.index.name = 'odor', 'unit'
        tables[fly] = t.astype(float)
        trials[fly] = sub.pivot_table(index='unit', columns=['odor', 'repeat'], values='value',
                                      aggfunc='first').reindex(index=units)
    return D.Population(stage=stage, panel=panel, cohort='wild_type', odors=tuple(odors), flies=tuple(tables),
                        tables=tables, criterion=float(criterion), units=D.UNITS_TRIAL, graded=True, trials=trials,
                        has_trials=True, unit_kind=D.UNIT_KIND[stage], named_units=D.NAMED_UNITS[stage],
                        recording_site=D.RECORDING_SITE[stage], window={}, exclusions=[], files=[],
                        notes=[f'E200: {panel} in trial-noise units'])


def recorded_population(stage: str, panels: Sequence[str], unit: str, diag: Sequence[str],
                        tables: Optional[Mapping[str, pd.DataFrame]] = None, read: Optional[Sequence[str]] = None):
    """One stage's recorded population on the stimuli of `panels` (megamat's 17 and / or the diagnostics `diag`) in
    one of UNIT_RULES (ruling 1): 'own' each panel's trials' SD (one panel only), 'megamat' megamat's SD of
    record for every row, 'both' one SD over both panels' trials; with `read`, kept to those stimuli after the unit is
    set (`subset_stimuli`: a reading without a stimulus keeps the reading's unit). `tables` planted sent_to_remy
    tables by kind (tests)."""
    if read is not None:
        return subset_stimuli(recorded_population(stage, panels, unit, diag, tables), read)
    kind = KINDS[stage]
    t = None if tables is None else tables[kind]
    longs = {pn: trials_long(kind, pn, t) for pn in (MEGAMAT, DIAG)}
    longs[DIAG] = longs[DIAG][longs[DIAG].odor.isin(list(diag))]
    want = {MEGAMAT: megamat_stimuli(), DIAG: list(diag)}
    odors = [o for pn in panels for o in want[pn]]
    long = pd.concat([longs[pn] for pn in panels], ignore_index=True)
    if unit == UNIT_OWN:
        if len(panels) != 1:
            raise ValueError("unit 'own' reads one panel")
        sd = unit_sds(longs[panels[0]], want[panels[0]])
    elif unit == UNIT_MEGAMAT:
        sd = unit_sds(longs[MEGAMAT], want[MEGAMAT])
    elif unit == UNIT_BOTH:
        sd = unit_sds(pd.concat(list(longs.values()), ignore_index=True), want[MEGAMAT] + want[DIAG])
    else:
        raise ValueError(f'{unit=}')
    name = '+'.join(panels)
    return population_from(stage, name, long, odors, sd)


def subset_stimuli(pop, odors: Sequence[str]):
    """A recorded population kept to `odors` (in that order; each must be one of its stimuli): tables and single
    trials, everything else kept."""
    import dataclasses
    miss = [o for o in odors if o not in set(pop.odors)]
    if miss:
        raise KeyError(f'stimuli not in the population: {miss}')
    od = list(odors)
    tables = {f: t.reindex(columns=od) for f, t in pop.tables.items()}
    trials = None
    if pop.trials is not None:
        trials = {f: t.loc[:, t.columns.get_level_values(0).isin(od)] for f, t in pop.trials.items()}
    return dataclasses.replace(pop, odors=tuple(od), tables=tables, trials=trials)


def restrict_units(pop, glomeruli: Sequence[str]):
    """A recorded population with each fly's table (and single trials) kept to the units of `glomeruli` it has."""
    import dataclasses
    keep = set(str(g) for g in glomeruli)
    tables = {f: t.loc[[g for g in t.index if str(g) in keep]] for f, t in pop.tables.items()}
    trials = None
    if pop.trials is not None:
        trials = {f: t.loc[[g for g in t.index if str(g) in keep]] for f, t in pop.trials.items()}
    return dataclasses.replace(pop, tables=tables, trials=trials)


def every_fly_stimuli(pop, odors: Sequence[str]) -> List[str]:
    """The stimuli of `odors` every fly of `pop` was given (a finite trial mean in some unit), in `odors`' order."""
    return [o for o in odors if all(o in t.columns and np.isfinite(t[o].to_numpy(dtype=float)).any()
                                    for t in pop.tables.values())]


def every_fly_glomeruli(pop, within: Optional[Sequence[str]] = None) -> List[str]:
    """The glomeruli every fly of `pop` has (a finite value for some stimulus), within `within`, sorted
    (kcq.stage_readings' `driver_glomeruli`, rule 'every_fly')."""
    from kcq import stage_readings as R
    return R.driver_glomeruli(pop.stage, None, 'every_fly', flies=pop, model_glomeruli=within)


def readings_spec(diag: Sequence[str], units: Optional[Mapping[str, str]] = None) -> Dict[str, dict]:
    """The readings (i) and (ii) with their stimuli, panels and units (ruling 1 by default: (i) the diagnostics' own
    unit, (ii) megamat's)."""
    u = dict(i=UNIT_OWN, ii=UNIT_MEGAMAT)
    u.update(units or {})
    return dict(i=dict(panels=[DIAG], odors=list(diag), unit=u['i']),
                ii=dict(panels=[MEGAMAT, DIAG], odors=megamat_stimuli() + list(diag), unit=u['ii']))


# ---------------------------------------------------------------------------
# the flies' side: references, halves, floors, the no-step yardstick (E136's and E134's conventions)

def reference_of(pop, odors: Sequence[str], half: Optional[Sequence[str]] = None, parts=None):
    """E136's `Flies.reference` on a population: all flies' parts on the odors they all have (E134's
    `fly_side_read`), breadth by E134's `breadth_edges`, kept to `half`'s flies with all flies' one-fly units."""
    from experiments import E134_population_baseline as B
    from kcq import population_fit as P
    fp, have = B.fly_side_read(pop)
    od = [o for o in odors if o in set(have)]
    ref = P.fly_reference(fp, od, B.breadth_edges(len(od)), parts=parts)
    if half is not None:
        ref = P.subset_reference(ref, list(half), keep_units=True)
    return ref


def half_to_half(pop, halves: Mapping[str, Sequence[str]], odors: Sequence[str]) -> Dict[str, dict]:
    """One half's mean views as the prediction of the other, both directions, in all flies' one-fly units (E136's
    `yardsticks` 'half_to_half'): per direction '<a>-><b>' the score's error, its views and its parts."""
    from kcq import population_fit as P
    names = list(halves)
    out = {}
    for a, b in ((names[0], names[1]), (names[1], names[0])):
        ra, rb = reference_of(pop, odors, halves[a]), reference_of(pop, odors, halves[b])
        sc = P.score_views(dict(ra.mean), rb)
        out[f'{a}->{b}'] = dict(error=float(sc.error), strength=float(sc.views.get('strength', np.nan)),
                                matrix=float(sc.views.get('matrix', np.nan)), views=dict(sc.views))
    return out


def responding_flies(pop, odors: Sequence[str], glomeruli: Optional[Sequence[str]] = None) -> pd.Series:
    """Per stimulus, the number of flies in which at least one of the fly's glomeruli (among `glomeruli` if given:
    ruling 5's 28 shared) has a trial mean above the criterion."""
    keep = None if glomeruli is None else set(str(g) for g in glomeruli)
    out = {}
    for o in odors:
        n = 0
        for t in pop.tables.values():
            if o not in t.columns:
                continue
            x = t[o] if keep is None else t[o][[str(g) in keep for g in t.index]]
            if (x.to_numpy(dtype=float) > float(pop.criterion)).any():
                n += 1
        out[o] = n
    return pd.Series(out, dtype=int)


def floor_of(pop, odors: Sequence[str], n_boot: int = N_BOOT, seed: int = SEED) -> dict:
    """The floor (a resampled set of the flies against the measured set, kcq.population_fit's `floor`), its mean
    error, strength and matrix views."""
    from kcq import population_fit as P
    m = P.floor(reference_of(pop, odors), n_boot=n_boot, seed=seed).mean()
    return dict(error=float(m.get('error', np.nan)), strength=float(m.get('view_strength', np.nan)),
                matrix=float(m.get('view_matrix', np.nan)))


def readable(half_errors: Sequence[float], n_responding: int, order_agreement: Optional[float] = None) -> dict:
    """The entry's "readable": every half-as-prediction error under READABLE_HALF_MAX (ruling 4: both directions),
    at least READABLE_MIN_ODORS responding stimuli, and, once step 1 is run, the halves' order of the settings at
    READABLE_ORDER_MIN or more (ruling 3: read per reading at step 1, not part of step R's stop rule)."""
    halves_ok = bool(len(half_errors) > 0 and all(np.isfinite(e) and e < READABLE_HALF_MAX for e in half_errors))
    odors_ok = bool(n_responding >= READABLE_MIN_ODORS)
    order_ok = None if order_agreement is None else bool(np.isfinite(order_agreement)
                                                         and order_agreement >= READABLE_ORDER_MIN)
    step_r = halves_ok and odors_ok
    return dict(halves=halves_ok, odors=odors_ok, order=order_ok, step_r=step_r,
                readable=bool(step_r and (order_ok is None or order_ok)))


def no_step(orn_pop, pn_pop, odors: Sequence[str], half: Optional[Sequence[str]] = None,
            glomeruli: Optional[Sequence[str]] = None) -> dict:
    """The no-step yardstick: the ORN terminals' flies' mean views as the prediction of the dendrite flies (all, or
    `half`), in the dendrites' one-fly units (`P.no_step_score`), on `odors`, which must be stimuli every ORN fly was
    given (ruling 10: megamat's 15 and the 22 diagnostics; ValueError otherwise, as `P.no_step_score` raises), the ORN
    flies kept to `glomeruli` (ruling 6: the 28 shared; None, E134's way, each ORN fly on all its own glomeruli)."""
    from experiments import E134_population_baseline as B
    from kcq import population_fit as P
    have = set(every_fly_stimuli(orn_pop, odors))
    lack = [o for o in odors if o not in have]
    if lack:
        raise ValueError(f'some ORN flies lack {lack}: the no-step yardstick reads the stimuli every ORN fly was given')
    up = orn_pop if glomeruli is None else restrict_units(orn_pop, glomeruli)
    fu, _ = B.fly_side_read(up)
    sc = P.no_step_score(fu, reference_of(pn_pop, odors, half))
    return dict(error=float(sc.error), strength=float(sc.views.get('strength', np.nan)),
                matrix=float(sc.views.get('matrix', np.nan)))


def _split(reading: str) -> Tuple[str, str]:
    """'ii_noaphe' -> ('ii', '_noaphe'); 'i' -> ('i', '')."""
    b, _, rest = reading.partition('_')
    return b, ('_' + rest if rest else '')


def step_r_record(pops: Mapping[str, Mapping[str, object]], halves: Mapping[str, Mapping[str, Sequence[str]]],
                  odors: Mapping[str, Mapping[str, Sequence[str]]], glomeruli: Mapping[str, Mapping[str, Sequence[str]]],
                  n_boot: int = N_BOOT, seed: int = SEED) -> dict:
    """Step R from populations: per stage and reading, the floor, the halves (`half_to_half`), the responding stimuli
    and `readable`; the dendrites' reading (i) decides.

    Args:
        pops: stage -> reading ('i', 'ii'; beside '<r>_noaphe') -> the recorded population on the reading's stimuli
            (reading (i)'s in the diagnostics' own unit, (ii)'s in megamat's).
        halves: stage -> {'fit': flies, 'held': flies}.
        odors: stage -> reading -> the stimuli read (the ORN terminals' those every ORN fly was given, ruling 10).
        glomeruli: stage -> {'shared28': the 28 shared, 'every_fly': the stage's every-fly glomeruli}. The count of
            responding flies is made on reading (i)'s population (its own unit) for every reading with the same
            stimuli: among the 28 shared it decides (ruling 5); on all the fly's glomeruli and on the every-fly ones
            beside.
    """
    out = {}
    meg = set(megamat_stimuli())
    for st, by in pops.items():
        n_fl = len(by['i'].flies)
        need = READABLE_MIN_FLIES if st == 'pn_dendrite' else int(np.ceil(READABLE_MIN_FLIES / 7.0 * n_fl))
        counts = {}
        for rd, pop in by.items():
            b, sfx = _split(rd)
            if b == 'i':
                od = [o for o in odors[st][rd] if o not in meg]
                counts[sfx] = {k: responding_flies(pop, od, None if k == 'all' else glomeruli[st][k])
                               for k in ('shared28', 'all', 'every_fly')}
        out[st] = {}
        for rd, pop in by.items():
            _, sfx = _split(rd)
            hh = half_to_half(pop, halves[st], odors[st][rd])
            c = counts[sfx]
            n_resp = {k: int((v >= need).sum()) for k, v in c.items()}
            out[st][rd] = dict(floor=floor_of(pop, odors[st][rd], n_boot, seed), halves=hh,
                               responding={k: v.to_dict() for k, v in c.items()}, min_flies=need,
                               n_responding=n_resp, n_stimuli=len(odors[st][rd]),
                               readable=readable([d['strength'] for d in hh.values()], n_resp['shared28']))
    dec = out.get('pn_dendrite', {}).get('i', {}).get('readable', {})
    out['verdict'] = dict(step_r=bool(dec.get('step_r', False)), decides="the dendrites' reading (i)",
                          halves=dec.get('halves'), odors=dec.get('odors'),
                          outcome=None if dec.get('step_r', False) else 'z')
    return out


def orn_every_stimuli(lock: Mapping, diag: Sequence[str]) -> Dict[str, List[str]]:
    """The stimuli every ORN fly was given (the lock's inventory, ruling 10), per reading: 'i' the diagnostics' 22,
    'ii' megamat's 15 then the 22."""
    s = lock['inventory']['summary']['orn_every_fly_stimuli']
    d = [x for x in diag if x in set(s[DIAG])]
    return dict(i=d, ii=[x for x in megamat_stimuli() if x in set(s[MEGAMAT])] + d)


def step_r_inputs(lock: Mapping, tables: Optional[Mapping[str, pd.DataFrame]] = None
                  ) -> Tuple[Dict[str, Dict[str, object]], Dict[str, Dict[str, List[str]]]]:
    """Step R's populations and stimuli per stage and reading (`step_r_record`'s `pops` and `odors`): the dendrites
    on (i) the 24 diagnostics, (ii) megamat's 17 and the 24, and both without aphe @ -4 beside; the ORN terminals on
    the stimuli every ORN fly was given (22, 37; aphe @ -4 is not among them)."""
    diag = diag_stimuli(lock)
    meg = megamat_stimuli()
    na = [x for x in diag if x != APHE4]
    orn = orn_every_stimuli(lock, diag)
    pops, odors = {}, {}
    for st in KINDS:
        full = {'i': recorded_population(st, [DIAG], UNIT_OWN, diag, tables),
                'ii': recorded_population(st, [MEGAMAT, DIAG], UNIT_MEGAMAT, diag, tables)}
        od = (dict(i=list(diag), ii=meg + list(diag), i_noaphe=na, ii_noaphe=meg + na) if st == 'pn_dendrite'
              else dict(i=orn['i'], ii=orn['ii']))
        pops[st] = {rd: subset_stimuli(full[_split(rd)[0]], o) for rd, o in od.items()}
        odors[st] = od
    return pops, odors


def part_readability(tables: Optional[Mapping[str, pd.DataFrame]] = None) -> dict:
    """Step R on the diagnostics at both stages (no model), under the final lock: readability.json. Not readable at
    the dendrites: outcome (z), the entry ends."""
    lock = require_lock(final=True)
    summ = lock['inventory']['summary']
    pops, odors = step_r_inputs(lock, tables)
    gl = {st: dict(shared28=list(summ['shared28']), every_fly=list(summ['every_fly'][st])) for st in KINDS}
    rec = step_r_record(pops, summ['halves'], odors, gl)
    rec.update(lock_sha256=lock['sha256'], time=_now(), host=_host(), **H.code_commits())
    _write_json(out_dir() / 'readability.json', rec)
    v = rec['verdict']
    print(f"{LABEL} step R: {'readable' if v['step_r'] else 'not readable: outcome (z)'} (halves {v['halves']}, "
          f"responding stimuli {v['odors']})", flush=True)
    return rec


# ---------------------------------------------------------------------------
# the model's input, the settings and the PN stage alone

def diagnostic_input(labels: Sequence[str]) -> pd.DataFrame:
    """The model's input for the diagnostics by E98's path: the megamat session's 'glomeruli_diagnostics' columns of
    olfsysm's megamat_mean_est_spike_deltas.csv (E100's `session_inputs`) on the lab input's 36 glomeruli, columns
    named by label; a stimulus without a column raises (none lacks one: the inventory)."""
    from experiments import E100_apl_weak_odors as E100
    s = E100.session_inputs(('megamat',))['megamat']
    gl = [str(g) for g in H.apl16_orn_deltas().index]
    miss = [x for x in labels if (DIAG, x) not in s.columns]
    if miss:
        raise RuntimeError(f"E98's path has no input for {miss}")
    out = pd.DataFrame({x: s[(DIAG, x)].reindex(gl).to_numpy(dtype=float) for x in labels}, index=gl)
    out.index.name = 'glomerulus'
    if out.isna().any().any():
        raise RuntimeError("E98's path: NaN in the diagnostics' input")
    return out


def megamat_input() -> pd.DataFrame:
    """E107's `panel_input('megamat')` with its columns named by abbreviation (the model's megamat input of record)."""
    from experiments import E107_validation2_panel as E107
    m = E107.panel_input('megamat').astype(float)
    m.columns = [H.odor_abbrev(c) for c in m.columns]
    return m


def combined_input(diag: Sequence[str]) -> pd.DataFrame:
    """Megamat's 17 and the diagnostics on the 36 glomeruli, one input (`stimulus_name`s as columns)."""
    m = megamat_input()
    d = diagnostic_input(diag).reindex(m.index)
    return pd.concat([m, d], axis='columns')


def e135_all_fit() -> dict:
    """E135's rungs fitted to all 7 dendrite flies and all 17 megamat odors (step1_fits.json 'all_flies'/'all')."""
    import json
    return json.loads((H.results_dir('E135_antennal_lobe_dendrites') / 'step1_fits.json').read_text())['all_flies']['all']


def setting_params(name: str) -> dict:
    """A setting's parameters for E135's `PNStage.run`: 'params' (global parameters overriding the family's) and
    'terms' (E135's `Terms.as_dict`, or None), with 'source'."""
    from experiments import E174_pn_gain_ladder as E174
    import re
    if name in ('R1', 'R3'):
        f = e135_all_fit()
        params = {k: float(v) for k, v in f['R1'].items()}
        terms = None if name == 'R1' else dict(gains={k: float(v) for k, v in f['R3']['gains'].items()},
                                               laterals=[[g, q, float(w)] for g, q, w in f['R3']['laterals']])
        return dict(params=params, terms=terms, source="E135's step1_fits.json all_flies/all " + name)
    if name == FITTED_SETTING:
        lab = E174.setting_labels('A1')
        return dict(params=dict(pn_inhadd=float(lab['pn_inhadd_cell']), pn_inhsc=float(lab['pn_inhsc_cell'])),
                    terms=None, source="E136's A1 at its classed point (E174's setting_labels('A1'))")
    m = re.fullmatch(r'a([0-9.]+)(?:_g([0-9.]+))?', name)
    if not m or name not in SETTING_NAMES:
        raise ValueError(f'{name=}')
    term = 31.4088 if m.group(1) == '31.4' else float(m.group(1))
    gain = float(m.group(2) or 1.0)
    kws = E174.Cell('F', term, gain).pn_kws()
    return dict(params={k: float(v) for k, v in kws.items()}, terms=None,
                source=f"E174's Cell('F', {term:g}, {gain:g}).pn_kws() (E77's inhsc_for x the gain)")


def base_stage(diag: Sequence[str]):
    """The family's PN stage (E135's `family_stage('megamat', 'real')`, checked against olfsysm) on the combined
    input (E135's `stage_on_input`): (the stage, family_stage's info)."""
    from experiments import E135_antennal_lobe_dendrites as E135
    stage, info = E135.family_stage('megamat', 'real', purpose='E200')
    return E135.stage_on_input(stage, combined_input(diag)), info


def pulse_params(sp, pulse: str):
    """The layers' parameters at a pulse: the half-second's as built; megamat's 3 s pulse (E175's `timing_kws`: the
    stimulus to 3 s, the simulation to 3.25 s)."""
    import dataclasses
    if pulse == HALF_SECOND:
        return sp
    sec = PULSE_SECONDS[pulse]
    return dataclasses.replace(sp, stim_end=float(sec), end=float(sec) + TAIL)


def stage_rates(stage, name: str, pulse: str, chunk: int = 12) -> pd.DataFrame:
    """A setting's PN stage alone: the evoked rates (the stage's glomeruli x stimuli, Hz) in the dendrites' reading
    of record: at the half-second pulse E135's 'stage' reading (`PNStage.run`); at 3 s the mean over FLIES_PN_WINDOW
    (closed, E90's `_windows`, as E175's `window_means`) minus the settled pre-odor mean (E135's 'stage' pre window),
    odors in chunks of `chunk`."""
    from experiments import E135_antennal_lobe_dendrites as E135
    from experiments import E90_model_stages as E90
    p = setting_params(name)
    terms = None if p['terms'] is None else E135.Terms.from_dict(p['terms'])
    if pulse == HALF_SECOND:
        return stage.run(p['params'], terms)
    sp = pulse_params(stage.sp.with_global(p['params']), pulse)
    st = E135.PNStage(stage.delta, pd.Series(stage.spont, index=stage.glomeruli), sp)
    t = E135.step_times(sp)
    win = E90._windows(t, FLIES_PN_WINDOW)['win']
    _, pre = E135.windows(sp, 'stage')
    M = None if terms is None else terms.matrix(stage.glomeruli)
    home = None if terms is None else np.arange(len(stage.glomeruli))
    cols = []
    for k in range(0, len(st.odors), int(chunk)):
        d = st.delta.iloc[:, k:k + int(chunk)].to_numpy(dtype=float)
        orn = E135.orn_layer(sp, st.spont, d)
        inhA, inhB = E135.ln_layer(sp, orn)
        full = E135.pn_layer(sp, st.spont, orn, inhA, inhB, M, home, full=True)      # odors x PNs x steps
        cols.append((full[:, :, win].mean(axis=2) - full[:, :, pre].mean(axis=2)).T)
        del full, orn
    return pd.DataFrame(np.concatenate(cols, axis=1), index=stage.glomeruli, columns=st.odors)


# ---------------------------------------------------------------------------
# reading a model table against one half (E136's reading of a run's PN dendrites)

def read_table(U: pd.DataFrame, half_pop, ref, odors: Sequence[str], seed_index: int, reading=None,
               curve_only: bool = False):
    """A table of PN rates (glomeruli x stimuli) read as the PN dendrites' reading of record reads a run against one
    half (kcq.stage_readings' `read_stage` steps: the reading's glomeruli from the half's flies within the model's,
    the curve set on the table's pooled values against the half's, the half's noise and criterion, seed index
    `seed_index`) and scored against `ref` (`P.score`). With `curve_only` the values after the curve (no noise) are
    returned instead."""
    from kcq import population_fit as P
    from kcq import stage_readings as R
    reading = R.DEFAULT_READINGS['pn_dendrite'] if reading is None else reading
    gl = R.driver_glomeruli('pn_dendrite', None, reading.glomeruli, flies=half_pop,
                            model_glomeruli=[str(g) for g in U.index])
    X = U.copy()
    X.index = X.index.astype(str)
    X = R.sample_driver_glomeruli(X.reindex(columns=list(odors)), gl)
    curve = R.set_curve(R.pooled_values([X]), half_pop, list(odors), reading, seed_index)
    if curve_only:
        return R.apply_curve(X, curve)
    pop, _, _ = R.finish_population(X, 'pn_dendrite', 'on', reading, curve, half_pop, list(odors), seed_index, 'model')
    return P.score(pop, ref)


class Sides:
    """The dendrite flies of one reading as E136's `Flies` gives a loss: per half ('fit', 'held', and None for all)
    the half's population (its curve, noise and criterion) and the reference (all flies' parts kept to the half, all
    flies' units); the model read by `reading` (kcq.stage_readings' `Reading`; default the dendrites' reading of
    record, 'every_fly'; ruling 6's 28: `reading_of('shared28')`)."""

    def __init__(self, pop, halves: Mapping[str, Sequence[str]], odors: Sequence[str], reading=None):
        from kcq import stage_readings as R
        self.pop, self.odors = pop, list(odors)
        self.reading = reading
        self.halves = {h: list(v) for h, v in halves.items()}
        self.pops = {h: R.subset_flies(pop, v) for h, v in self.halves.items()}
        self.pops[None] = pop
        self.refs = {h: reference_of(pop, odors, v) for h, v in self.halves.items()}
        self.refs[None] = reference_of(pop, odors)
        self.odors = list(self.refs[None].odors)

    def score(self, U: pd.DataFrame, half: Optional[str], seed_index: int):
        return read_table(U, self.pops[half], self.refs[half], self.odors, seed_index, reading=self.reading)


def reading_of(glomeruli: str = 'every_fly'):
    """The dendrites' reading of record ('every_fly', E134's DEFAULT_READINGS) or, ruling 6's beside, the same on
    E90's 28 shared ('shared28': kcq.stage_readings' 'curve_noise_shared28')."""
    from kcq import stage_readings as R
    if glomeruli == 'every_fly':
        return R.DEFAULT_READINGS['pn_dendrite']
    if glomeruli == 'shared28':
        return R.reading_by_name('pn_dendrite', SHARED28_READING)
    raise ValueError(f'{glomeruli=}')


def table_errors(U: pd.DataFrame, sides: Sides, seeds: Sequence[int], halves: Sequence[Optional[str]] = ('fit', 'held'),
                 views: Sequence[str] = ('strength', 'matrix')) -> Dict[str, Dict[str, float]]:
    """A table's errors per half (and None: all flies), each the mean over `seeds` (the T wirings' seed indices) of
    the view's error: {half: {view: error, 'error': the population error}}."""
    out = {}
    for h in halves:
        rows = [sides.score(U, h, s) for s in seeds]
        rec = {v: float(np.mean([r.views.get(v, np.nan) for r in rows])) for v in views}
        rec['error'] = float(np.mean([r.error for r in rows]))
        out['all' if h is None else h] = rec
    return out


def t_seeds() -> List[int]:
    """The T wirings' seed indices (their positions in E136's WIRINGS: P3, P4, M2, M3)."""
    from experiments import E136_stage_population_fit as E136
    return [list(E136.WIRINGS).index(w) for w in E136.T_WIRINGS]


# ---------------------------------------------------------------------------
# "nearer", the spread and the order of the settings

def nearer(err_a: Mapping[str, float], err_b: Mapping[str, float], spread: Mapping[str, float],
           halves: Sequence[str] = ('fit', 'held')) -> str:
    """The entry's "nearer" (ruling 11: each half's own bar, `bar_of`): 'a' if a's error is lower than b's by
    more than the spread against both halves, 'b' likewise, 'tie' if within the spread against both ("not told
    apart"), else 'near_tie' (the halves disagree; it turns no letter)."""
    sides = []
    for h in halves:
        d = float(err_b[h]) - float(err_a[h])
        s = float(spread[h])
        sides.append('a' if d > s else 'b' if d < -s else 'tie')
    if all(x == 'a' for x in sides):
        return 'a'
    if all(x == 'b' for x in sides):
        return 'b'
    if all(x == 'tie' for x in sides):
        return 'tie'
    return 'near_tie'


def spread_of(errors: Mapping[str, Mapping[str, float]], view: str = 'strength',
              halves: Sequence[str] = ('fit', 'held')) -> Dict[str, float]:
    """The SD (ddof 1) over model flies of their errors per half: `errors` {fly: {half: {view: e}}}."""
    return {h: float(np.std([errors[f][h][view] for f in errors], ddof=1)) for h in halves}


def strength_of(err: Mapping[str, Mapping[str, float]], view: str = 'strength',
                halves: Sequence[str] = ('fit', 'held')) -> Dict[str, float]:
    """A table's errors per half on one view (`table_errors`' {half: {view: e}} -> {half: e}), as `nearer` takes
    them."""
    return {h: float(err[h][view]) for h in halves}


def bar_of(spread_reading: Mapping[str, float], spread_megamat: Mapping[str, float]) -> Dict[str, float]:
    """Ruling 2's bar per half (ruling 11: each half's own): the larger of the reading's SD over the nine model flies
    and the same SD on megamat's 17 alone by this path (a side that is not a number is passed over)."""
    out = {}
    for h, a in spread_reading.items():
        v = [x for x in (a, spread_megamat.get(h, np.nan)) if x is not None and np.isfinite(x)]
        out[h] = float(max(v)) if v else np.nan
    return out


def with_shared28(near_record: str, near_28: Optional[str]) -> str:
    """Ruling 6: a comparison the 28 shared reverse ('a' on the 28 where the reading of record gives 'b', or the
    reverse) is a near-tie, which turns no letter; otherwise the reading of record's verdict."""
    return 'near_tie' if {near_record, near_28} == {'a', 'b'} else near_record


def order_agreement(errs: Mapping[str, Mapping[str, Mapping[str, float]]], view: str = 'strength') -> float:
    """Ruling 3 (the entry's rule 2): Spearman's ρ over the settings between each setting's strength error against
    the fit half and against the held-out half (`errs` {setting: {half: {view: e}}})."""
    from scipy.stats import spearmanr
    names = list(errs)
    a = [errs[n]['fit'][view] for n in names]
    b = [errs[n]['held'][view] for n in names]
    return float(spearmanr(a, b).correlation)


# ---------------------------------------------------------------------------
# reading (iii), step 2's ratio and the ms check

PAIR_FLY_COLUMNS = ['fly', 'odor', 'glomerulus', 'low', 'high', 'read', 'ratio']


def pair_flies(pop, glomeruli: Sequence[str], pairs=PAIRS, criterion: Optional[float] = None) -> pd.DataFrame:
    """Reading (iii)'s values per fly (ruling 7): for each pair and each glomerulus of `glomeruli` the fly has with a
    finite high value, rows fly, odor, glomerulus, low, high (trial means in the population's unit), 'read' (the
    fly's own high value above the criterion and its low value finite) and ratio (low over high where read). `pop`
    holds both panels (reading (ii)'s population: the high concentration is megamat's stimulus)."""
    crit = float(pop.criterion if criterion is None else criterion)
    rows = []
    for fly, t in pop.tables.items():
        for o, lo, _ in pairs:
            low = f'{o} @ {lo:g}'
            if low not in t.columns or o not in t.columns:
                continue
            for g in glomeruli:
                if g not in t.index:
                    continue
                a, b = float(t.loc[g, low]), float(t.loc[g, o])
                if not np.isfinite(b):
                    continue
                read = bool(np.isfinite(a) and b > crit)
                rows.append(dict(fly=fly, odor=o, glomerulus=g, low=a, high=b, read=read,
                                 ratio=a / b if read else np.nan))
    return pd.DataFrame(rows, columns=PAIR_FLY_COLUMNS)


def pair_entries(per_stage: Mapping[str, pd.DataFrame], min_flies: Mapping[str, int] = PAIR_MIN_FLIES,
                 criterion: float = CRITERION) -> pd.DataFrame:
    """Reading (iii)'s entries (ruling 7), indexed (odor, glomerulus): per stage of `per_stage` (stage ->
    `pair_flies`) the flies' mean high value ('mean_high_<stage>'), the flies that read the entry ('n_read_<stage>')
    and their mean ratio ('mean_ratio_<stage>'); 'entry' where at every stage the mean high value is above the
    criterion and at least `min_flies[stage]` flies read it. Only (odor, glomerulus) pairs every stage has are
    kept."""
    frames = []
    for st, pf in per_stage.items():
        g = pf.groupby(['odor', 'glomerulus'], sort=False)
        t = pd.DataFrame({f'mean_high_{st}': g['high'].mean(), f'n_read_{st}': g['read'].sum().astype(int),
                          f'mean_ratio_{st}': g['ratio'].mean()})
        t[f'ok_{st}'] = (t[f'mean_high_{st}'] > float(criterion)) & (t[f'n_read_{st}'] >= int(min_flies[st]))
        frames.append(t)
    out = pd.concat(frames, axis=1, join='inner')
    out['entry'] = out[[f'ok_{st}' for st in per_stage]].all(axis=1).astype(bool)
    out.index.names = ['odor', 'glomerulus']
    return out


def pair_model(V: pd.DataFrame, entries: Sequence[Tuple[str, str]], pairs=PAIRS, criterion: float = CRITERION) -> dict:
    """The model's low over high on `entries` ((odor, glomerulus)) from its values after reading (ii)'s curve
    (`read_table(..., curve_only=True)`): 'ratio' on its kept entries, and 'left_out', the entries whose high value
    is at or under the criterion (or not in the model), left out and counted (ruling 7)."""
    lo = {o: f'{o} @ {a:g}' for o, a, _ in pairs}
    vals, left = {}, []
    for o, g in entries:
        if g not in V.index or o not in V.columns or lo[o] not in V.columns:
            left.append((o, g))
            continue
        hi = float(V.loc[g, o])
        if not (np.isfinite(hi) and hi > float(criterion)):
            left.append((o, g))
            continue
        vals[(o, g)] = float(V.loc[g, lo[o]]) / hi
    idx = pd.MultiIndex.from_tuples(list(vals), names=['odor', 'glomerulus']) if vals else \
        pd.MultiIndex.from_tuples([], names=['odor', 'glomerulus'])
    return dict(ratio=pd.Series(list(vals.values()), index=idx, dtype=float), left_out=left)


def pair_error(model: pd.Series, entries: pd.DataFrame, flies: pd.DataFrame, stage: str = 'pn_dendrite',
               min_entries: int = PAIR_MIN_ENTRIES) -> dict:
    """Reading (iii)'s error (ruling 7) of `model` (ratios indexed (odor, glomerulus): a model's kept entries, or the
    ORN terminals' mean ratios) against `stage`'s flies on the entries of `entries` (`pair_entries`' rows with
    'entry') that `model` has: the root mean square over those entries of its ratio minus the flies' mean ratio, over
    the one-fly unit on the same entries (the root mean square over flies and entries of a fly's ratio minus the other
    flies' mean, kcq.population_fit's `_one_fly_unit`, from `flies`, the stage's `pair_flies`). 'error' None with
    fewer than `min_entries` entries read ('listed'; they are then listed, `pair_listing`)."""
    from kcq import population_fit as P
    E = entries.index[entries['entry'].to_numpy(dtype=bool)] if 'entry' in entries else entries.index
    n = len(E)
    m = entries.loc[E, f'mean_ratio_{stage}'].to_numpy(dtype=float) if n else np.array([])
    x = model.reindex(E).to_numpy(dtype=float) if n else np.array([])
    d = x - m
    kept = np.isfinite(d)
    unit = np.nan
    if kept.any():
        f = flies[flies['read'].astype(bool)]
        W = f.pivot_table(index='fly', columns=['odor', 'glomerulus'], values='ratio', aggfunc='first')
        W = W.reindex(columns=E[kept])
        unit = P._one_fly_unit(W.to_numpy(dtype=float))
    rms = float(np.sqrt(np.mean(d[kept] ** 2))) if kept.any() else np.nan
    n_read = int(kept.sum())
    ok = n_read >= int(min_entries) and np.isfinite(unit) and unit > 0 and np.isfinite(rms)
    return dict(error=float(rms / unit) if ok else None, rms=rms, one_fly=float(unit), n_entries=int(n),
                n_read=n_read, listed=bool(n_read < int(min_entries)))


def pair_listing(entries: pd.DataFrame, models: Mapping[str, pd.Series]) -> List[dict]:
    """The entries of `entries` (with 'entry') one by one: the flies' columns and each model's ratio (NaN: left
    out)."""
    E = entries[entries['entry'].astype(bool)]
    out = []
    for (o, g), r in E.iterrows():
        rec = dict(odor=o, glomerulus=g, **{k: (bool(v) if isinstance(v, (bool, np.bool_)) else v)
                                            for k, v in r.items() if not str(k).startswith('ok_') and k != 'entry'})
        rec['model'] = {n: float(s.get((o, g), np.nan)) for n, s in models.items()}
        out.append(rec)
    return out


def pair_reading(pn_pop, orn_pop, glomeruli: Mapping[str, Sequence[str]]) -> dict:
    """Reading (iii)'s flies' side (ruling 7): the per-fly values on the 19 common glomeruli at both stages, the
    entries, the ORN terminals' yardstick; beside each stage's own entries (its every-fly glomeruli, its own fly
    minimum). `glomeruli` {'common19', 'pn_every_fly', 'orn_every_fly'}."""
    pf = {'pn_dendrite': pair_flies(pn_pop, glomeruli['common19']), 'orn': pair_flies(orn_pop, glomeruli['common19'])}
    ent = pair_entries(pf)
    E = ent[ent['entry'].astype(bool)]
    yard = pair_error(E['mean_ratio_orn'], ent, pf['pn_dendrite'])
    own = {}
    for st, pop, key in (('pn_dendrite', pn_pop, 'pn_every_fly'), ('orn', orn_pop, 'orn_every_fly')):
        f = pair_flies(pop, glomeruli[key])
        e = pair_entries({st: f})
        own[st] = dict(flies=f, entries=e)
    return dict(flies=pf, entries=ent, yardstick=yard, own=own)


def panel_ratio_flies(pop, diag: Sequence[str], glomeruli: Optional[Sequence[str]] = None,
                      meg: Optional[Sequence[str]] = None, n_boot: int = N_BOOT, seed: int = SEED,
                      ci: float = CI) -> dict:
    """Step 2's ratio in the flies (ruling 13): per fly the mean over the diagnostics `diag` and the glomeruli
    `glomeruli` (all the fly's if None) of the trial means over the same mean over megamat's stimuli `meg` (its 17 by
    default); the flies' mean and its interval from `n_boot` resamples of the flies."""
    meg = megamat_stimuli() if meg is None else list(meg)
    per = {}
    for fly, t in pop.tables.items():
        x = t if glomeruli is None else t.reindex(index=[g for g in t.index if g in set(glomeruli)])
        a = np.nanmean(x.reindex(columns=list(diag)).to_numpy(dtype=float))
        b = np.nanmean(x.reindex(columns=meg).to_numpy(dtype=float))
        per[fly] = a / b if b != 0 else np.nan
    v = np.array(list(per.values()), dtype=float)
    rng = np.random.default_rng(seed)
    draws = np.array([np.nanmean(v[rng.integers(0, len(v), len(v))]) for _ in range(int(n_boot))])
    q = (1 - ci) / 2
    return dict(per_fly=per, mean=float(np.nanmean(v)), lo=float(np.nanquantile(draws, q)),
                hi=float(np.nanquantile(draws, 1 - q)), n_diag=len(diag), n_megamat=len(meg),
                n_glomeruli=None if glomeruli is None else len(glomeruli))


def panel_ratio_model(V: pd.DataFrame, diag: Sequence[str], glomeruli: Optional[Sequence[str]] = None,
                      meg: Optional[Sequence[str]] = None) -> float:
    """The model's step-2 ratio (ruling 13): the mean over the diagnostics and the glomeruli (all of `V`'s if None)
    of its values (after reading (ii)'s curve, no noise; raw Hz beside) over the same mean over megamat's stimuli."""
    meg = megamat_stimuli() if meg is None else list(meg)
    X = V if glomeruli is None else V.reindex(index=[g for g in V.index if g in set(glomeruli)])
    a = np.nanmean(X.reindex(columns=list(diag)).to_numpy(dtype=float))
    b = np.nanmean(X.reindex(columns=meg).to_numpy(dtype=float))
    return float(a / b) if b != 0 else np.nan


def ms_check(pop, glomeruli: Sequence[str], n_boot: int = N_BOOT, seed: int = SEED, ci: float = CI,
             criterion: float = CRITERION, repeat: Tuple[str, float] = REPEAT) -> dict:
    """Ruling 9's check at one stage: per fly the mean, over the glomeruli of `glomeruli` where the fly's megamat ms
    is above the criterion, of the diagnostics' ms @ -3 over megamat's ms; the flies' mean and its interval from
    `n_boot` resamples of the flies (seed `seed`). `pop` holds both panels."""
    o, c = repeat
    d = f'{o} @ {c:g}'
    per, n_gl = {}, {}
    for fly, t in pop.tables.items():
        if o not in t.columns or d not in t.columns:
            continue
        gs = [g for g in glomeruli if g in t.index]
        m = t.loc[gs, o].to_numpy(dtype=float)
        x = t.loc[gs, d].to_numpy(dtype=float)
        ok = np.isfinite(m) & np.isfinite(x) & (m > float(criterion))
        if ok.any():
            per[fly] = float(np.mean(x[ok] / m[ok]))
            n_gl[fly] = int(ok.sum())
    v = np.array(list(per.values()), dtype=float)
    if not len(v):
        return dict(per_fly={}, n_glomeruli={}, mean=np.nan, lo=np.nan, hi=np.nan, n_flies=0)
    rng = np.random.default_rng(seed)
    draws = np.array([np.mean(v[rng.integers(0, len(v), len(v))]) for _ in range(int(n_boot))])
    q = (1 - ci) / 2
    return dict(per_fly=per, n_glomeruli=n_gl, mean=float(np.mean(v)), lo=float(np.quantile(draws, q)),
                hi=float(np.quantile(draws, 1 - q)), n_flies=int(len(v)))


def ms_flag(pn: Mapping, orn: Mapping) -> dict:
    """Ruling 9's wording flag: where the two stages' intervals do not overlap, the letter it favours ((b) and (e)
    where the dendrites' ratio is the higher, (a) where it is the lower). No letter is withheld on it."""
    vals = [pn.get('lo'), pn.get('hi'), orn.get('lo'), orn.get('hi')]
    if any(v is None or not np.isfinite(v) for v in vals):
        return dict(overlap=None, favours=[], text='not read')
    if pn['lo'] > orn['hi']:
        return dict(overlap=False, favours=['b', 'e'],
                    text="the panels' ms ratio at the dendrites lies above the ORN terminals' interval: it favours (b) "
                         "and (e)")
    if pn['hi'] < orn['lo']:
        return dict(overlap=False, favours=['a'],
                    text="the panels' ms ratio at the dendrites lies under the ORN terminals' interval: it favours (a)")
    return dict(overlap=True, favours=[], text="the two stages' intervals overlap")


# ---------------------------------------------------------------------------
# the outcomes

def outcome_letters(step_r: Mapping, identity_passed: Optional[bool], near: Mapping[str, Mapping[str, str]],
                    order: Optional[Mapping[str, Optional[float]]] = None, ratio: Optional[Mapping] = None,
                    order_min: float = READABLE_ORDER_MIN, marking: Optional[Mapping] = None) -> dict:
    """The letters at one pulse under the rulings: the first of (z), (a), (b), (c) that applies; (d) and (e) beside,
    never with (z).

    Args:
        step_r: step R's verdict ({'step_r': bool}).
        identity_passed: Part I's result (None: not run).
        near: per reading ('i', 'ii') per comparison (COMPARISONS) `nearer`'s answer after `with_shared28`, 'a' being
            the first-named setting.
        order: per reading ('i', 'ii') the halves' order of the settings (Spearman's ρ, ruling 3); a reading not
            given is not gated. Reading (ii) failing gives (z) at the pulse; (a) needs (i) and (ii), (b) needs (ii),
            (d) needs (i).
        ratio: (e)'s {'model': the fitted model's ratio, 'lo': the flies' interval's lower end}.
        marking: amendment a1's marking (`a1_marking`), or None.

    Returns:
        {'letter', 'by' ((b)'s settings: 'the family', '100' or 'the family and 100'), 'beside' ((d), (e)),
        'near_ties', 'why', 'order_passed'}, with the letters as written (`letter_strings`): 'text', 'beside_text',
        and under a1 'amendment' and 'as_locked'.
    """
    return letter_strings(_outcome_letters(step_r, identity_passed, near, order, ratio, order_min), marking)


def letter_strings(out: Mapping, marking: Optional[Mapping] = None) -> dict:
    """A letters record with its letters as written: 'text' '(x)' (with (b)'s 'by') and 'beside_text' ['(d)', ...],
    each followed by ' under amendment a1' where `marking` is given, which also adds 'amendment' and 'as_locked'."""
    suffix = f' {A1_MARK}' if marking else ''
    let = out.get('letter')
    text = None if let is None else f'({let})' + (f" by {out['by']}" if out.get('by') else '') + suffix
    r = dict(out, text=text, beside_text=[f'({x}){suffix}' for x in out.get('beside', [])])
    if marking:
        r.update(amendment=marking['amendment'], as_locked=dict(marking['as_locked']))
    return r


def _outcome_letters(step_r: Mapping, identity_passed: Optional[bool], near: Mapping[str, Mapping[str, str]],
                     order: Optional[Mapping[str, Optional[float]]], ratio: Optional[Mapping],
                     order_min: float) -> dict:
    out = dict(letter=None, by=None, beside=[], near_ties=[], why='', order_passed={})
    if not step_r.get('step_r', False):
        return dict(out, letter='z', why='not readable at the dendrites (step R)')
    if identity_passed is False:
        return dict(out, letter='z', why='the identity failed (Part I)')
    order = order or {}
    ok = {rd: (None if order.get(rd) is None else bool(np.isfinite(order[rd]) and order[rd] >= order_min))
          for rd in ('i', 'ii')}
    out['order_passed'] = ok
    if ok['ii'] is False:
        return dict(out, letter='z', why="(z) by the order test, after step 1: the halves do not order the settings "
                                         "alike on reading (ii)")
    use_i = ok['i'] is not False
    ni, nii = near.get('i', {}), near.get('ii', {})
    for rd, nn in (('i', ni), ('ii', nii)):
        for k, v in nn.items():
            if v == 'near_tie':
                out['near_ties'].append(f'reading ({rd}) {k}')
    fitted = use_i and ni.get('fitted_vs_family') == 'a' and nii.get('fitted_vs_family') == 'a'
    by100 = nii.get('a100_vs_fitted') == 'a'
    byfam = nii.get('family_vs_fitted') == 'a'
    if fitted and not by100:
        out.update(letter='a', why='the fitted model nearer than the family on readings (i) and (ii), and 100 not '
                                   'nearer than it on (ii)')
    elif byfam or by100:
        by = 'the family and 100' if byfam and by100 else 'the family' if byfam else '100'
        out.update(letter='b', by=by, why=f'(b) by {by}: nearer than 1017 on reading (ii)'
                                          + (' (where (a) would hold)' if fitted else ''))
    else:
        out.update(letter='c', why='the settings are not told apart'
                                   + ('' if use_i else '; reading (i) fails the order test, so (a) and (d) cannot '
                                                       'rest on it'))
    if use_i and ni.get('R3_vs_R1') == 'a' and ni.get('R3_vs_family') == 'a':
        out['beside'].append('d')
    if ratio is not None:
        m, lo = ratio.get('model', np.nan), ratio.get('lo', np.nan)
        if m is not None and lo is not None and np.isfinite(m) and np.isfinite(lo) and m < lo:
            out['beside'].append('e')
    return out


COMPARISONS: Dict[str, Tuple[str, str]] = {'fitted_vs_family': (FITTED_SETTING, FAMILY_SETTING),
                                           'family_vs_fitted': (FAMILY_SETTING, FITTED_SETTING),
                                           'a100_vs_fitted': (TERM_100, FITTED_SETTING),
                                           'R3_vs_R1': ('R3', 'R1'),
                                           'R3_vs_family': ('R3', FAMILY_SETTING),
                                           'R1_vs_family': ('R1', FAMILY_SETTING),
                                           'R3_vs_fitted': ('R3', FITTED_SETTING)}
# which comparisons and readings each letter rests on (rulings 3 and 12, and the (a)-(b) ruling); the rest are beside
LETTER_COMPARISONS: Dict[str, str] = {
    'a': "fitted_vs_family 'a' on (i) and (ii), and not a100_vs_fitted 'a' on (ii); order test passed on (i) and (ii)",
    'b': "family_vs_fitted 'a' or a100_vs_fitted 'a' on (ii); order test passed on (ii)",
    'd': "R3_vs_R1 'a' and R3_vs_family 'a' on (i); order test passed on (i); R1_vs_family and R3_vs_fitted beside",
    'e': "a1017fit's ratio after reading (ii)'s curve under the flies' 90 % interval's lower end, on the dendrites' "
         "every-fly 22 glomeruli"}


# ---------------------------------------------------------------------------
# Part I: the identity on megamat's rows

def identity_check(values: Mapping[str, float], record: Mapping[str, float], tol: float) -> dict:
    """Each value against its record: the absolute difference, within `tol` or not, and 'passed' for all."""
    rows = {}
    for k, r in record.items():
        v = values.get(k, np.nan)
        d = abs(float(v) - float(r)) if v is not None and np.isfinite(v) else np.inf
        rows[k] = dict(value=None if not np.isfinite(d) else float(v), record=float(r), diff=d, ok=bool(d <= tol))
    return dict(rows=rows, tol=tol, passed=bool(rows and all(x['ok'] for x in rows.values())))


def entries_diff(mine, rec, floor: float = 1.0) -> dict:
    """The flies' tables of `mine` (this path) against `rec` (the population of record), on the record's flies, units
    and odors (pure): 'max_abs_diff' (the largest |a - b| over the entries both hold), 'at_record' (b there),
    'max_rel_diff' (the largest |a - b| / max(|b|, `floor`), amendment a1's relative reading) and 'missing' (a fly of
    the record that `mine` lacks, or a fly whose finite entries differ)."""
    dmax, rmax, at, missing = 0.0, 0.0, np.nan, []
    for fly in rec.flies:
        if fly not in mine.tables:
            missing.append(fly)
            continue
        a = mine.tables[fly].reindex(index=rec.tables[fly].index, columns=list(rec.odors)).to_numpy(dtype=float)
        b = rec.tables[fly].to_numpy(dtype=float)
        ok = np.isfinite(a) & np.isfinite(b)
        if not np.array_equal(np.isfinite(a), np.isfinite(b)):
            missing.append(f'{fly}: entries differ')
        if ok.any():
            d = np.abs(a[ok] - b[ok])
            i = int(np.argmax(d))
            if d[i] > dmax:
                dmax, at = float(d[i]), float(b[ok][i])
            rmax = max(rmax, float(np.max(d / np.maximum(np.abs(b[ok]), floor))))
    return dict(max_abs_diff=dmax, at_record=at, max_rel_diff=rmax, missing=missing)


def orn_trials_check(tol: float) -> dict:
    """Check (0a) under amendment a1: E134's trial check of record of the ORN terminals' two copies (olfdb dataset 1's
    megamat rows against the pebbled table's, `D.check_orn_megamat_vs_pebbled` at `tol` dF/F), with 'tol',
    'all_matched' (every trial of each side matched: n_matched = n_olfdb = n_al) and 'ok' (both)."""
    from data_prep import stage_population_data as D
    r = dict(D.check_orn_megamat_vs_pebbled(tol=tol))
    r.update(tol=tol, all_matched=bool(r['n_matched'] == r['n_olfdb'] == r['n_al']))
    r['ok'] = bool(r['passed'] and r['all_matched'])
    return r


def recordings_identity(tables: Optional[Mapping[str, pd.DataFrame]] = None, tol: Mapping[str, float] = None,
                        a1: Optional[Mapping] = None, records: Optional[Mapping[str, object]] = None,
                        trials: Optional[Mapping] = None) -> dict:
    """Check (0): the megamat rows through this path (megamat's unit) against E134's populations of record, per stage:
    the largest absolute difference of the flies' tables (the ORN terminals' record is olfdb's CSV copy of the same
    file, rounded to its digits). Under amendment a1 the ORN terminals' check is a1's two tests, both needed: (0a)
    E134's trial check of record of the two copies (`orn_trials_check` at a1's 1e-6 dF/F, every trial matched) and
    (0b) every entry within a1's 1e-5 relative to its size (`entries_diff`'s 'max_rel_diff', floor 1 SD); the check
    as locked beside ('tol_as_locked', 'ok_as_locked'). The dendrites stay as locked.

    Args:
        tables: planted sent_to_remy tables by kind (tests).
        tol: the tolerances as locked per stage (IDENTITY_RECORDINGS_TOL).
        a1: the lock's amendment a1 ('amendment_a1'), or None (as locked).
        records: planted populations of record per stage (tests; else E134's `D.load_population`).
        trials: a planted `orn_trials_check` (tests; else it is run under a1).

    Returns:
        per stage the check ('ok'); 'passed'; under a1 also 'passed_as_locked'.
    """
    from data_prep import stage_population_data as D
    tol = dict(IDENTITY_RECORDINGS_TOL) if tol is None else dict(tol)
    a1t = None if a1 is None else a1['tolerance']['orn']
    out = {}
    for st in KINDS:
        mine = recorded_population(st, [MEGAMAT], UNIT_MEGAMAT, [], tables)
        rec = records[st] if records is not None else D.load_population(st, MEGAMAT, 'wild_type')
        if a1t is None or st != 'orn':
            d = entries_diff(mine, rec)
            out[st] = dict(max_abs_diff=d['max_abs_diff'], missing=d['missing'], tol=tol[st],
                           ok=bool(not d['missing'] and d['max_abs_diff'] <= tol[st]))
            continue
        d = entries_diff(mine, rec, float(a1t['relative_floor_sd']))
        tr = dict(trials) if trials is not None else orn_trials_check(float(a1t['trials_dff']))
        rel_tol = float(a1t['entries_relative'])
        out[st] = dict(max_abs_diff=d['max_abs_diff'], at_record=d['at_record'], missing=d['missing'],
                       tol_as_locked=tol[st], ok_as_locked=bool(not d['missing'] and d['max_abs_diff'] <= tol[st]),
                       max_rel_diff=d['max_rel_diff'], rel_tol=rel_tol, rel_floor=float(a1t['relative_floor_sd']),
                       trials=tr, ok=bool(not d['missing'] and d['max_rel_diff'] <= rel_tol and tr.get('ok')))
    out['passed'] = bool(all(v['ok'] for v in out.values()))
    if a1t is not None:
        out['passed_as_locked'] = bool(all(v['ok_as_locked'] if 'ok_as_locked' in v else v['ok']
                                           for k, v in out.items() if k in KINDS))
    return out


def _numbers(d: Mapping, path: Tuple[str, ...] = ()) -> Dict[Tuple[str, ...], Optional[float]]:
    """The numeric leaves of a record (booleans and text left out; None, a NaN written to JSON, kept)."""
    out = {}
    for k, v in d.items():
        p = path + (str(k),)
        if isinstance(v, Mapping):
            out.update(_numbers(v, p))
        elif v is None or (isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, (bool, np.bool_))):
            out[p] = None if v is None else float(v)
    return out


# where Part I's record under a1 names an as-locked number differently (the as-locked tolerance at the ORN terminals)
A1_RENAMED: Dict[Tuple[str, ...], Tuple[str, ...]] = {('recordings', 'orn', 'tol'): ('recordings', 'orn', 'tol_as_locked')}


def as_locked_differences(as_locked: Mapping, rec: Mapping, tol: float = A1_VALUES_TOL) -> dict:
    """Amendment a1's 'if_values_differ' (pure): every number of Part I's record as locked (`as_locked`) against the
    same number of Part I made again (`rec`, A1_RENAMED's names), each within `tol`; 'differ' lists those that are not
    (or are missing from `rec`), with both values."""
    old, new = _numbers(as_locked), _numbers(rec)
    differ = []
    for p, v in old.items():
        q = A1_RENAMED.get(p, p)
        w = new.get(q, 'missing')
        if w == 'missing':
            same = False
        elif v is None or w is None or not (np.isfinite(v) and np.isfinite(w)):
            same = (v is None or not np.isfinite(v)) and (w is None or not np.isfinite(w))
        else:
            same = abs(v - w) <= tol
        if not same:
            differ.append(dict(path='.'.join(p), as_locked=v, now=None if w == 'missing' else w))
    return dict(tol=tol, n_compared=len(old), differ=differ)


def keep_as_locked(lock: Mapping) -> dict:
    """Part I's record as locked (identity.json, made under the lock before amendment a1: its 'lock_sha256' a1's
    previous lock's) kept byte for byte as identity_as_locked.json before Part I is made again under a1, never
    overwritten; the kept record, with its file's sha256 in 'sha256' (PermissionError where there is none to keep, or
    the record is not the lock's before a1)."""
    prev = lock[A1_KEY]['writing']['previous_lock_sha256']
    dst = out_dir() / IDENTITY_AS_LOCKED
    if not dst.exists():
        src = out_dir() / 'identity.json'
        if not src.exists():
            raise PermissionError('no record of Part I as locked to keep (identity.json)')
        data = src.read_bytes()
        if json.loads(data).get('lock_sha256') != prev:
            raise PermissionError(f'identity.json was not made under the lock before a1 ({prev}): not kept as locked')
        with open(dst, 'xb') as fh:
            fh.write(data)
    rec = json.loads(dst.read_text())
    if rec.get('lock_sha256') != prev:
        raise PermissionError(f'{IDENTITY_AS_LOCKED} was not made under the lock before a1 ({prev})')
    return dict(rec, sha256=_sha256_file(dst))


def identity_verdict(rec: Mapping, a1: Optional[Mapping] = None, as_locked: Optional[Mapping] = None) -> dict:
    """Part I's verdict on its checks (pure): `rec` with 'passed' (checks (0) to (3)). Under amendment a1 (`a1`, with
    Part I's record as locked `as_locked`) check (0) at the ORN terminals is a1's, and the record adds 'amendment' 'a1',
    'passed_as_locked' (check (0) as locked), 'as_locked' (the record kept: file, sha256, time, lock, verdict) and
    'if_values_differ' (`as_locked_differences`); where an as-locked number differs, 'passed' is None and 'waits' says
    Part I waits for planning (a1's 'if_values_differ'). A failure under a1, on any check, is 'passed' False: (z)."""
    out = dict(rec)
    others = all(bool(out[k]['passed']) for k in ('rates', 'e135', 'record'))
    out['passed'] = bool(out['recordings']['passed'] and others)
    if a1 is None:
        return out
    if as_locked is None:
        raise ValueError("Part I under amendment a1 needs its record as locked")
    out['passed_as_locked'] = bool(out['recordings']['passed_as_locked'] and others)
    out['amendment'] = A1_ID
    keep = {k: v for k, v in as_locked.items() if k != 'sha256'}
    out['as_locked'] = dict(file=IDENTITY_AS_LOCKED, sha256=as_locked.get('sha256'), time=as_locked.get('time'),
                            lock_sha256=as_locked.get('lock_sha256'), passed=as_locked.get('passed'))
    out['if_values_differ'] = as_locked_differences(keep, out)
    if out['if_values_differ']['differ']:
        out['passed'] = None
        out['waits'] = ('planning: an as-locked number of Part I made again differs from the record as locked by more '
                        f"than {A1_VALUES_TOL:g} (a1's if_values_differ); the files or the path changed between the two")
    return out


def part_identity() -> dict:
    """Part I, under the final lock and a readable step R: (0) the recordings (`recordings_identity`); (1) megamat's
    PN rates from the panels run together against megamat run alone, every setting and pulse; (2) E135's step-1 R0
    point and its two directions by E135's own cross-fit on this path's megamat table; (3) megamat's PN dendrites'
    strength error through this path at IDENTITY_RECORD's four points, mean over T against E136's held-out half.
    identity.json; a failure that stands is outcome (z). Under amendment a1 (the lock holding it) the record as locked
    is kept first (`keep_as_locked`), check (0) at the ORN terminals is a1's and the verdict a1's (`identity_verdict`:
    a failure on any check is (z); an as-locked number that differs from the record as locked waits for planning)."""
    from experiments import E135_antennal_lobe_dendrites as E135
    from experiments import E136_stage_population_fit as E136
    lock = require_lock(final=True)
    rr = json.loads((out_dir() / 'readability.json').read_text())
    if not rr['verdict']['step_r']:
        raise PermissionError('step R read the diagnostics not readable: outcome (z), nothing further runs')
    a1 = lock.get(A1_KEY)
    as_locked = keep_as_locked(lock) if a1 is not None else None
    diag = diag_stimuli(lock)
    rec = dict(recordings=recordings_identity(a1=a1))
    stage, info = base_stage(diag)
    meg_stage = E135.stage_on_input(stage, E135.panel_orn('megamat'))
    meg = megamat_stimuli()
    d1 = {}
    for name in SETTING_NAMES:
        for pulse in (HALF_SECOND, FLIES_PULSE):
            a = stage_rates(stage, name, pulse)[meg]
            b = stage_rates(meg_stage, name, pulse)[meg]
            d1[f'{name}/{pulse}'] = float(np.abs(a.to_numpy() - b.to_numpy()).max())
    rec['rates'] = dict(max_abs_diff=d1, tol=IDENTITY_RATES_TOL, passed=bool(max(d1.values()) <= IDENTITY_RATES_TOL))
    ctx, _, _ = E135.step1_inputs(E135.read_lock())
    tab0 = stage_rates(stage, FAMILY_SETTING, HALF_SECOND)[meg]
    cf = ctx.cf(lambda t, train: (tab0, {}))
    vals = {'point': cf['point'], **cf['by_reading'][E135.KEEP_READING]['directions']}
    rec['e135'] = identity_check(vals, E135_R0_RECORD, IDENTITY_E135_TOL)
    fl = E136.Flies('held', stages=('pn_dendrite',), views=None)
    seeds = t_seeds()
    pts = {}
    for k, d in IDENTITY_RECORD.items():
        U = stage_rates(stage, d['setting'], d['pulse'])[meg]
        pop = fl.cache.get(('pn_dendrite', MEGAMAT, 'on'))
        ref = fl.reference('pn_dendrite', meg)
        pts[k] = float(np.mean([read_table(U, pop, ref, list(ref.odors), s).views['strength'] for s in seeds]))
    rec['record'] = identity_check(pts, {k: d['value'] for k, d in IDENTITY_RECORD.items()}, IDENTITY_TOL)
    rec['passed'] = None
    rec.update(stage_identity=info.get('identity'), lock_sha256=lock['sha256'], time=_now(), host=_host(),
               **H.code_commits())
    rec = identity_verdict(rec, a1, as_locked)
    _write_json(out_dir() / 'identity.json', rec)
    words = {True: 'passed', False: 'FAILED', None: f"waits for {rec.get('waits')}"}[rec['passed']]
    if a1 is not None:
        o = rec['recordings']['orn']
        print(f"{LABEL} Part I under amendment a1: {words}; as locked: "
              f"{'passed' if rec['passed_as_locked'] else 'failed'} (ORN terminals: largest difference "
              f"{o['max_abs_diff']:.3g} SD against {o['tol_as_locked']:g} as locked, relative {o['max_rel_diff']:.3g} "
              f"against {o['rel_tol']:g}; trials {o['trials']['n_matched']} matched of {o['trials']['n_olfdb']} and "
              f"{o['trials']['n_al']}, largest difference {o['trials']['max_abs_diff']:.3g} dF/F against "
              f"{o['trials']['tol']:g}); {len(rec['if_values_differ']['differ'])} of "
              f"{rec['if_values_differ']['n_compared']} as-locked numbers differ", flush=True)
    else:
        print(f"{LABEL} Part I: {words}", flush=True)
    return rec


# ---------------------------------------------------------------------------
# steps 1 and 2 (after Part I)

def require_identity(lock: Optional[Mapping] = None) -> dict:
    """Part I's record, where it opens steps 1 and 2: 'passed' true and its 'lock_sha256' the current lock's (`lock`,
    else `require_lock`); where Part I did not pass as locked ('passed_as_locked' false), only under amendment a1 (the
    record's 'amendment' 'a1', the lock holding a1). PermissionError otherwise. Step R's record is not asked to be
    under the current lock (a1 does not make it again)."""
    lock = require_lock(final=True) if lock is None else lock
    f = out_dir() / 'identity.json'
    if not f.exists():
        raise PermissionError('Part I has not run (--part identity)')
    rec = json.loads(f.read_text())
    if rec.get('passed') is None and rec.get('waits'):
        raise PermissionError(f"Part I waits for {rec['waits']}")
    if rec.get('passed') is not True:
        raise PermissionError('Part I failed: outcome (z), nothing further runs')
    if rec.get('lock_sha256') != lock.get('sha256'):
        raise PermissionError(f"Part I was made under the lock {rec.get('lock_sha256')}, not the current one "
                              f"({lock.get('sha256')}): make it again (--part identity)")
    if rec.get('passed_as_locked') is False and not (rec.get('amendment') == A1_ID and A1_KEY in lock):
        raise PermissionError('Part I did not pass as locked, and its record is not under amendment a1')
    return rec


def a1_marking(identity: Mapping) -> Optional[dict]:
    """The marking every letter carries where Part I passed under amendment a1 and not as locked (a1's 'marking', the
    note's section 2, item 5): {'amendment': 'a1', 'as_locked': A1_AS_LOCKED}; None where Part I passed as locked."""
    if identity.get('amendment') == A1_ID and identity.get('passed_as_locked') is False:
        return dict(amendment=A1_ID, as_locked=dict(A1_AS_LOCKED))
    return None


OLFDB_DIAG_PANEL = 'diagnostics'      # olfdb dataset 1's name of the panel


def diag_deviations(labels: Sequence[str], df: Optional[pd.DataFrame] = None, F: Optional[dict] = None) -> np.ndarray:
    """Ruling 2, (A): each input fly's deviation on the diagnostics by E147's 'repro' rule, flies (E147's
    f0 ... f8) x `labels` x the lab input's 36 glomeruli, 0 where not measured: the fly's diagnostic trials from E134's
    copy of olfdb dataset 1 (the pebbled table), scaled as E147's `orn_flies` scales megamat's (its fly_max over all
    the fly's panels and ROIs, pyolfsysm's avg_flymax, E85's slope), E85's `trial_stats` deviation from the mean over
    the flies that have the entry, times megamat's r_g (E147's `reliabilities`). `df` a planted long table, `F` a
    planted `orn_flies` record (tests); without them it refuses before the lock is final."""
    from experiments import E147_megamat_input_flies as A147
    from experiments import E85_orn_fly_population as E85m
    if df is None:
        require_lock(final=True)
        df = pd.read_csv(A147.olfdb_copy())
    F = A147.orn_flies() if F is None else F
    keys = [tuple(k.split('/')) for k in F['keys']]
    kidx = {(str(d), str(f)): i for i, (d, f) in enumerate(keys)}
    d = df[(df.panel == OLFDB_DIAG_PANEL) & df.odor1.isin(list(labels)) & df.roi.astype(str).isin(F['gloms'])]
    reps = sorted(d['repeat'].unique())
    x = np.full((len(keys), len(labels), len(F['gloms']), max(len(reps), 1)), np.nan)
    fi = np.array([kidx[(str(a), str(int(b)))] for a, b in zip(d.date, d.fly_num)], dtype=int)
    x[fi, np.array([list(labels).index(o) for o in d.odor1]), np.array([F['gloms'].index(str(g)) for g in d.roi]),
      np.array([reps.index(r) for r in d['repeat']])] = d.value.to_numpy(dtype=float)
    x = x / np.asarray(F['fly_max'], dtype=float)[:, None, None, None] * float(F['avg_flymax']) * float(F['slope'])
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        st = E85m.trial_stats(x)
    return A147.reliabilities(F)[None, None, :] * st['D']


def input_flies_combined(diag: Sequence[str], dev_diag: Optional[np.ndarray] = None) -> Dict[str, pd.DataFrame]:
    """The nine input flies on the combined input (ruling 2, (A)): megamat's columns E147's
    `input_fly(f, 'megamat')` (its 'repro' deviations), the diagnostics' E98's input plus `diag_deviations`; the mean
    over the flies of every entry is the lab's input."""
    from experiments import E147_megamat_input_flies as A147
    lab = combined_input(diag)
    dd = diag_deviations(diag) if dev_diag is None else dev_diag
    if np.shape(dd) != (len(A147.FLY_LABELS), len(diag), len(lab.index)):
        raise ValueError(f'deviations of shape {np.shape(dd)}')
    out = {}
    for i, f in enumerate(A147.FLY_LABELS):
        m = A147.input_fly(f, 'megamat')
        if [str(g) for g in m.index] != [str(g) for g in lab.index]:
            raise RuntimeError("E147's input flies' glomeruli are not the combined input's, in order")
        m.columns = [H.odor_abbrev(c) for c in m.columns]
        x = lab.copy()
        x[list(m.columns)] = m.reindex(index=lab.index)[list(m.columns)].to_numpy(dtype=float)
        x[list(diag)] = lab[list(diag)].to_numpy(dtype=float) + dd[i].T
        out[f] = x
    return out


def step1_readings(diag: Sequence[str]) -> Dict[str, dict]:
    """The readings of the model tables against the dendrite flies (rulings 1, 2, 6 and 10): name -> 'base' ('i',
    'ii', or 'megamat' for ruling 2's bar), 'panels', 'unit', 'odors' (the stimuli read), 'glomeruli' ('every_fly':
    the reading of record; 'shared28' beside), 'aphe' (aphe @ -4 read) and 'role' ('record', 'beside', 'bar').
    '<r>_28' is reading <r> on the 28 shared, '<r>_noaphe' without aphe @ -4 (the unit as with it)."""
    meg = megamat_stimuli()
    na = [x for x in diag if x != APHE4]
    out = {}
    for sfx, dl in (('', list(diag)), ('_noaphe', na)):
        for b, panels, unit, od in (('i', [DIAG], UNIT_OWN, dl), ('ii', [MEGAMAT, DIAG], UNIT_MEGAMAT, meg + dl)):
            for g, gs in (('every_fly', ''), ('shared28', '_28')):
                out[f'{b}{sfx}{gs}'] = dict(base=b, panels=list(panels), unit=unit, odors=list(od), glomeruli=g,
                                            aphe=not sfx, role='record' if not sfx and not gs else 'beside')
    out['i_megamat_unit'] = dict(base='i', panels=[DIAG], unit=UNIT_MEGAMAT, odors=list(diag), glomeruli='every_fly',
                                 aphe=True, role='beside')
    out['ii_both_unit'] = dict(base='ii', panels=[MEGAMAT, DIAG], unit=UNIT_BOTH, odors=meg + list(diag),
                               glomeruli='every_fly', aphe=True, role='beside')
    for g, gs in (('every_fly', ''), ('shared28', '_28')):
        out[f'megamat{gs}'] = dict(base='megamat', panels=[MEGAMAT], unit=UNIT_MEGAMAT, odors=list(meg), glomeruli=g,
                                   aphe=True, role='bar')
    return out


def bar_reading(rd: str) -> str:
    """The megamat-alone reading whose SD is ruling 2's floor for reading `rd` ('megamat', or 'megamat_28' for a
    reading on the 28)."""
    return 'megamat_28' if rd.endswith('_28') else 'megamat'


def step1_populations(readings: Mapping[str, dict], diag: Sequence[str],
                      tables: Optional[Mapping[str, pd.DataFrame]] = None) -> Tuple[Dict[str, object], Dict[str, object]]:
    """The dendrite flies' population of each reading (its unit set on its panels' full stimuli, then kept to its
    stimuli) and the ORN flies' ('i': the 24 diagnostics in their own unit; 'ii': megamat's 17 and the 24 in megamat's
    unit; the readings take the stimuli every ORN fly was given)."""
    full: Dict[tuple, object] = {}

    def pop_of(stage, panels, unit):
        k = (stage, tuple(panels), unit)
        if k not in full:
            full[k] = recorded_population(stage, panels, unit, diag, tables)
        return full[k]

    pn = {rd: subset_stimuli(pop_of('pn_dendrite', sp['panels'], sp['unit']), sp['odors']) for rd, sp in readings.items()}
    orn = {'i': pop_of('orn', [DIAG], UNIT_OWN), 'ii': pop_of('orn', [MEGAMAT, DIAG], UNIT_MEGAMAT)}
    return pn, orn


def check_label_sets(pn_ii, orn_ii, glomeruli: Mapping[str, Sequence[str]], orn_stimuli: Mapping[str, Sequence[str]],
                     diag: Sequence[str]) -> None:
    """The lock's lists from the labels (the inventory) against the populations read: each stage's every-fly
    glomeruli within the 28 shared, the 19 common and the stimuli every ORN fly was given (RuntimeError where they
    differ)."""
    got = dict(pn_every_fly=every_fly_glomeruli(pn_ii, glomeruli['shared28']),
               orn_every_fly=every_fly_glomeruli(orn_ii, glomeruli['shared28']))
    got['common19'] = sorted(set(got['pn_every_fly']) & set(got['orn_every_fly']))
    bad = {k: (list(glomeruli[k]), v) for k, v in got.items() if list(glomeruli[k]) != list(v)}
    st = dict(i=every_fly_stimuli(orn_ii, diag), ii=every_fly_stimuli(orn_ii, megamat_stimuli() + list(diag)))
    bad.update({f'orn_stimuli_{k}': (list(orn_stimuli[k]), v) for k, v in st.items() if list(orn_stimuli[k]) != v})
    if bad:
        raise RuntimeError(f"the lock's label sets differ from the populations read: {bad}")


def read_errors(tables: Mapping[str, pd.DataFrame], sides: Mapping[str, Sides], seeds: Sequence[int],
                all_for: Sequence[str] = ()) -> Dict[str, Dict[str, Dict[str, Dict[str, float]]]]:
    """{reading: {name: `table_errors`}} for named tables, against the fit and held-out halves (and all flies for the
    readings in `all_for`)."""
    out = {}
    for rd, sd in sides.items():
        hs = ('fit', 'held', None) if rd in all_for else ('fit', 'held')
        out[rd] = {n: table_errors(U, sd, seeds, halves=hs) for n, U in tables.items()}
    return out


def _series_records(s: pd.Series) -> List[dict]:
    return [dict(odor=o, glomerulus=g, value=float(v)) for (o, g), v in s.items()]


def step1_record(tables: Mapping[str, Mapping[str, pd.DataFrame]], fly_tables: Mapping[str, Mapping[str, pd.DataFrame]],
                 pn_pops: Mapping[str, object], orn_pops: Mapping[str, object], halves: Mapping[str, Sequence[str]],
                 readings: Mapping[str, dict], diag: Sequence[str], seeds: Sequence[int], step_r: Mapping,
                 glomeruli: Mapping[str, Sequence[str]], orn_stimuli: Mapping[str, Sequence[str]],
                 identity_passed: Optional[bool] = True,
                 fly_tables_b: Optional[Mapping[str, Mapping[str, pd.DataFrame]]] = None,
                 n_boot: int = N_BOOT, seed: int = SEED, marking: Optional[Mapping] = None) -> dict:
    """Steps 1 and 2 from the PN tables under the rulings.

    Args:
        tables: pulse -> setting -> PN rates (the stage's glomeruli x stimuli, Hz).
        fly_tables: pulse -> model fly -> PN rates at the family's setting with the fly's own input ((A), ruling 2).
        pn_pops: reading -> the dendrite flies on its stimuli (`step1_populations`).
        orn_pops: 'i' / 'ii' -> the ORN flies (`step1_populations`).
        halves: the dendrites' {'fit', 'held'}.
        readings: `step1_readings`.
        diag: the 24 diagnostic stimuli.
        seeds: the T wirings' seed indices.
        step_r: step R's verdict.
        glomeruli: {'shared28', 'pn_every_fly', 'orn_every_fly', 'common19'} (the lock's).
        orn_stimuli: 'i' / 'ii' -> the stimuli every ORN fly was given (the lock's; 22 and 37).
        identity_passed: Part I's.
        fly_tables_b: as `fly_tables` with input (B) (reading (ii)'s spread beside), or None.
        marking: amendment a1's marking (`a1_marking`), carried by every letter and by the record, or None.

    Returns:
        'no_step' (per reading (i) / (ii), way ('shared28', 'e134') and half), 'iii' (the flies' side), 'e_flies',
        'ms_check', and per pulse: 'errors' and 'fly_errors' (per reading, table and half), 'spread', 'bar', 'order',
        'near_raw' (per reading, by its own bar), 'near' (the record's and the no-aphe readings after the 28's
        reversal rule), 'reversed_by_28', 'iii' and 'ratios' per setting, 'letters' and 'letters_noaphe'; under a1
        'amendment' and 'as_locked'.
    """
    meg = megamat_stimuli()
    na = [x for x in diag if x != APHE4]
    out: dict = dict(pulses={})
    if marking:
        out.update(amendment=marking['amendment'], as_locked=dict(marking['as_locked']))
    out['no_step'] = {rd: {way: {h: no_step(orn_pops[rd], pn_pops[rd], orn_stimuli[rd],
                                            None if h == 'all' else halves[h],
                                            glomeruli['shared28'] if way == 'shared28' else None)
                                 for h in ('fit', 'held', 'all')}
                           for way in ('shared28', 'e134')} for rd in ('i', 'ii')}
    pr = pair_reading(pn_pops['ii'], orn_pops['ii'], glomeruli)
    ent = pr['entries']
    E = list(ent.index[ent['entry'].astype(bool)])
    own_pn = pr['own']['pn_dendrite']['entries']
    E_own = list(own_pn.index[own_pn['entry'].astype(bool)])
    out['iii'] = dict(n_candidates=int(len(ent)), entries=[list(e) for e in E], yardstick=pr['yardstick'],
                      table=ent.reset_index().to_dict(orient='records'),
                      own=dict(pn_dendrite=dict(entries=[list(e) for e in E_own],
                                                table=own_pn.reset_index().to_dict(orient='records')),
                               orn=dict(entries=[list(e) for e in pr['own']['orn']['entries'].index[
                                   pr['own']['orn']['entries']['entry'].astype(bool)]],
                                        table=pr['own']['orn']['entries'].reset_index().to_dict(orient='records'))))
    o22, o15 = [x for x in orn_stimuli['ii'] if x not in set(meg)], [x for x in orn_stimuli['ii'] if x in set(meg)]
    ef = dict(record=panel_ratio_flies(pn_pops['ii'], diag, glomeruli['pn_every_fly'], meg, n_boot, seed),
              noaphe=panel_ratio_flies(pn_pops['ii'], na, glomeruli['pn_every_fly'], meg, n_boot, seed),
              common19=dict(pn_dendrite=panel_ratio_flies(pn_pops['ii'], o22, glomeruli['common19'], o15, n_boot, seed),
                            orn=panel_ratio_flies(orn_pops['ii'], o22, glomeruli['common19'], o15, n_boot, seed)))
    out['e_flies'] = ef
    ms = dict(common19={st: ms_check(p, glomeruli['common19'], n_boot, seed)
                        for st, p in (('pn_dendrite', pn_pops['ii']), ('orn', orn_pops['ii']))},
              every_fly={st: ms_check(p, glomeruli[k], n_boot, seed)
                         for st, p, k in (('pn_dendrite', pn_pops['ii'], 'pn_every_fly'),
                                          ('orn', orn_pops['ii'], 'orn_every_fly'))})
    ms['flag'] = ms_flag(ms['common19']['pn_dendrite'], ms['common19']['orn'])
    out['ms_check'] = ms
    sides = {rd: Sides(pn_pops[rd], halves, sp['odors'], reading=reading_of(sp['glomeruli']))
             for rd, sp in readings.items()}
    cmp_rd = [rd for rd, sp in readings.items() if sp['base'] != 'megamat']
    record = [rd for rd in ('i', 'ii', 'i_noaphe', 'ii_noaphe') if rd in readings]
    all_ii = sides['ii']
    for pulse, tabs in tables.items():
        errs = read_errors(tabs, sides, seeds, all_for=('i', 'ii'))
        ferrs = read_errors(fly_tables[pulse], sides, seeds)
        spread = {rd: spread_of(ferrs[rd]) for rd in readings}
        bar = {rd: bar_of(spread[rd], spread[bar_reading(rd)]) for rd in cmp_rd}
        rec = dict(errors=errs, fly_errors=ferrs, spread=spread, bar=bar)
        if fly_tables_b is not None:
            fb = read_errors(fly_tables_b[pulse], {'ii': sides['ii']}, seeds)
            rec['fly_errors_b'] = fb
            rec['spread_b'] = dict(ii=spread_of(fb['ii']), bar_ii=bar_of(spread_of(fb['ii']), spread['megamat']))
        order = {rd: order_agreement(errs[rd]) for rd in cmp_rd}
        near_raw = {rd: {k: nearer(strength_of(errs[rd][a]), strength_of(errs[rd][b]), bar[rd])
                         for k, (a, b) in COMPARISONS.items()} for rd in cmp_rd}
        near, rev = {}, {}
        for rd in record:
            r28 = rd + '_28'
            near[rd] = {k: with_shared28(v, near_raw.get(r28, {}).get(k)) for k, v in near_raw[rd].items()}
            rev[rd] = [k for k in near_raw[rd] if near[rd][k] != near_raw[rd][k]]
        iii, ratios, Vs = {}, {}, {}
        for n, U in tabs.items():
            V = Vs[n] = read_table(U, all_ii.pops[None], all_ii.refs[None], all_ii.odors, CURVE_SEED_INDEX,
                                   curve_only=True)
            pm = pair_model(V, E)
            pm_own = pair_model(V, E_own)
            iii[n] = dict(error=pair_error(pm['ratio'], ent, pr['flies']['pn_dendrite']),
                          left_out=[list(x) for x in pm['left_out']], ratios=_series_records(pm['ratio']),
                          yardstick=pair_error(ent.loc[list(pm['ratio'].index), 'mean_ratio_orn']
                                               if len(pm['ratio']) else pd.Series(dtype=float),
                                               ent, pr['flies']['pn_dendrite']),
                          own_pn=dict(error=pair_error(pm_own['ratio'], own_pn, pr['own']['pn_dendrite']['flies']),
                                      left_out=[list(x) for x in pm_own['left_out']]))
            ratios[n] = dict(after_curve=panel_ratio_model(V, diag, glomeruli['pn_every_fly'], meg),
                             raw_hz=panel_ratio_model(U, diag, glomeruli['pn_every_fly'], meg),
                             noaphe=panel_ratio_model(V, na, glomeruli['pn_every_fly'], meg),
                             common19=panel_ratio_model(V, o22, glomeruli['common19'], o15),
                             common19_raw_hz=panel_ratio_model(U, o22, glomeruli['common19'], o15))
        if len(E) < PAIR_MIN_ENTRIES:
            models = {n: pair_model(Vs[n], E)['ratio'] for n in tabs
                      if n in (FAMILY_SETTING, FITTED_SETTING, TERM_100, 'R1', 'R3')}
            rec['iii_listing'] = pair_listing(ent, models)
        rfit = ratios[FITTED_SETTING]
        e_rec = dict(model=rfit['after_curve'], lo=ef['record']['lo'], hi=ef['record']['hi'])
        e_na = dict(model=rfit['noaphe'], lo=ef['noaphe']['lo'], hi=ef['noaphe']['hi'])
        letters = outcome_letters(step_r, identity_passed, {'i': near['i'], 'ii': near['ii']},
                                  {'i': order['i'], 'ii': order['ii']}, e_rec, marking=marking)
        letters_na = outcome_letters(step_r, identity_passed, {'i': near['i_noaphe'], 'ii': near['ii_noaphe']},
                                     {'i': order['i_noaphe'], 'ii': order['ii_noaphe']}, e_na, marking=marking)
        rec.update(order=order, near_raw=near_raw, near=near, reversed_by_28=rev, iii=iii, ratios=ratios,
                   e=e_rec, e_noaphe=e_na, letters=letters, letters_noaphe=letters_na)
        out['pulses'][pulse] = rec
    return out


def run_tables(diag: Sequence[str], reuse: bool = False) -> Tuple[dict, dict, dict, dict]:
    """Every setting's PN stage alone at both pulses, and the nine model flies at the family's setting with input (A)
    and (B) (ruling 2), saved to outputs/E200_diagnostic_odors_pn_stage/step1/ (parquet; with `reuse`, read back
    where saved): (tables, fly_tables, fly_tables_b, the stage's info)."""
    from experiments import E135_antennal_lobe_dendrites as E135
    stage, info = base_stage(diag)
    loc = H.outputs_dir(EXPERIMENT) / 'step1'
    loc.mkdir(parents=True, exist_ok=True)
    n_gl = len(combined_input(diag).index)
    inputs: Dict[str, Optional[dict]] = {'a': None, 'b': None}

    def flies(kind: str) -> dict:
        if inputs[kind] is None:
            inputs[kind] = (input_flies_combined(diag) if kind == 'a' else
                            input_flies_combined(diag, np.zeros((len(_fly_labels()), len(diag), n_gl))))
        return inputs[kind]

    def get(path: Path, make) -> pd.DataFrame:
        if reuse and path.exists():
            return pd.read_parquet(path)
        U = make()
        U.to_parquet(path)
        return U

    tables, fly_a, fly_b = {}, {}, {}
    for pulse in (HALF_SECOND, FLIES_PULSE):
        tables[pulse] = {n: get(loc / f'{n}_{pulse}.parquet', lambda: stage_rates(stage, n, pulse))
                         for n in SETTING_NAMES}
        for kind, dst, pre in (('a', fly_a, 'fly'), ('b', fly_b, 'flyB')):
            dst[pulse] = {f: get(loc / f'{pre}_{f}_{pulse}.parquet',
                                 lambda: stage_rates(E135.stage_on_input(stage, flies(kind)[f]), FAMILY_SETTING, pulse))
                          for f in _fly_labels()}
        print(f'{LABEL} step 1: the PN stage at the {pulse} pulse ({_now()})', flush=True)
    return tables, fly_a, fly_b, info


def _fly_labels() -> Tuple[str, ...]:
    from experiments import E147_megamat_input_flies as A147
    return tuple(A147.FLY_LABELS)


def part_step1(tables_planted: Optional[Mapping[str, pd.DataFrame]] = None, reuse: bool = False) -> dict:
    """Step 1 (and step 2 beside) under the final lock and Part I passed under it (`require_identity`): every setting's
    PN stage alone at both pulses and the nine model flies at the family's setting ((A) and (B)), read on every reading
    (`step1_record`); step1.json and step1_errors.csv. Where Part I passed under amendment a1 and not as locked, every
    letter and both files carry a1's marking (`a1_marking`)."""
    lock = require_lock(final=True)
    ident = require_identity(lock)
    marking = a1_marking(ident)
    f = out_dir() / 'readability.json'
    if not f.exists():
        raise PermissionError('step R has not run (--part readability)')
    rr = json.loads(f.read_text())
    if not rr['verdict']['step_r']:
        raise PermissionError('step R: not readable at the PN dendrites, outcome (z); nothing further runs')
    summ = lock['inventory']['summary']
    diag = diag_stimuli(lock)
    halves = summ['halves']['pn_dendrite']
    readings = step1_readings(diag)
    pn_pops, orn_pops = step1_populations(readings, diag, tables_planted)
    glomeruli = dict(shared28=list(summ['shared28']), pn_every_fly=list(summ['every_fly']['pn_dendrite']),
                     orn_every_fly=list(summ['every_fly']['orn']), common19=list(summ['common19']))
    orn_stimuli = orn_every_stimuli(lock, diag)
    check_label_sets(pn_pops['ii'], orn_pops['ii'], glomeruli, orn_stimuli, diag)
    tables, fly_a, fly_b, info = run_tables(diag, reuse=reuse)
    print(f'{LABEL} step 1: reading ({_now()})', flush=True)
    rec = step1_record(tables, fly_a, pn_pops, orn_pops, halves, readings, diag, t_seeds(), rr['verdict'],
                       glomeruli, orn_stimuli, identity_passed=True, fly_tables_b=fly_b, marking=marking)
    rows = []
    for pu, d in rec['pulses'].items():
        for kind, src in (('setting', d['errors']), ('fly', d['fly_errors']), ('fly_b', d.get('fly_errors_b', {}))):
            for rd, by in src.items():
                for n, hs in by.items():
                    for h, v in hs.items():
                        rows.append(dict(pulse=pu, reading=rd, kind=kind, table=n, half=h, **v, **marked_columns(rec)))
    pd.DataFrame(rows).to_csv(out_dir() / 'step1_errors.csv', index=False)
    rec.update(readings=readings, glomeruli=glomeruli, orn_stimuli=orn_stimuli, lock_sha256=lock['sha256'],
               identity=dict(lock_sha256=ident.get('lock_sha256'), time=ident.get('time'), passed=ident.get('passed'),
                             passed_as_locked=ident.get('passed_as_locked'), amendment=ident.get('amendment')),
               readability_lock_sha256=rr.get('lock_sha256'), stage_identity=info.get('identity'), time=_now(),
               host=_host(), **H.code_commits())
    _write_json(out_dir() / 'step1.json', rec)
    for pu, d in rec['pulses'].items():
        lt, ln = d['letters'], d['letters_noaphe']
        print(f"{LABEL} step 1 {pu}: {lt['text']}, beside {lt['beside_text']} (without aphe @ -4: {ln['text']}, "
              f"{ln['beside_text']}){as_locked_words(rec)}", flush=True)
    return rec


def marked_columns(rec: Mapping) -> dict:
    """The columns a results table's rows carry under amendment a1 ('amendment', 'as_locked_letter'); none
    otherwise."""
    if rec.get('amendment'):
        return dict(amendment=rec['amendment'], as_locked_letter=rec['as_locked']['letter'])
    return {}


def as_locked_words(rec: Mapping) -> str:
    """'; as locked, Part I failed ... (z)' after a letter under amendment a1 (a1's 'marking'); '' otherwise."""
    return f'; {A1_AS_LOCKED_WORDS}' if rec.get('amendment') else ''


def _step1() -> dict:
    import json
    f = out_dir() / 'step1.json'
    if not f.exists():
        raise PermissionError('step 1 has not run (--part step1)')
    return json.loads(f.read_text())


def part_step2() -> dict:
    """Step 2 from step1.json (it is read beside step 1): per pulse (d)'s comparisons on reading (i) (R3 against R1 and
    against a31.4; R1 against a31.4 and R3 against a1017fit beside) with the settings' errors and the bar, (e)'s ratios
    (the flies' interval, every setting's after the curve and in raw Hz, without aphe @ -4 and on the 19 common
    beside), the ms check and its flag; step2.json."""
    s1 = _step1()
    keys = ('R3_vs_R1', 'R3_vs_family', 'R1_vs_family', 'R3_vs_fitted')
    names = ('R1', 'R3', FAMILY_SETTING, FITTED_SETTING)
    out = dict(pulses={}, e_flies=s1['e_flies'], ms_check=s1['ms_check'])
    if s1.get('amendment'):
        out.update(amendment=s1['amendment'], as_locked=s1['as_locked'], as_locked_words=A1_AS_LOCKED_WORDS)
    suffix = f' {A1_MARK}' if s1.get('amendment') else ''
    for pu, d in s1['pulses'].items():
        dl, el = 'd' in d['letters']['beside'], 'e' in d['letters']['beside']
        out['pulses'][pu] = dict(
            d={rd: dict(near={k: d['near'][rd][k] for k in keys}, near_raw={k: d['near_raw'][rd][k] for k in keys},
                        errors={n: d['errors'][rd][n] for n in names}, bar=d['bar'][rd])
               for rd in ('i', 'i_noaphe')},
            d_letter=dl, d_text=f'(d){suffix}' if dl else None, e=d['e'], e_noaphe=d['e_noaphe'],
            e_letter=el, e_text=f'(e){suffix}' if el else None, ratios=d['ratios'])
    out.update(step1_time=s1.get('time'), lock_sha256=s1.get('lock_sha256'), time=_now(), host=_host(),
               **H.code_commits())
    _write_json(out_dir() / 'step2.json', out)
    for pu, d in out['pulses'].items():
        print(f"{LABEL} step 2 {pu}: (d) {d['d_text'] or 'not given'} ({d['d']['i']['near']}); (e) "
              f"{d['e_text'] or 'not given'} (a1017fit {d['e']['model']:.3f}, the flies {d['e']['lo']:.3f} to "
              f"{d['e']['hi']:.3f}){as_locked_words(out)}", flush=True)
    print(f"{LABEL} step 2 ms check: {s1['ms_check']['flag']['text']}", flush=True)
    return out


SCORE_SETTINGS: Tuple[str, ...] = SETTING_NAMES


def part_score() -> dict:
    """The letters at each pulse from step1.json (ruling 8): 'outcome' with the entry's letter (the half-second
    pulse's), the 3 s letter beside and whether they differ; the letters without aphe @ -4 and where they differ
    (ruling 10); the ms check's flag (ruling 9); score.json and score_table.csv (every setting's strength error on
    readings (i) and (ii) against each half at each pulse, with the bar, the 28 and the no-step yardstick). Under
    amendment a1 (step1.json's marking) 'outcome' and the table carry 'amendment' and the as-locked letter, and the
    letters are written "(x) under amendment a1" ('text', 'text_3s')."""
    s1 = _step1()
    P_ = s1['pulses']
    lt = {pu: d['letters'] for pu, d in P_.items()}
    ln = {pu: d['letters_noaphe'] for pu, d in P_.items()}
    hs, fs = lt.get(HALF_SECOND, {}), lt.get(FLIES_PULSE, {})

    def same(a, b):
        return a.get('letter') == b.get('letter') and sorted(a.get('beside', [])) == sorted(b.get('beside', []))

    flag = s1['ms_check']['flag']
    outcome = dict(letter=hs.get('letter'), by=hs.get('by'), beside=hs.get('beside', []),
                   letter_3s=fs.get('letter'), by_3s=fs.get('by'), beside_3s=fs.get('beside', []),
                   pulses_differ=not same(hs, fs),
                   noaphe_differs={pu: not same(lt[pu], ln[pu]) for pu in lt},
                   ms_flag=flag,
                   ms_named_in=([x for x in ('a', 'b', 'e') if x == hs.get('letter') or x in hs.get('beside', [])]
                                if flag.get('overlap') is False else []),
                   text=hs.get('text'), beside_text=hs.get('beside_text', []), text_3s=fs.get('text'),
                   beside_text_3s=fs.get('beside_text', []))
    if s1.get('amendment'):
        outcome.update(amendment=s1['amendment'], as_locked=s1['as_locked'], as_locked_words=A1_AS_LOCKED_WORDS)
    rows = []
    for pu, d in P_.items():
        for rd in ('i', 'ii', 'i_28', 'ii_28', 'i_noaphe', 'ii_noaphe'):
            for n in [x for x in SCORE_SETTINGS if x in d['errors'][rd]]:
                for h in ('fit', 'held'):
                    rows.append(dict(pulse=pu, reading=rd, setting=n, half=h,
                                     strength=d['errors'][rd][n][h]['strength'],
                                     matrix=d['errors'][rd][n][h]['matrix'], error=d['errors'][rd][n][h]['error'],
                                     bar=d['bar'][rd][h], spread_flies=d['spread'][rd][h],
                                     spread_megamat=d['spread'][bar_reading(rd)][h], order=d['order'][rd],
                                     **marked_columns(s1)))
        for rd in ('i', 'ii'):
            for h in ('fit', 'held'):
                for way in ('shared28', 'e134'):
                    rows.append(dict(pulse=pu, reading=rd, setting=f'no_step_{way}', half=h,
                                     strength=s1['no_step'][rd][way][h]['strength'],
                                     matrix=s1['no_step'][rd][way][h]['matrix'],
                                     error=s1['no_step'][rd][way][h]['error'], bar=d['bar'][rd][h],
                                     **marked_columns(s1)))
    pd.DataFrame(rows).to_csv(out_dir() / 'score_table.csv', index=False)
    out = dict(outcome=outcome, **({k: s1[k] for k in ('amendment', 'as_locked') if s1.get('amendment')}),
               letters=lt, letters_noaphe=ln,
               near={pu: d['near'] for pu, d in P_.items()}, reversed_by_28={pu: d['reversed_by_28'] for pu, d in P_.items()},
               order={pu: d['order'] for pu, d in P_.items()}, iii={pu: {n: d['iii'][n]['error'] for n in d['iii']}
                                                                    for pu, d in P_.items()},
               iii_yardstick=s1['iii']['yardstick'], iii_entries=s1['iii']['entries'],
               step1_time=s1.get('time'), lock_sha256=s1.get('lock_sha256'), time=_now(), host=_host(),
               **H.code_commits())
    _write_json(out_dir() / 'score.json', out)
    for pu in lt:
        x = lt[pu]
        print(f"{LABEL} score {pu}: {x['text']}, beside {x['beside_text']}; without aphe @ -4 {ln[pu]['text']}, "
              f"{ln[pu]['beside_text']}; {x['why']}", flush=True)
    print(f"{LABEL} the entry's letter: {outcome['text']}, 3 s {outcome['text_3s']}"
          f"{' (they differ)' if outcome['pulses_differ'] else ''}{as_locked_words(s1)}; ms check: {flag['text']}",
          flush=True)
    return out


# ---------------------------------------------------------------------------
# the archive's parameters (written after the score; no simulation and no reading)

PULSE_READINGS: Dict[str, str] = {
    HALF_SECOND: "E135's 'stage' reading: the PN rates' mean over 0 to 0.5 s minus the settled pre-odor mean over "
                 "-0.25 to 0 s",
    FLIES_PULSE: "E175's reading of the dendrites: the PN rates' mean over 0 to 3 s minus the settled pre-odor mean "
                 "over -0.25 to 0 s, the simulation to 3.25 s"}
INPUTS: Dict[str, str] = {
    'setting': "the lab's input: megamat's E107 panel_input, the diagnostics by E98's path",
    'fly': "model fly {f}, input (A): megamat's E147 input_fly, the diagnostics E98's input plus the fly's deviation",
    'fly_b': "model fly {f}, input (B): megamat's E147 input_fly, the diagnostics at the lab's input"}


def variant_rows(stems: Sequence[str], family_params: Mapping[str, float]) -> pd.DataFrame:
    """One row per saved PN table of step 1 (`stems`: the file names in outputs/<EXPERIMENT>/step1/ without
    '.parquet', '<setting>_<pulse>', 'fly_<f>_<pulse>' or 'flyB_<f>_<pulse>'), with every parameter of its PN stage as
    an absolute value: the family stage's (`family_params`, step1.json's stage_identity params) overridden by the
    setting's (`setting_params`), R3's per-glomerulus terms as JSON in 'pn_terms'."""
    rows = []
    for stem in stems:
        pulse = next((p for p in (HALF_SECOND, FLIES_PULSE) if stem.endswith('_' + p)), None)
        if pulse is None:
            raise ValueError(f'{stem}: no pulse in the name')
        head = stem[:-len(pulse) - 1]
        kind, fly, name = 'setting', '', head
        for pre, k in (('flyB_', 'fly_b'), ('fly_', 'fly')):
            if head.startswith(pre):
                kind, fly, name = k, head[len(pre):], FAMILY_SETTING
                break
        if name not in SETTING_NAMES:
            raise ValueError(f'{stem}: {name} is not a setting')
        sp = setting_params(name)
        par = {k: float(v) for k, v in family_params.items()}
        par.update(sp['params'])
        rows.append(dict(tag=stem, variant=stem, step='step1', kind=kind, setting=name, fly=fly,
                         input=INPUTS[kind].format(f=fly), pulse=PULSE_SECONDS[pulse], reading=PULSE_READINGS[pulse],
                         **{k: par[k] for k in ('pn_inhadd', 'pn_inhsc', 'ln_inhsc', 'ln_inhadd', 'pn_tanhsc')},
                         pn_terms='' if sp['terms'] is None else json.dumps(sp['terms'], sort_keys=True),
                         model="the family's PN stage alone (E135's family_stage('megamat', 'real')), no KC",
                         stimuli="megamat's 17 and the 24 diagnostics", source=sp['source']))
    return pd.DataFrame(rows)


def part_variants() -> pd.DataFrame:
    """The parameters of every saved PN table of step 1, for the model-output archive: variants.csv (`variant_rows`)
    and provenance.json (the run's commits, lock and stage from step1.json, the settings' sources) in
    results/<EXPERIMENT>/. Reads only step1.json and the table names; no simulation."""
    s1 = _step1()
    loc = H.outputs_dir(EXPERIMENT) / 'step1'
    stems = sorted(p.stem for p in loc.glob('*.parquet'))
    if not stems:
        raise FileNotFoundError(f'{loc}: no PN tables (step 1 writes them)')
    fam = s1['stage_identity']['params']
    df = variant_rows(stems, fam)
    df.to_csv(out_dir() / 'variants.csv', index=False)
    run = {k: s1.get(k) for k in ('time', 'host', 'lock_sha256', 'queue_commit', 'queue_dirty', 'pyolfsysm_commit',
                                  'pyolfsysm_dirty', 'al_analysis_commit', 'al_analysis_dirty', 'hong2p_commit',
                                  'hong2p_dirty')}
    prov = dict(experiment=EXPERIMENT, script=SCRIPT, tables=f'outputs/{EXPERIMENT}/step1/ (<tag>.parquet: the '
                'stage\'s glomeruli x stimuli, PN rates in Hz after the pulse\'s reading)',
                regenerate=f'./venv/bin/python -u -m experiments.{EXPERIMENT} --part step1 at the run\'s queue_commit, '
                           'under its lock', step1_run=run, family_stage=dict(params=fam, identity=s1['stage_identity']),
                settings={n: setting_params(n) for n in SETTING_NAMES}, pulses=PULSE_SECONDS,
                readings=PULSE_READINGS, amendment=s1.get('amendment'), written=_now(), host=_host(),
                **{f'written_{k}': v for k, v in H.code_commits().items()})
    _write_json(out_dir() / 'provenance.json', prov)
    print(f'{LABEL} variants: {len(df)} tables, variants.csv and provenance.json ({_now()})', flush=True)
    return df


PARTS: Tuple[str, ...] = ('inventory', 'lock', 'amend_a1', 'readability', 'identity', 'step1', 'step2', 'score',
                          'variants')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    ap.add_argument('--reuse', action='store_true', help="step1: read the PN stages back where saved")
    a = ap.parse_args(argv)
    if a.part == 'step1':
        part_step1(reuse=a.reuse)
        return
    {'inventory': part_inventory, 'lock': write_lock, 'amend_a1': part_amend_a1, 'readability': part_readability,
     'identity': part_identity, 'step2': part_step2, 'score': part_score, 'variants': part_variants}[a.part]()


if __name__ == '__main__':
    main()
