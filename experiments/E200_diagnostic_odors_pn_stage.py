#!/usr/bin/env python3
"""E200, the antennal lobe's stage on the diagnostic odors, at the ORN terminals and the PN dendrites: the lab's
diagnostic odors, recorded in megamat's own flies at both stages and never read at the dendrites, read as a panel, and
the PN stage alone at saved values against them (experiment_priorities.md E200; planned by a Fable subagent,
claude-fable-5-2, spawned from hal 2026-12-21 19:31; moved in and claimed by hal 2026-12-21 19:50; the planner's full
text in the shared directory's notes/E200_to_E202_entries_planner.md). No mushroom-body run, no fit, no search, no input
factor, no olfsysm change.

STUB (interface first): the parts' signatures and docstrings; bodies raise NotImplementedError until implemented.

The design (the entry's; the lock, experiments/E200_lock.json, fixes every definition before any response value of the
diagnostic rows is read):
- step 0, the inventory (labels only): the `glomeruli_diagnostics` and `megamat` rows of al_analysis's
  sent_to_remy/2023-10-29 tables (GH146: the PN dendrites; pebbled: the ORN terminals), read through E134's copies
  (data_prep/stage_population_data.py's `gh146_copy`); the flies at each stage, the odors and concentrations of each
  panel, the glomeruli both stages share with the model's input, the odors given in both panels and at which
  concentrations, the order of the two panels in each fly where the tables tell it, and which odors E98's input path
  gives a model input for. No response value is read (`labels_only` guards it).
- step R, readability (no model): the floor and the halves of the diagnostics at both stages, by the entry's
  "readable" (`readable`): one half of the dendrite flies as the prediction for the other reads under 1 (one-fly
  units); 12 or more odors have a response by the stage's criterion in 5 of 7 flies; the two halves order the settings
  alike at 0.8 or more (rule 2; read at step 1, once the settings are run). Stop rule: not readable at the dendrites
  gives outcome (z).
- Part I, the identity: megamat's rows through this path return megamat's PN-dendrite values of record (E135's step 1,
  the family's and the fitted model's) within the lock's tolerance; otherwise outcome (z).
- step 1: each saved setting's PN stage alone (E135's `PNStage`, olfsysm's ORN, LN and PN layers, no KC) at the
  half-second pulse and at 3 s with E175's reading of the dendrites, on readings (i) the diagnostics alone, (ii)
  megamat and the diagnostics as one panel in the same flies, (iii) the concentration pairs, low over high per
  responding glomerulus, at the dendrites against the ORN terminals; the ORN terminals as the no-step yardstick; the
  spread the SD over the nine model flies with each ORN fly's own input (E147's inputs).
- step 2, beside: E135's rungs R1 and R3 on the diagnostics; the diagnostics' dendrite responses as a multiple of
  megamat's in the same flies, at each setting against the flies' interval.

Parts (CLI `--part`):
- inventory: step 0 (labels and counts only), its tables in results/E200_diagnostic_odors_pn_stage/ and the lock's
  draft;
- lock: the lock (draft while OPEN_POINTS is not empty; final otherwise) to experiments/E200_lock.json and
  results/.../lock.json, the same bytes; commit the copy;
- readability: step R (needs the final, committed lock);
- identity: Part I (needs the final lock and a readable step R);
- step1, step2: the settings' reads (need Part I passed);
- score: the outcome letters from what exists.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E200_diagnostic_odors_pn_stage --part inventory
    ./venv/bin/python -u -m experiments.E200_diagnostic_odors_pn_stage --part lock     # then commit the lock
    ./venv/bin/python -u -m experiments.E200_diagnostic_odors_pn_stage --part readability
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E200_diagnostic_odors_pn_stage --part identity
"""
from __future__ import annotations

import argparse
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

DIAG = 'glomeruli_diagnostics'
MEGAMAT = 'megamat'
KINDS: Dict[str, str] = {'pn_dendrite': 'GH146', 'orn': 'pebbled'}

# "readable" (the entry's)
READABLE_HALF_MAX = 1.0
READABLE_MIN_ODORS = 12
READABLE_MIN_FLIES = 5
READABLE_ORDER_MIN = 0.8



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


def part_inventory() -> dict:
    """Step 0: `inventory`'s tables to results/E200_diagnostic_odors_pn_stage/inventory_<name>.csv and
    inventory.json (the summary, the sources' sha256, the reads before the lock), and the open points it finds
    (OPEN_POINTS, the lock's draft)."""
    inv = inventory()
    d = out_dir()
    for name, t in inv.items():
        t.to_csv(d / f'inventory_{name}.csv', index=False)
    rec = dict(experiment=EXPERIMENT, part='inventory', summary=inventory_summary(inv),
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
        "both stages hold (aphe @ -5 and CO2 @ 0 are at the ORN terminals only and are left out) and on megamat's 17."),
    'glomeruli': (
        "The universe is the 28 glomeruli the GH146 and pebbled tables and the model's 36 input glomeruli share (E90's "
        "`shared_glomeruli`). Each stage is read by its reading of record (E134's DEFAULT_READINGS, 'every_fly': the "
        "glomeruli every fly of the stage has, within the model's): 22 at the dendrites, 22 at the ORN terminals (lists "
        "in the inventory). The 28 ('curve_noise_shared28') go beside (open point 6)."),
    'input': (
        "Megamat: E107's `panel_input('megamat')` (the model's megamat input of record, 36 glomeruli). The diagnostics: "
        "E98's path, the megamat session's 'glomeruli_diagnostics' columns of olfsysm's "
        "pyolfsysm/data/internal/megamat_mean_est_spike_deltas.csv (E100's `session_inputs`), on the same 36 glomeruli; "
        "it covers all 24 stimuli, every glomerulus with an entry. Nothing is fitted or scaled. The two panels run as "
        "one input: the LN layer reads each odor alone, so no odor's PN rates depend on another's (checked in Part I)."),
    'pn_stage': (
        "The PN stage alone: E135's `PNStage` (olfsysm's ORN, LN and PN layers, checked against olfsysm by its "
        "`check_identity`), built from the family's model (E135's `family_stage('megamat', 'real')`), no KC. At the "
        "half-second pulse the PN dendrites' reading of record (E135's 'stage' window: 0 to 0.5 s closed, minus the "
        "settled pre-odor mean over -0.25 to 0 s). At megamat's 3 s pulse (E175's reading of the dendrites: the "
        "simulation to 3.25 s, the PN rates' mean over 0 to 3 s closed minus the same settled pre-odor mean)."),
    'settings': (
        "pn_inhadd at 31.4088 (the family: olfsysm's default, pn_inhsc 368.6631), 100, 314, 1000, 3141 and 10,000, "
        "each with pn_inhsc = E77's `inhsc_for(term)` (gain x1; E174's `Cell.pn_kws`); 1017 with the fitted PN gain "
        "(E136's A1 at its classed point: pn_inhadd 1017.303, pn_inhsc 598.854, through E174's `setting_labels`); "
        "E174's gains x0.36, x2.4 and x6 on `inhsc_for` at 1000 and at 3141; E135's R1 (its five global parameters) "
        "and R3 (R1 with its 28 gains and 4 lateral terms) as fitted to all 7 dendrite flies and all 17 megamat odors "
        "(E135's step1_fits.json 'all_flies'/'all', as E135 took the odors outside megamat). Fifteen settings, every "
        "one at both pulses. No scale factor: the stage's curve is set on pooled values and absorbs a scale."),
    'readings': (
        "(i) the diagnostics alone (24 stimuli); (ii) megamat and the diagnostics as one panel in the same flies (41 "
        "stimuli, ms @ -3 once in each panel, labelled by panel); (iii) the concentration pairs (2h, t2h, 2-but, 1-6ol "
        "at 10^-6 and 10^-3, va at 10^-4 and 10^-3; ms @ -3 in both panels beside as the no-change check), low over "
        "high for each responding glomerulus, at the dendrites against the ORN terminals (open point 7). Each model "
        "table is read as the dendrites' reading of record reads a run (E134's 'curve_noise' for 'pn_dendrite': one "
        "quantile curve set on the pooled values of the reading's stimuli against the flies', then the flies' "
        "measurement noise and criterion, seed index the wiring's). Strength by odor classes (E136's measure "
        "'strength'); the matrix view, sharing and breadth go beside."),
    'units_halves_spread': (
        "Errors in one-fly units of all the stage's flies (E136's convention: each half's curve and noise, all flies' "
        "units). The halves are E136's of record (= E135's): dendrites fit 2023-06-24/1, 2023-07-19/1, 2023-07-19/2 "
        "and held 2023-06-22/2, 2023-06-23/1, 2023-07-28/1, 2023-07-28/2; ORN terminals fit 2023-04-26/2, "
        "2023-05-08/1, 2023-05-08/3, 2023-05-09/1 and held the other five. The seed index of a reading is the T "
        "wiring's (E136's WIRINGS order: P3, P4, M2, M3), the error the mean over the four, as the record reads the "
        "PN dendrites. The spread: the SD (ddof 1) over the family's nine model flies (the PN stage at a31.4 with each "
        "ORN fly's own input, E147's f0 to f8) of a model fly's error, per reading, half and pulse (open points 2, 11)."),
    'readable': (
        "One half of the dendrite flies as the prediction for the other reads under 1 (E136's 'half_to_half'; open "
        "point 4); 12 or more of the 24 diagnostic stimuli have a response by the stage's criterion (2.0 trial-noise "
        "SD) in 5 or more of the 7 dendrite flies (open points 1, 5); the two halves order the settings alike at 0.8 or "
        "more (Spearman over the 15 settings; rule 2; open point 3). Read at both stages; the dendrites decide. At the "
        "ORN terminals the flies' count is the same share of their 9 flies, rounded up (7)."),
    'nearer': (
        "Setting A is nearer the dendrites than B on a reading when A's error is lower than B's by more than the spread "
        "against both halves (each half as the target). Halves that disagree (one beyond the spread, the other not, "
        "or opposite) are a near-tie, which turns no letter; both within the spread is 'not told apart'."),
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
        "The first of (z), (a), (b), (c) that applies; (d) and (e) beside. (z) not readable, or the identity fails. "
        "(a) the fitted model's setting (a1017fit) is nearer than the family's (a31.4) on reading (i) and on reading "
        "(ii). (b) a31.4 or a100 is nearer than a1017fit on reading (ii). (c) neither. (d) a rung with terms per "
        "glomerulus carries: R3 nearer than R1 on reading (i) (open point 12). (e) at a1017fit the diagnostics' dendrite "
        "responses as a multiple of megamat's lie under the flies' 90 % interval (open point 13). Letters at each pulse "
        "(open point 8)."),
    'stop_rules': (
        "Step R: not readable at the dendrites (the first two tests) gives (z) and the entry ends. Part I: a failure "
        "that stands gives (z). Nothing is fitted, searched or run in a mushroom body."),
    'realism': (
        "No KC is run and no APL16 read is made, so no band can be left. Both stages were given each stimulus at the "
        "same concentration, so no number rests on a stand-in (aphe @ -4 rests on 2 ORN flies, open point 10); paa is "
        "at 10^-5 on both sides. Hard to defend, named in advance: glomeruli named by the odors that are read, and dF/F "
        "in two compartments read as rates through one curve per stage."),
}

OPEN_POINTS: List[dict] = [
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
    """Every definition the entry fixes (DEFINITIONS), step 0's inventory, the settings and their parameters, the
    readings, Part I's record and tolerances, the outcomes, the stop rules, the open points (OPEN_POINTS) and the
    reads before the lock; 'status' 'draft' while open points remain, 'final' otherwise."""
    import json
    if inv is None:
        f = out_dir() / 'inventory.json'
        inv = json.loads(f.read_text()) if f.exists() else part_inventory()
    et = entry_text()
    note = H.shared_dir() / SPEC_NOTE
    status = STATUS_DRAFT if OPEN_POINTS else STATUS_FINAL
    return _js(dict(
        experiment=EXPERIMENT, status=status, canonical_name=CANONICAL_NAME, planner=PLANNER, entry=ENTRY,
        script=SCRIPT, entry_text=dict(source=PRIORITIES, sha256=_sha_text(et)),
        spec_note=dict(path=SPEC_NOTE, sha256=_sha256_file(note)),
        definitions=DEFINITIONS,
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
        open_points=OPEN_POINTS, reads_before_lock=list(READS_BEFORE_LOCK),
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
# the recordings (after the lock)

UNIT_OWN, UNIT_MEGAMAT, UNIT_BOTH = 'own', 'megamat', 'both'
UNIT_RULES: Tuple[str, ...] = (UNIT_OWN, UNIT_MEGAMAT, UNIT_BOTH)
CRITERION = 2.0                  # E134's glomerulus stages' criterion, trial-noise SD (D.CRITERIA)
PAIRS: Tuple[Tuple[str, float, float], ...] = (('2h', -6.0, -3.0), ('t2h', -6.0, -3.0), ('2-but', -6.0, -3.0),
                                               ('1-6ol', -6.0, -3.0), ('va', -4.0, -3.0))
REPEAT: Tuple[str, float] = ('ms', -3.0)
DIAG_ONLY_ORN: Tuple[str, ...] = ('aphe @ -5', 'CO2 @ 0')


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
                        tables: Optional[Mapping[str, pd.DataFrame]] = None):
    """One stage's recorded population on the stimuli of `panels` (megamat's 17 and / or the diagnostics `diag`) in
    one of UNIT_RULES (open point 1): 'own' each panel's trials' SD (one panel only), 'megamat' megamat's SD of
    record for every row, 'both' one SD over both panels' trials. `tables` planted sent_to_remy tables by kind
    (tests)."""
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


def readings_spec(diag: Sequence[str], units: Optional[Mapping[str, str]] = None) -> Dict[str, dict]:
    """The readings (i) and (ii) with their stimuli, panels and units (open point 1's proposal by default:
    (i) the diagnostics' own unit, (ii) megamat's)."""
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


def responding_flies(pop, odors: Sequence[str]) -> pd.Series:
    """Per stimulus, the number of flies in which at least one of the fly's glomeruli is above the criterion (open
    point 5's proposal)."""
    out = {}
    for o in odors:
        n = 0
        for t in pop.tables.values():
            if o in t.columns and (t[o].to_numpy(dtype=float) > float(pop.criterion)).any():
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
    """The entry's "readable": every half-as-prediction error under READABLE_HALF_MAX (open point 4: both
    directions), at least READABLE_MIN_ODORS responding stimuli, and, once step 1 is run, the halves' order of the
    settings at READABLE_ORDER_MIN or more (open point 3: not part of step R's stop rule)."""
    halves_ok = bool(len(half_errors) > 0 and all(np.isfinite(e) and e < READABLE_HALF_MAX for e in half_errors))
    odors_ok = bool(n_responding >= READABLE_MIN_ODORS)
    order_ok = None if order_agreement is None else bool(np.isfinite(order_agreement)
                                                         and order_agreement >= READABLE_ORDER_MIN)
    step_r = halves_ok and odors_ok
    return dict(halves=halves_ok, odors=odors_ok, order=order_ok, step_r=step_r,
                readable=bool(step_r and (order_ok is None or order_ok)))


def no_step(orn_pop, pn_pop, odors: Sequence[str], half: Optional[Sequence[str]] = None) -> dict:
    """The no-step yardstick (E134's flies_no_step): the ORN terminals' flies' mean views as the prediction of the
    dendrite flies (all, or `half`), in the dendrites' one-fly units (`P.no_step_score`)."""
    from experiments import E134_population_baseline as B
    from kcq import population_fit as P
    fu, _ = B.fly_side_read(orn_pop)
    sc = P.no_step_score(fu, reference_of(pn_pop, odors, half))
    return dict(error=float(sc.error), strength=float(sc.views.get('strength', np.nan)),
                matrix=float(sc.views.get('matrix', np.nan)))


def step_r_record(pops: Mapping[str, Mapping[str, object]], halves: Mapping[str, Mapping[str, Sequence[str]]],
                  odors: Mapping[str, Sequence[str]], n_boot: int = N_BOOT, seed: int = SEED) -> dict:
    """Step R from populations: per stage and reading ('i', 'ii'), the floor, the halves (`half_to_half`), the
    responding stimuli (reading (i)'s, counted on the diagnostics) and `readable`; the dendrites' reading (i) decides
    (`pops[stage][reading]`, `odors[reading]`, `halves[stage]`)."""
    out = {}
    for st, by in pops.items():
        out[st] = {}
        for rd, pop in by.items():
            hh = half_to_half(pop, halves[st], odors[rd])
            resp = responding_flies(pop, odors['i'])
            n_fl = len(pop.flies)
            need = READABLE_MIN_FLIES if st == 'pn_dendrite' else int(np.ceil(READABLE_MIN_FLIES / 7.0 * n_fl))
            n_resp = int((resp >= need).sum())
            out[st][rd] = dict(floor=floor_of(pop, odors[rd], n_boot, seed), halves=hh,
                               responding=resp.to_dict(), min_flies=need, n_responding=n_resp,
                               readable=readable([d['strength'] for d in hh.values()], n_resp))
    dec = out.get('pn_dendrite', {}).get('i', {}).get('readable', {})
    out['verdict'] = dict(step_r=bool(dec.get('step_r', False)), decides="the dendrites' reading (i)",
                          outcome=None if dec.get('step_r', False) else 'z')
    return out


def part_readability(tables: Optional[Mapping[str, pd.DataFrame]] = None) -> dict:
    """Step R on the diagnostics at both stages (no model), under the final lock: readability.json. Not readable at
    the dendrites: outcome (z), the entry ends."""
    lock = require_lock(final=True)
    diag = diag_stimuli(lock)
    spec = readings_spec(diag)
    halves = lock['inventory']['summary']['halves']
    pops = {st: {rd: recorded_population(st, sp['panels'], sp['unit'], diag, tables) for rd, sp in spec.items()}
            for st in KINDS}
    rec = step_r_record(pops, halves, {rd: sp['odors'] for rd, sp in spec.items()})
    rec.update(lock_sha256=lock['sha256'], time=_now(), host=_host(), **H.code_commits())
    _write_json(out_dir() / 'readability.json', rec)
    v = rec['verdict']
    print(f"{LABEL} step R: {'readable' if v['step_r'] else 'not readable: outcome (z)'}", flush=True)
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
    flies' units)."""

    def __init__(self, pop, halves: Mapping[str, Sequence[str]], odors: Sequence[str]):
        from kcq import stage_readings as R
        self.pop, self.odors = pop, list(odors)
        self.halves = {h: list(v) for h, v in halves.items()}
        self.pops = {h: R.subset_flies(pop, v) for h, v in self.halves.items()}
        self.pops[None] = pop
        self.refs = {h: reference_of(pop, odors, v) for h, v in self.halves.items()}
        self.refs[None] = reference_of(pop, odors)
        self.odors = list(self.refs[None].odors)

    def score(self, U: pd.DataFrame, half: Optional[str], seed_index: int):
        return read_table(U, self.pops[half], self.refs[half], self.odors, seed_index)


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
    """The entry's "nearer" (open point 11's proposal: each half's own spread): 'a' if a's error is lower than b's by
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


def order_agreement(errs: Mapping[str, Mapping[str, Mapping[str, float]]], view: str = 'strength') -> float:
    """Rule 2: Spearman's ρ over the settings between each setting's error against the fit half and against the
    held-out half (`errs` {setting: {half: {view: e}}})."""
    from scipy.stats import spearmanr
    names = list(errs)
    a = [errs[n]['fit'][view] for n in names]
    b = [errs[n]['held'][view] for n in names]
    return float(spearmanr(a, b).correlation)


# ---------------------------------------------------------------------------
# reading (iii) and step 2's ratio

def pair_ratios_flies(pop, glomeruli: Optional[Sequence[str]] = None, pairs=PAIRS, repeat=REPEAT) -> pd.DataFrame:
    """Per fly, pair and glomerulus, low over high (open point 7's proposal): rows fly, odor, glomerulus, low, high,
    ratio, for the glomeruli above the criterion at the high concentration in the flies' mean and a high value above
    0 in the fly; ms's repeat (diagnostics' ms @ -3 over megamat's) beside with kind 'repeat'. `pop` holds both
    panels (reading (ii)'s population)."""
    mean = pd.concat([t for t in pop.tables.values()], keys=list(pop.tables), names=['fly', 'unit']).groupby(
        level='unit').mean()
    rows = []
    for kind, items in (('pair', pairs), ('repeat', ((repeat[0], repeat[1], repeat[1]),))):
        for o, lo, hi in items:
            low, high = f'{o} @ {lo:g}', o
            if low not in mean.columns or high not in mean.columns:
                continue
            resp = [g for g in mean.index if mean.loc[g, high] > float(pop.criterion)
                    and (glomeruli is None or g in set(glomeruli))]
            for fly, t in pop.tables.items():
                for g in resp:
                    if g not in t.index:
                        continue
                    a, b = float(t.loc[g, low]), float(t.loc[g, high])
                    if np.isfinite(a) and np.isfinite(b) and b > 0:
                        rows.append(dict(fly=fly, kind=kind, odor=o, glomerulus=g, low=a, high=b, ratio=a / b))
    return pd.DataFrame(rows, columns=['fly', 'kind', 'odor', 'glomerulus', 'low', 'high', 'ratio'])


def pair_ratio_error(model: pd.Series, flies: pd.DataFrame) -> dict:
    """Reading (iii)'s error (open point 7's proposal): the root mean square over (odor, glomerulus) entries of the
    model's ratio minus the flies' mean ratio, over the root mean square distance of one fly's ratios from the other
    flies' mean (each fly's entries it has). `model` indexed (odor, glomerulus); `flies` `pair_ratios_flies`' pairs."""
    f = flies[flies.kind == 'pair']
    W = f.pivot_table(index='fly', columns=['odor', 'glomerulus'], values='ratio')
    m = W.mean(axis=0)
    d = (model.reindex(m.index) - m).to_numpy(dtype=float)
    err = float(np.sqrt(np.nanmean(d ** 2)))
    loo = []
    A = W.to_numpy(dtype=float)
    for i in range(A.shape[0]):
        others = np.nanmean(np.delete(A, i, axis=0), axis=0)
        loo.append(np.nanmean((A[i] - others) ** 2))
    unit = float(np.sqrt(np.nanmean(loo)))
    return dict(error=err / unit if unit > 0 else np.nan, rms=err, one_fly=unit, n_entries=int(np.isfinite(d).sum()))


def panel_ratio_flies(pop, diag: Sequence[str], glomeruli: Optional[Sequence[str]] = None, n_boot: int = N_BOOT,
                      seed: int = SEED, ci: float = CI) -> dict:
    """Step 2's ratio in the flies (open point 13's proposal): per fly the mean over the diagnostics and the glomeruli
    of the trial means over the same mean over megamat's 17; the flies' mean and its interval from resampled flies."""
    meg = megamat_stimuli()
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
                hi=float(np.nanquantile(draws, 1 - q)))


def panel_ratio_model(V: pd.DataFrame, diag: Sequence[str]) -> float:
    """The model's step-2 ratio: the mean over the diagnostics and glomeruli of its values (after reading (ii)'s
    curve, no noise; raw Hz beside) over the same mean over megamat's 17."""
    a = np.nanmean(V.reindex(columns=list(diag)).to_numpy(dtype=float))
    b = np.nanmean(V.reindex(columns=megamat_stimuli()).to_numpy(dtype=float))
    return float(a / b) if b != 0 else np.nan


# ---------------------------------------------------------------------------
# the outcomes

def outcome_letters(step_r: Mapping, identity_passed: Optional[bool], near: Mapping[str, Mapping[str, str]],
                    order_ok: Optional[bool] = None, ratio: Optional[Mapping] = None) -> dict:
    """The letters at one pulse: the first of (z), (a), (b), (c) that applies; (d) and (e) beside.

    Args:
        step_r: step R's verdict ({'step_r': bool}).
        identity_passed: Part I's result (None: not run).
        near: per reading ('i', 'ii') per comparison ('fitted_vs_family', 'family_vs_fitted', 'a100_vs_fitted',
            'R3_vs_R1') `nearer`'s answer, 'a' being the first-named setting.
        order_ok: readable's third test (open point 3, proposal (A): a failure gives (z)).
        ratio: step 2's {'model': the fitted model's ratio, 'lo': the flies' interval's lower end}.
    """
    out = dict(letter=None, beside=[], near_ties=[], why='')
    if not step_r.get('step_r', False):
        return dict(out, letter='z', why='not readable at the dendrites (step R)')
    if identity_passed is False:
        return dict(out, letter='z', why='the identity failed (Part I)')
    if order_ok is False:
        return dict(out, letter='z', why="the halves do not order the settings alike (readable's third test)")
    ni, nii = near.get('i', {}), near.get('ii', {})
    for rd, nn in (('i', ni), ('ii', nii)):
        for k, v in nn.items():
            if v == 'near_tie':
                out['near_ties'].append(f'reading ({rd}) {k}')
    if ni.get('fitted_vs_family') == 'a' and nii.get('fitted_vs_family') == 'a':
        out.update(letter='a', why='the fitted model nearer than the family on readings (i) and (ii)')
    elif nii.get('family_vs_fitted') == 'a' or nii.get('a100_vs_fitted') == 'a':
        out.update(letter='b', why='the family or 100 nearer than 1017 on reading (ii)')
    else:
        out.update(letter='c', why='the settings are not told apart')
    if ni.get('R3_vs_R1') == 'a':
        out['beside'].append('d')
    if ratio is not None and np.isfinite(ratio.get('model', np.nan)) and ratio['model'] < ratio['lo']:
        out['beside'].append('e')
    return out


COMPARISONS: Dict[str, Tuple[str, str]] = {'fitted_vs_family': (FITTED_SETTING, FAMILY_SETTING),
                                           'family_vs_fitted': (FAMILY_SETTING, FITTED_SETTING),
                                           'a100_vs_fitted': (TERM_100, FITTED_SETTING),
                                           'R3_vs_R1': ('R3', 'R1')}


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


def recordings_identity(tables: Optional[Mapping[str, pd.DataFrame]] = None, tol: Mapping[str, float] = None) -> dict:
    """The megamat rows through this path (megamat's unit) against E134's populations of record, per stage: the
    largest absolute difference of the flies' tables (the ORN terminals' record is olfdb's CSV copy of the same file,
    rounded to its digits)."""
    from data_prep import stage_population_data as D
    tol = dict(IDENTITY_RECORDINGS_TOL) if tol is None else dict(tol)
    out = {}
    for st in KINDS:
        mine = recorded_population(st, [MEGAMAT], UNIT_MEGAMAT, [], tables)
        rec = D.load_population(st, MEGAMAT, 'wild_type')
        dmax, missing = 0.0, []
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
                dmax = max(dmax, float(np.max(np.abs(a[ok] - b[ok]))))
        out[st] = dict(max_abs_diff=dmax, missing=missing, tol=tol[st], ok=bool(not missing and dmax <= tol[st]))
    out['passed'] = bool(all(v['ok'] for v in out.values()))
    return out


def part_identity() -> dict:
    """Part I, under the final lock and a readable step R: (0) the recordings (`recordings_identity`); (1) megamat's
    PN rates from the panels run together against megamat run alone, every setting and pulse; (2) E135's step-1 R0
    point and its two directions by E135's own cross-fit on this path's megamat table; (3) megamat's PN dendrites'
    strength error through this path at IDENTITY_RECORD's four points, mean over T against E136's held-out half.
    identity.json; a failure that stands is outcome (z)."""
    import json
    from experiments import E135_antennal_lobe_dendrites as E135
    from experiments import E136_stage_population_fit as E136
    lock = require_lock(final=True)
    rr = json.loads((out_dir() / 'readability.json').read_text())
    if not rr['verdict']['step_r']:
        raise PermissionError('step R read the diagnostics not readable: outcome (z), nothing further runs')
    diag = diag_stimuli(lock)
    rec = dict(recordings=recordings_identity())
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
    rec['passed'] = bool(rec['recordings']['passed'] and rec['rates']['passed'] and rec['e135']['passed']
                         and rec['record']['passed'])
    rec.update(stage_identity=info.get('identity'), lock_sha256=lock['sha256'], time=_now(), host=_host(),
               **H.code_commits())
    _write_json(out_dir() / 'identity.json', rec)
    print(f"{LABEL} Part I: {'passed' if rec['passed'] else 'FAILED'}", flush=True)
    return rec


# ---------------------------------------------------------------------------
# steps 1 and 2 (after Part I)

def require_identity() -> dict:
    import json
    f = out_dir() / 'identity.json'
    if not f.exists():
        raise PermissionError('Part I has not run (--part identity)')
    rec = json.loads(f.read_text())
    if not rec.get('passed'):
        raise PermissionError('Part I failed: outcome (z), nothing further runs')
    return rec


OLFDB_DIAG_PANEL = 'diagnostics'      # olfdb dataset 1's name of the panel


def diag_deviations(labels: Sequence[str], df: Optional[pd.DataFrame] = None, F: Optional[dict] = None) -> np.ndarray:
    """Open point 2's proposal (A): each input fly's deviation on the diagnostics by E147's 'repro' rule, flies (E147's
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
    """The nine input flies on the combined input (open point 2, proposal (A)): megamat's columns E147's
    `input_fly(f, 'megamat')` (its 'repro' deviations), the diagnostics' E98's input plus `diag_deviations`; the mean
    over the flies of every entry is the lab's input."""
    from experiments import E147_megamat_input_flies as A147
    lab = combined_input(diag)
    dd = diag_deviations(diag) if dev_diag is None else dev_diag
    out = {}
    for i, f in enumerate(A147.FLY_LABELS):
        m = A147.input_fly(f, 'megamat')
        m.columns = [H.odor_abbrev(c) for c in m.columns]
        x = lab.copy()
        x[list(m.columns)] = m.reindex(index=lab.index)[list(m.columns)].to_numpy(dtype=float)
        x[list(diag)] = lab[list(diag)].to_numpy(dtype=float) + dd[i].T
        out[f] = x
    return out


def readings_sides(pops: Mapping[str, object], halves: Mapping[str, Sequence[str]],
                   spec: Mapping[str, dict]) -> Dict[str, Sides]:
    """Per reading, the dendrite flies' `Sides`."""
    return {rd: Sides(pops[rd], halves, spec[rd]['odors']) for rd in spec}


def errors_for(tables: Mapping[str, pd.DataFrame], sides: Mapping[str, Sides], seeds: Sequence[int]) -> dict:
    """{reading: {name: `table_errors`}} for named tables."""
    return {rd: {n: table_errors(U, sd, seeds, halves=('fit', 'held', None)) for n, U in tables.items()}
            for rd, sd in sides.items()}


def pair_entries_model(V: pd.DataFrame, flies_pairs: pd.DataFrame) -> pd.Series:
    """The model's low over high on the flies' responding (odor, glomerulus) entries of reading (iii), from its values
    after reading (ii)'s curve (`read_table(..., curve_only=True)`)."""
    f = flies_pairs[flies_pairs.kind == 'pair'][['odor', 'glomerulus']].drop_duplicates()
    lo = {o: f'{o} @ {a:g}' for o, a, _ in PAIRS}
    vals = {}
    for o, g in zip(f.odor, f.glomerulus):
        if g in V.index and lo[o] in V.columns and o in V.columns and V.loc[g, o] > 0:
            vals[(o, g)] = float(V.loc[g, lo[o]] / V.loc[g, o])
    return pd.Series(vals, dtype=float)


def step1_record(tables: Mapping[str, Mapping[str, pd.DataFrame]], fly_tables: Mapping[str, Mapping[str, pd.DataFrame]],
                 pn_pops: Mapping[str, object], orn_pops: Mapping[str, object], halves: Mapping[str, Sequence[str]],
                 spec: Mapping[str, dict], diag: Sequence[str], seeds: Sequence[int], step_r: Mapping,
                 identity_passed: Optional[bool] = True, n_boot: int = N_BOOT, seed: int = SEED) -> dict:
    """Step 1 and step 2 from the PN tables (per pulse {setting: table}, per pulse {input fly: table at the family's
    setting}), the dendrite populations per reading (`pn_pops`), the ORN terminals' (`orn_pops`), the halves and the
    readings: per pulse and reading every setting's errors per half, the model flies' spread, the halves' order
    (rule 2), the comparisons by `nearer`, the no-step yardstick; reading (iii); step 2's ratio; the letters."""
    out = dict(pulses={})
    no = {rd: {h: no_step(orn_pops[rd], pn_pops[rd], spec[rd]['odors'], None if h == 'all' else halves[h])
               for h in ('fit', 'held', 'all')} for rd in spec}
    out['no_step'] = no
    pairs_flies = pair_ratios_flies(pn_pops['ii'])
    pairs_orn = pair_ratios_flies(orn_pops['ii'])
    ratio_flies = panel_ratio_flies(pn_pops['ii'], diag, n_boot=n_boot, seed=seed)
    ratio_orn = panel_ratio_flies(orn_pops['ii'], diag, n_boot=n_boot, seed=seed)
    orn_pairs_mean = pairs_orn[pairs_orn.kind == 'pair'].groupby(['odor', 'glomerulus']).ratio.mean()
    out['iii_no_step'] = pair_ratio_error(orn_pairs_mean, pairs_flies)
    out['ratio_flies'], out['ratio_orn'] = ratio_flies, ratio_orn
    sides = readings_sides(pn_pops, halves, spec)
    all_ii = sides['ii']
    for pulse, tabs in tables.items():
        errs = errors_for(tabs, sides, seeds)
        ferrs = errors_for(fly_tables[pulse], sides, seeds)
        spread = {rd: spread_of(ferrs[rd]) for rd in spec}
        order = {rd: order_agreement(errs[rd]) for rd in spec}
        near = {rd: {k: nearer(errs[rd][a], errs[rd][b], spread[rd]) for k, (a, b) in COMPARISONS.items()
                     if a in errs[rd] and b in errs[rd]} for rd in spec}
        iii, ratios = {}, {}
        for n, U in tabs.items():
            V = read_table(U, all_ii.pops[None], all_ii.refs[None], all_ii.odors, 0, curve_only=True)
            iii[n] = pair_ratio_error(pair_entries_model(V, pairs_flies), pairs_flies)
            ratios[n] = dict(after_curve=panel_ratio_model(V, diag), raw_hz=panel_ratio_model(U, diag))
        rfit = ratios.get(FITTED_SETTING, {}).get('after_curve', np.nan)
        letters = outcome_letters(step_r, identity_passed, near, order.get('i') is None or order['i'] >= READABLE_ORDER_MIN,
                                  dict(model=rfit, lo=ratio_flies['lo'], hi=ratio_flies['hi']))
        out['pulses'][pulse] = dict(errors=errs, fly_errors=ferrs, spread=spread, order=order, near=near, iii=iii,
                                    ratios=ratios, letters=letters)
    return out


def part_step1(tables_planted: Optional[Mapping[str, pd.DataFrame]] = None) -> dict:
    """Step 1 (and step 2 beside) under the final lock and a passed Part I, with the open points' proposals as coded
    (the lock's rulings decide where they differ): every setting's PN stage alone at both pulses and the nine model
    flies at the family's setting (the tables saved to outputs/E200_diagnostic_odors_pn_stage/step1/), read on
    readings (i) to (iii) (`step1_record`); step1.json and step1_errors.csv."""
    lock = require_lock(final=True)
    require_identity()
    import json
    rr = json.loads((out_dir() / 'readability.json').read_text())
    diag = diag_stimuli(lock)
    spec = readings_spec(diag)
    halves = lock['inventory']['summary']['halves']['pn_dendrite']
    pn_pops = {rd: recorded_population('pn_dendrite', sp['panels'], sp['unit'], diag, tables_planted)
               for rd, sp in spec.items()}
    orn_pops = {rd: recorded_population('orn', sp['panels'], sp['unit'], diag, tables_planted)
                for rd, sp in spec.items()}
    stage, info = base_stage(diag)
    flies_in = input_flies_combined(diag)
    loc = H.outputs_dir(EXPERIMENT) / 'step1'
    loc.mkdir(parents=True, exist_ok=True)
    tables, fly_tables = {}, {}
    for pulse in (HALF_SECOND, FLIES_PULSE):
        tables[pulse] = {n: stage_rates(stage, n, pulse) for n in SETTING_NAMES}
        fly_tables[pulse] = {}
        for f, x in flies_in.items():
            from experiments import E135_antennal_lobe_dendrites as E135
            fly_tables[pulse][f] = stage_rates(E135.stage_on_input(stage, x), FAMILY_SETTING, pulse)
        for n, U in tables[pulse].items():
            U.to_parquet(loc / f'{n}_{pulse}.parquet')
        for f, U in fly_tables[pulse].items():
            U.to_parquet(loc / f'fly_{f}_{pulse}.parquet')
    rec = step1_record(tables, fly_tables, pn_pops, orn_pops, halves, spec, diag, t_seeds(), rr['verdict'])
    rows = [dict(pulse=pu, reading=rd, setting=n, half=h, **v) for pu, d in rec['pulses'].items()
            for rd, by in d['errors'].items() for n, hs in by.items() for h, v in hs.items()]
    pd.DataFrame(rows).to_csv(out_dir() / 'step1_errors.csv', index=False)
    rec.update(lock_sha256=lock['sha256'], stage_identity=info.get('identity'), time=_now(), host=_host(),
               **H.code_commits())
    _write_json(out_dir() / 'step1.json', {k: v for k, v in rec.items()})
    for pu, d in rec['pulses'].items():
        print(f"{LABEL} step 1 {pu}: letter {d['letters']['letter']} {d['letters']['beside']}", flush=True)
    return rec


def part_step2() -> dict:
    """Step 2 is read beside step 1 (`part_step1`: R1 and R3 on the diagnostics, letter (d), and the ratio, (e))."""
    return part_step1()


def part_score() -> dict:
    """The letters per pulse from step1.json (written by step 1)."""
    import json
    rec = json.loads((out_dir() / 'step1.json').read_text())
    return {pu: d['letters'] for pu, d in rec['pulses'].items()}


PARTS: Tuple[str, ...] = ('inventory', 'lock', 'readability', 'identity', 'step1', 'step2', 'score')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    a = ap.parse_args(argv)
    {'inventory': part_inventory, 'lock': write_lock, 'readability': part_readability, 'identity': part_identity,
     'step1': part_step1, 'step2': part_step2, 'score': part_score}[a.part]()


if __name__ == '__main__':
    main()
