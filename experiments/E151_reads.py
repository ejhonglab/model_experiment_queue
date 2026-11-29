#!/usr/bin/env python3
"""E151's runner: part B's identity runs and reads of validation2's reading of the calyx with each ORN fly's own input
(experiment_priorities.md, E151; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-28 20:07;
hal's part, beside disco's experiments/E151_validation2_other_flies.py, which gives the settings and their sources, the
points and tags, the folders, the rows' columns, `is_held` and the lock, and atlas's experiments/E150_input_flies.py,
which gives validation2's input flies, E150's frozen frames; both are used as they are, and E150's runner,
experiments/E150_reads.py, and E147's, experiments/E147_reads.py, for the input checks, the hold, the claims and the
lanes).

A read is one model fly: a part-B setting (disco's PART_B_SETTINGS: 'B', 'D1.8', 'D5.8', 'S', 'N', 'G', all at
pn_inhadd 1000) on one T wiring with one of validation2's six input flies (atlas's `input_fly(fly, 'validation2')`),
both response rates re-held at validation2's operating point (E147's `hold_with_input`: E77's `hold_rates` on E83's
`build_simulator` with the input, the threshold with APL off, then the APL->KC scale with its tied scales, to E136's
`read_targets`, the breadth the lab input's), then built again at the held parameters and run with every stage saved
(E134's `build_family` and `run_stages`), which must give the hold's outputs exactly. Each setting is built as its saved
validation2 reading was (disco's `setting_source`), and its hold starts where that reading's started, the wiring's held
megamat point (E136's `start_params`), so that an input fly with no deviation reproduces the reading exactly:
- B (E139's B_inhadd1000): E136's A1 at E139's `point_z('B', 1000)`, as E139's `read_point` reads it;
- D1.8 and D5.8 (E141's doses): E136's A1 at E141's `arm_z`, as E141's `read_point` reads a dose;
- S, N and G (E141's forms): E141's own E136 arm (`arm_def`: S the hemibrain KC-KC matrix shuffled within type pairs,
  E122's `load_matrix('SH')`, seed E122.SH_SEED; N the matrix at x3.24 with APL on and x1 with APL off, through E136's
  'kckc_off_factor'; G APL's inhibition of the claws as a gain, E136's A2 kwargs and its claw reader), inside E136's
  `extra_arms`, at E141's `arm_z`, as E141's `read_point` reads a form.
The row's thr_factor and apl_factor are the hold's against that start; thr_vs_own and apl_vs_own are against the
setting's reading at the lab's input (`lab_reading`).

"Held" in the rows is disco's `is_held` (E150's rule: both rates within HOLD_TOL, 0.5 %, of their target fractions and
neither factor at a bound). Beside it 'held_counts' (the same on the response counts, E147's rule) and 'held_exact' (both
counts at their targets). Unheld reads are saved, kept and counted, never dropped.

Parts (CLI `--part`):
- inputs (no simulation): the input checks (`inputs_check`, E150's runner's `input_checks` on validation2: the
  zero-deviation input fly is the lab's input exactly; every input fly has the lab input's glomeruli and stimuli and no
  NaN; the mean over the flies is the lab's input; atlas's `identities` pass; with the lock, every frame's sha256 is the
  lock's).
- identity (disco's step 6, 6 runs): after the lock and the input checks, the zero-deviation input fly read as a read on
  P3 for each setting: its responses and spike counts in both conditions and every stage matrix the reference saved must
  equal the setting's saved validation2 reading on P3 (`lab_reading`: E139's or E141's read, locally or in the archive)
  with 0 differing entries. Every identity is run and recorded even when another fails; a failure is raised at the end.
  Their rows are in the reads' table (step 6, fly 'zero', input_variant 'zero'), their claims in claims/; the records in
  results/E151_validation2_other_flies/identity/identity_<lane>.json.
- reads (`--step 7`): one lane of the 144 reads (disco's `planned_points(7)`). They wait until every setting has an
  identity record (`require_identity`); a setting whose identity failed is not read (the entry's outcome (j): it gets no
  class) and is listed in the lane's summary.
Every step's points must be the lock's (its part_b points, `check_lock_points`).

Lanes and claims (E147's runner): a lane is '<host>' or '<host>-<n>' (E147's `lane_name`), so that two lanes never write
one table; each read is claimed by mkdir of results/.../claims/<tag>/ before it starts and skipped when claimed elsewhere
or done (its row in any lane's reads_*.csv, disco's `reads_table`); `--reverse` takes the list from its other end, so that
two lanes meet in the middle; `--reclaim` retakes this lane's own stale claims only (a lane stopped by a crash), never
another lane's (E147's `claim`). A failed read releases its claim. One process runs a lane's reads one after another;
each read's simulators are dropped and collected before the next is built (pyolfsysm's fixed-parameter simulator is a
reference cycle; E136's `_rebuild`, queue c51ee3e).

Outputs:
- outputs/E151_validation2_other_flies/step<k>/<setting>/validation2/<wiring>/<fly>/ (disco's `run_dirs`; local, large):
  each read in E134's step-3 layout (every stage, the units' metadata, the input), with its twin in the model-output
  archive (data/model_outputs/E151_validation2_other_flies/...; `--no-archive` keeps it local); the identity runs in
  step6/.
- <shared>/results/E151_validation2_other_flies/ (compact): reads_<host>_<lane>.csv (disco's READ_COLUMNS first, then
  this runner's columns; the identity runs' rows too), provenance_read_<host>_<lane>.json, claims/; identity/
  (identity_<lane>.json: the identity records and the input checks).

Holds (CLAUDE.md, the entry): no olfsysm change (pn_inhadd and pn_inhsc are options at olfsysm b1e89d7; the wirings keep
'first' claws, pinned, as the family's fits have them); nothing fitted, searched or weighted (the inputs are atlas's, the
recorded flies' own deviations); nothing fitted to or chosen by a held-out panel; no run on the APL16 input; Pratyush's
hemibrain only.

Usage (from the repository root, with -m, so that a worktree's own experiments/ package is the one imported; a
validation2 read takes about 230 to 265 s at 16 threads on viki, about 500 s on hal):
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E151_reads --part identity --lane <host>[-<n>] [--reverse]
    ... --part reads --step 7 --lane <host>[-<n>] [--reverse] [--reclaim] [--max-reads N]
    ./venv/bin/python -u -m experiments.E151_reads --part inputs          # the input checks alone, no simulation
"""
from __future__ import annotations

import argparse
import contextlib
import gc
import json
import os
import socket
import sys
import time
from pathlib import Path
from typing import Dict, Iterator, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E151_validation2_other_flies'
SCRIPT = 'experiments/E151_reads.py'
LABEL = 'E151'
INPUT = 'validation2'
IDENTITY_STEP = 6
READ_STEPS: Tuple[int, ...] = (7,)
IDENTITY_DIR = 'identity'
# where every setting's hold starts (its saved validation2 reading's start): E136's `start_params`
START = 'held_megamat_point'


# ---------------------------------------------------------------------------
# disco's and atlas's modules, E150's and E147's runners, E136 on its measure

def disco():
    """disco's experiments/E151_validation2_other_flies.py: the settings (PART_B_SETTINGS, `setting_source`), the input
    (PART_B_INPUT, `input_fly_labels`, IDENTITY_FLY, IDENTITY_WIRING), the points and tags (`planned_points`, `Point`,
    `point_tag`, `parse_tag`, `read_extra`), the folders (`results_dir`, `run_dirs`), the rows (`reads_table`,
    READ_COLUMNS, PARAM_KEYS, `is_held`, HOLD_TOL) and the lock (`require_lock`)."""
    from experiments import E151_validation2_other_flies as M
    return M


def atlas():
    """atlas's experiments/E150_input_flies.py: validation2's input flies (`input_flies`, `input_fly`,
    `zero_deviation_input`), E150's frozen frames."""
    from experiments import E150_input_flies as I
    return I


def e150r():
    """E150's runner (experiments/E150_reads.py): the input checks and the small helpers this runner shares."""
    from experiments import E150_reads as E150R
    return E150R


def e147r():
    """E147's runner (experiments/E147_reads.py): `hold_with_input`, `held_flags`, `e136`, the lanes and claims."""
    from experiments import E147_reads as E147R
    return E147R


def e136():
    """E136's module on its adopted measure for a block (E147's runner's `e136`: measure_strength/)."""
    return e147r().e136()


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _read_json(path: Path) -> dict:
    return json.loads(path.read_text()) if path.exists() else {}


def _write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(obj, indent=1, default=lambda x: x.item() if hasattr(x, 'item') else str(x)) + '\n')
    os.replace(tmp, path)


def commits() -> Dict[str, object]:
    """The checkouts' commits and dirty flags (E150's runner's `commits`: `H.code_commits()`, scalars only, once per
    process)."""
    return e150r().commits()


def lane_name(lane: Optional[str] = None) -> str:
    """The lane: '<host>' (the default) or '<host>-<n>' of this host (E147's `lane_name`)."""
    return e147r().lane_name(lane)


def claim(tag: str, lane: str, root: Path, reclaim: bool = False) -> bool:
    """A read claimed by mkdir of <root>/claims/<tag>/ (E147's `claim`: `reclaim` retakes this lane's own claims only)."""
    return e147r().claim(tag, lane, root, reclaim)


def tag_of(pt) -> str:
    """A point's tag (disco's `point_tag`)."""
    return disco().point_tag(pt.setting, pt.fly, pt.wiring)


def dirs_of(pt) -> List[Path]:
    """A point's run folders (disco's `run_dirs`: the local one, then the archive's twin)."""
    return disco().run_dirs(pt.step, pt.setting, pt.input, pt.wiring, pt.fly)


def _ratio(a, b) -> float:
    return e150r()._ratio(a, b)


# ---------------------------------------------------------------------------
# the inputs

def input_of(fly: str) -> pd.DataFrame:
    """Input fly `fly`'s model input on validation2 (atlas's `input_fly`, E150's frozen frame); the zero-deviation input
    (atlas's `zero_deviation_input`, the lab's input) for disco's IDENTITY_FLY."""
    if fly == disco().IDENTITY_FLY:
        return atlas().zero_deviation_input(INPUT)
    return atlas().input_fly(fly, INPUT)


def lock_input_section(lock: Mapping) -> dict:
    """The lock's record of validation2's input frames, in E150's form (its 'input_flies' section of validation2:
    inputs_sha256, lab_input_sha256, zero_deviation_sha256): the lock's part_b.input_flies (that section, or a mapping
    holding it under 'validation2'), else its top-level input_flies.validation2. RuntimeError where neither is there."""
    b = lock.get('part_b') or {}
    for sec in (b.get('input_flies'), (lock.get('input_flies') or {})):
        if not isinstance(sec, Mapping) or not sec:
            continue
        if isinstance(sec.get(INPUT), Mapping):
            sec = sec[INPUT]
        if 'inputs_sha256' in sec:
            return dict(sec)
    raise RuntimeError("the lock has no record of validation2's input frames (part_b.input_flies or "
                       'input_flies.validation2, with inputs_sha256)')


def inputs_check(lock: Optional[Mapping] = None) -> dict:
    """The input flies before any read: disco's `input_fly_labels()` are atlas's flies of validation2, then E150's
    runner's `input_checks` on validation2 (the zero-deviation input fly is the lab's input exactly; every fly has the
    lab input's glomeruli and stimuli and no NaN; the mean over the flies is the lab's input; atlas's `identities`
    pass), against the lock's frames (`lock_input_section`) where `lock` is given. RuntimeError otherwise."""
    flies = tuple(atlas().input_flies(INPUT))
    if flies != tuple(disco().input_fly_labels()):
        raise RuntimeError(f"atlas's input flies {flies} are not disco's {disco().input_fly_labels()}")
    sec = None if lock is None else {'input_flies': {INPUT: lock_input_section(lock)}}
    return e150r().input_checks(INPUT, sec)


# ---------------------------------------------------------------------------
# the settings

def setting_model(setting: str) -> dict:
    """A part-B setting's model as its saved validation2 reading had it (disco's `setting_source`): dict(arm: E136's arm
    name, z: its coordinates, form_arm: E141's arm (None for E139's B), source: (experiment, variant), form, kckc_factor,
    kckc_off_factor, aplpn_factor, p0: None (E136's `start_params`, the held megamat point), start). E139's B is A1 at
    E139's `point_z`; E141's doses A1 at E141's `arm_z`; E141's forms their own arm (`E141.variant`, built in
    `model_context`) at `arm_z`. RuntimeError for an A1-arm setting unless E135 leaves A1 in its 'search' mode (as
    E139's and E141's `read_point` refuse)."""
    from experiments import E139_normalization_ladder as E139
    from experiments import E141_kckc_rise_forms as E141
    exp, name = disco().setting_source(setting)
    if exp == 'E139':
        s, rung = E139.parse_variant(name)
        z, arm, form_arm, form = E139.point_z(s, rung), 'A1', None, 'dose'
        kckc = float(E139.SETTINGS[s].get('kckc', 1.0))
        kckc_off, aplpn = kckc, float(E139.SETTINGS[s].get('aplpn', 1.0))
    elif exp == 'E141':
        form_arm = E141.parse_variant(name)
        d = E141.ARMS[form_arm]
        z, form = E141.arm_z(form_arm), d.form
        arm = 'A1' if d.form == 'dose' else E141.variant(form_arm)
        kckc = float(d.kckc)
        kckc_off, aplpn = float(d.kckc if d.kckc_off is None else d.kckc_off), float(E141.APLPN)
    else:
        raise ValueError(f'{setting=}: source {exp!r}')
    if arm == 'A1':
        with e136() as F:
            mode = F.require_e135()['mode']
        if mode != 'search':
            raise RuntimeError(f"A1's PN stage is E135's table (mode {mode!r}), which E136 does not build per input")
    return dict(arm=arm, z={k: float(v) for k, v in z.items()}, form_arm=form_arm, source=(exp, name), form=form,
                kckc_factor=kckc, kckc_off_factor=kckc_off, aplpn_factor=aplpn, p0=None, start=START)


@contextlib.contextmanager
def model_context(setting: str) -> Iterator[None]:
    """For the block, E136's ARMS holds an E141 form's own arm (E141's `arm_def`, inside E136's `extra_arms`, as E141's
    `read_point` builds it: S's matrix is E122's `load_matrix('SH')`); nothing for an A1-arm setting."""
    m = setting_model(setting)
    if m['arm'] == 'A1':
        yield
        return
    from experiments import E136_stage_population_fit as F
    from experiments import E141_kckc_rise_forms as E141
    with F.extra_arms(E141.arm_def(m['form_arm'])):
        yield


def setting_fields(setting: str) -> dict:
    """The setting's descriptors in a read's row and run info: source_experiment, source_variant, form_arm, form,
    kckc_factor, kckc_off_factor, aplpn_factor (`setting_model`)."""
    m = setting_model(setting)
    return dict(source_experiment=m['source'][0], source_variant=m['source'][1], form_arm=m['form_arm'], form=m['form'],
                kckc_factor=m['kckc_factor'], kckc_off_factor=m['kckc_off_factor'], aplpn_factor=m['aplpn_factor'])


def lab_reading(setting: str, wiring: str) -> dict:
    """The setting's saved validation2 reading at the lab's input on a wiring, which an input fly with no deviation
    reproduces: E139's read of B_inhadd1000 (E139's `load_variant_run`) or E141's read of <arm>_inhadd1000 (E141's
    `load_variant_run`), each locally or in the archive. Returns dict(params, params_off, outputs: {'on', 'off'}:
    (responses, spike counts), run: the SavedRun with its stage matrices, source). FileNotFoundError where it is not
    saved."""
    from experiments import E139_normalization_ladder as E139
    from experiments import E141_kckc_rise_forms as E141
    exp, name = disco().setting_source(setting)
    with e136() as F:
        pt = F.ReadPoint(name, INPUT, wiring, None)
    run = (E139 if exp == 'E139' else E141).load_variant_run(pt)
    src = f'{exp} {name}_{INPUT}_{wiring}'
    if run is None:
        raise FileNotFoundError(f"{setting} {wiring}: the reading at the lab's input ({src}) is not saved")
    return dict(params={k: float(v) for k, v in run.info['params'].items()},
                params_off={k: float(v) for k, v in run.info['params_off'].items()},
                outputs={c: (run.conditions[c]['responses'], run.conditions[c]['spike_counts']) for c in ('on', 'off')},
                run=run, source=src)


_OWN: Dict[Tuple[str, str], Optional[dict]] = {}


def own_params(setting: str, wiring: str) -> Optional[dict]:
    """`lab_reading`'s params, params_off and source (cached; the run itself is not kept); None where it is not
    saved."""
    key = (setting, wiring)
    if key not in _OWN:
        try:
            r = lab_reading(setting, wiring)
            _OWN[key] = dict(params=r['params'], params_off=r['params_off'], source=r['source'])
            del r
        except FileNotFoundError:
            _OWN[key] = None
    return _OWN[key]


# ---------------------------------------------------------------------------
# one read

def hold(setting: str, wiring: str, orn: pd.DataFrame, lock134: Mapping, label: str = LABEL) -> dict:
    """Both rates of the setting's model (`setting_model`, inside `model_context` where the caller holds it) re-held on
    the wiring with input `orn` from the held megamat point (E147's `hold_with_input`). Returns its dict with 'model'
    (`setting_model`)."""
    m = setting_model(setting)
    h = e147r().hold_with_input(m['arm'], m['z'], wiring, INPUT, orn, m['p0'], lock134, label=label)
    return dict(h, model=m)


def simulate(setting: str, wiring: str, orn: pd.DataFrame, lock134: Mapping, label: str = LABEL) -> dict:
    """One model fly's runs: the setting's model on the wiring with input `orn`, both rates re-held (`hold`), built at
    the held parameters and both conditions run with every stage saved (E134's `build_family` and `run_stages`, the
    arm's claw reader), all inside `model_context`. Returns dict(out: E134's `run_stages` output, built, params,
    params_off, hold, kws: the model kwargs beside the family's, targets: (target_off, target_on, fraction_off,
    fraction_on), arm, z, start, p_start: the parameters the hold started from, off_extra: the APL-off condition's own
    parameters, pn: the PN normalization's terms, e135: E135's mode for an A1-arm setting). RuntimeError where the run
    differs from the hold's outputs."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    with model_context(setting):
        h = hold(setting, wiring, orn, lock134, label=label)
        m, hd, kws = h['model'], h['hold'], dict(h['kws'])
        p, poff = dict(hd['params']), dict(hd['params_off'])
        with e136() as F:
            built = B.build_family(wiring, INPUT, p, orn=orn, extra_kws=kws or None)
            out = B.run_stages(B.Point(F.PANEL, 'held', wiring), built, p, poff, claw_reader=F.claw_reader_of(m['arm']))
            e135 = None
            if F.base_arm(m['arm']) == 'A1':
                e = F.require_e135()
                e135 = dict(pn_mode=e['mode'], pn_rung=e['rung'], e135_outcome=e['outcome'])
                if F.a1_pn_check(built, wiring, INPUT) is not None:
                    raise RuntimeError(f"{label}: A1's PN stage is E135's table, not the searched normalization")
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hd[c][1]) or B._differ(out[c]['responses'], hd[c][0]):
            raise RuntimeError(f"{label} {c}: the saved run differs from the hold's outputs")
    return dict(out=out, built=built, params=p, params_off=poff, hold=hd, kws=kws, targets=tuple(h['targets']),
                arm=m['arm'], z=dict(m['z']), start=m['start'], p_start=dict(h['p0']), off_extra=h.get('off_extra'),
                pn=e150r().pn_terms(kws), e135=e135)


def read_row(pt, sim: Mapping, lane: str, seconds: float) -> dict:
    """A read's row: disco's READ_COLUMNS first, in its order, then E150's runner's columns (held_counts and held_exact
    and the tolerance, E136's arm and the setting's coordinates z_<name>, E135's mode for an A1-arm setting, where the
    hold started, the setting's reading at the lab's input: own_source, own_fixed_thr, own_wAPLKC_scale, thr_vs_own,
    apl_vs_own; the APL-off / APL-on rate ratio, the thread limit, the other parameters), then the setting's
    descriptors (`setting_fields`). 'held' is disco's `is_held` of the row."""
    from experiments.E77_input_screen import frame_sha256
    M = disco()
    out, p, poff, hd = sim['out'], sim['params'], sim['params_off'], sim['hold']
    n = e150r().n_responses
    n_on, n_off = n(out['on']['responses']), n(out['off']['responses'])
    t_off, t_on, f_off, f_on = sim['targets']
    b_thr, b_apl = bool(hd['at_bound_thr']), bool(hd['at_bound_apl'])
    held_exact, held_counts = e147r().held_flags(n_on, n_off, int(t_on), int(t_off), b_thr or b_apl, M.HOLD_TOL)
    rate = {c: float((out[c]['responses'].to_numpy(dtype=float) > 0.5).mean()) for c in ('on', 'off')}
    vals = dict(tag=tag_of(pt), **M.read_extra(pt), wiring=pt.wiring,
                **{k: float(p[k]) for k in M.PARAM_KEYS}, **{f'off_{k}': float(poff[k]) for k in M.PARAM_KEYS},
                thr_factor=float(hd['thr_factor']), apl_factor=float(hd['apl_factor']), n_on=n_on, n_off=n_off,
                target_on=int(t_on), target_off=int(t_off), frac_on_target=float(f_on), frac_off_target=float(f_off),
                at_bound_thr=b_thr, at_bound_apl=b_apl, held=None, rate_on=rate['on'], rate_off=rate['off'],
                max_count_on=float(out['on']['spike_counts'].to_numpy(dtype=float).max()),
                max_count_off=float(out['off']['spike_counts'].to_numpy(dtype=float).max()),
                input_sha256=frame_sha256(sim['built'].orn), **sim['pn'], hold_n_sims=int(hd['n_sims']),
                seconds=round(float(seconds), 1), host=_host(), lane=lane, time=_now(),
                threads=os.environ.get('OMP_NUM_THREADS'), **commits())
    missing = [c for c in M.READ_COLUMNS if c not in vals]
    if missing:
        raise RuntimeError(f"the row lacks disco's READ_COLUMNS {missing}")
    own = own_params(pt.setting, pt.wiring)
    extra = dict(held_counts=held_counts, held_exact=held_exact, hold_tol=M.HOLD_TOL, arm=sim['arm'],
                 **{f'z_{k}': float(v) for k, v in sim['z'].items()}, **(sim.get('e135') or {}),
                 start=sim['start'], start_fixed_thr=float(sim['p_start']['fixed_thr']),
                 start_wAPLKC_scale=float(sim['p_start']['wAPLKC_scale']),
                 own_source=None if own is None else own['source'],
                 own_fixed_thr=np.nan if own is None else float(own['params']['fixed_thr']),
                 own_wAPLKC_scale=np.nan if own is None else float(own['params']['wAPLKC_scale']),
                 thr_vs_own=np.nan if own is None else _ratio(p['fixed_thr'], own['params']['fixed_thr']),
                 apl_vs_own=np.nan if own is None else _ratio(p['wAPLKC_scale'], own['params']['wAPLKC_scale']),
                 rate_ratio=_ratio(rate['off'], rate['on']), thread_limit=os.environ.get('OMP_THREAD_LIMIT'))
    extra.update({k: float(v) for k, v in p.items() if k not in M.PARAM_KEYS and np.isscalar(v)})
    extra.update({f'off_{k}': float(v) for k, v in poff.items() if k not in M.PARAM_KEYS and np.isscalar(v)})
    extra.update(setting_fields(pt.setting))
    row = {c: vals[c] for c in M.READ_COLUMNS}
    row.update({k: v for k, v in vals.items() if k not in row})
    row.update({k: v for k, v in extra.items() if k not in row})
    row['held'] = bool(M.is_held(row))
    return row


def read_one(pt, lane: str, root: Path, dirs: Sequence[Path], reclaim: bool = False, done: Optional[set] = None,
             label: str = LABEL) -> Optional[dict]:
    """One read, claimed under `root` (`claim`; None if done, i.e. in `done`, or claimed elsewhere): `simulate` on the
    point's input (`input_of`, built once the claim is held), the run saved in each of `dirs` (E134's step-3 layout,
    with the read's step, setting, input, fly, start, hold and the setting's descriptors in its info), its row
    (`read_row`) appended to <root>/reads_<host>_<lane>.csv and its provenance to <root>/provenance_read_<host>_<lane>.json.
    The claim is released on failure; the read's simulators are dropped and collected before it returns."""
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as F
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    root = Path(root)
    tag = tag_of(pt)
    if done is not None and tag in done:
        return None
    if not claim(tag, lane, root, reclaim):
        print(f'{label} {tag}: claimed by another process, skipped', flush=True)
        return None
    t0 = time.time()
    sim = orn = None
    try:
        lock134 = R.require_lock()
        orn = input_of(pt.fly)
        sim = simulate(pt.setting, pt.wiring, orn, lock134, label=f'{label} {tag}')
        hd = sim['hold']
        hold_rec = {k: hd.get(k) for k in ('thr_factor', 'apl_factor', 'n_on', 'n_off', 'target_on', 'target_off',
                                           'at_bound_thr', 'at_bound_apl', 'n_sims', 'history')}
        info = dict(model=B.FAMILY, wiring=pt.wiring, panel=pt.input, reading='read', experiment=EXPERIMENT,
                    **disco().read_extra(pt), **setting_fields(pt.setting), arm=sim['arm'], z=sim['z'],
                    params=sim['params'], params_off=sim['params_off'], start=sim['start'], p_start=sim['p_start'],
                    off_extra=sim['off_extra'], targets=list(sim['targets']), hold=hold_rec, **sim['pn'],
                    **(sim.get('e135') or {}), tag=tag, host=_host(), lane=lane, time=_now(),
                    input_sha256=frame_sha256(orn))
        R.save_step3_run(tag, sim['out'], sim['built'].meta, sim['built'].orn, info, dirs)
        row = read_row(pt, sim, lane, time.time() - t0)
        F._append_row(root / f'reads_{_host()}_{lane}.csv', row)
        prov_path = root / f'provenance_read_{_host()}_{lane}.json'
        prov = _read_json(prov_path) or dict(part='read', lane=lane, script=SCRIPT, points={})
        prov['points'][tag] = dict(info={k: v for k, v in sim['built'].info.items() if not str(k).startswith('_')},
                                   params=sim['params'], params_off=sim['params_off'], hold=hold_rec,
                                   model=H.model_provenance(orn_deltas=sim['built'].orn))
        _write_json(prov_path, prov)
        print(f"{label} {tag}: {row['seconds']:.0f} s, n on {row['n_on']} / {row['target_on']}, off {row['n_off']} / "
              f"{row['target_off']}, held {row['held']} (exact {row['held_exact']})", flush=True)
        return row
    except BaseException:
        B.release(tag, root=root)
        raise
    finally:
        sim = orn = None
        gc.collect()


# ---------------------------------------------------------------------------
# the lock's points and the identity

def check_lock_points(step: int, pts: Sequence, lock: Mapping) -> None:
    """The points of a step (6 or 7) are the lock's (its part_b.points['6'] or ['7'], tags in the lock's order);
    RuntimeError otherwise."""
    want = ((lock.get('part_b') or {}).get('points') or {}).get(str(int(step)))
    if want is None:
        raise RuntimeError(f"the lock has no part_b points for step {int(step)}")
    got = [tag_of(pt) for pt in pts]
    if got != list(want):
        raise RuntimeError(f"step {step}'s points ({len(got)}) are not the lock's part_b points ({len(want)})")


def identity_root() -> Path:
    """results/E151_validation2_other_flies/identity/ (created): the identity records (the identity runs' rows, claims
    and provenance are the reads', in disco's `results_dir`)."""
    d = disco().results_dir() / IDENTITY_DIR
    d.mkdir(parents=True, exist_ok=True)
    return d


def identity_points() -> list:
    """disco's step-6 points: each setting with IDENTITY_FLY on IDENTITY_WIRING, in PART_B_SETTINGS order."""
    return list(disco().planned_points(IDENTITY_STEP))


def identity_compare(pt, dirs: Sequence[Path]) -> dict:
    """An identity read's saved run against the setting's saved validation2 reading (`lab_reading`): the differing
    entries of each condition's responses and spike counts and of every stage matrix the reference saved (one the
    identity run lacks is listed in 'frames_missing' and fails; E147's `frame_diff`, odor columns abbreviated), and
    whether the parameters are the same; exact when every count is 0 and nothing is missing."""
    from kcq import stage_readings as R
    frame_diff = e147r().frame_diff
    tag = tag_of(pt)
    run = R.load_step3_run(tag, dirs=dirs)
    ref = lab_reading(pt.setting, pt.wiring)
    counts, frames, missing = {}, {}, []
    for c in R.CONDITIONS:
        for i, k in enumerate(('responses', 'spike_counts')):
            counts[f'{c}/{k}'] = frame_diff(run.conditions[c][k], ref['outputs'][c][i])
        for k in sorted(set(ref['run'].conditions[c]) - {'responses', 'spike_counts'}):
            if k not in run.conditions[c]:
                missing.append(f'{c}/{k}')
                continue
            frames[f'{c}/{k}'] = frame_diff(run.conditions[c][k], ref['run'].conditions[c][k])
    pa, pb = ref['params'], {k: float(v) for k, v in run.info['params'].items()}
    pao, pbo = ref['params_off'], {k: float(v) for k, v in run.info['params_off'].items()}
    rel = {k: abs(pb[k] / v - 1.0) if v != 0.0 else abs(pb[k]) for k, v in pa.items() if k in pb}
    rec = dict(tag=tag, setting=pt.setting, input=pt.input, wiring=pt.wiring, fly=pt.fly, reference=ref['source'],
               counts=counts, frames=frames, n_frames=len(frames), frames_missing=missing,
               params_equal=pa == pb, params_off_equal=pao == pbo,
               params_max_rel_diff=max(rel.values()) if rel else None, input_sha256=run.info.get('input_sha256'))
    rec['exact'] = bool(all(v == 0 for v in counts.values()) and all(v == 0 for v in frames.values()) and not missing)
    return rec


def identity_records() -> Dict[str, dict]:
    """Every lane's identity records (identity/identity_*.json), by tag; a tag recorded as not exact by any lane stays
    not exact."""
    out: Dict[str, dict] = {}
    for f in sorted(identity_root().glob('identity_*.json')):
        for tag, rec in _read_json(f).get('records', {}).items():
            if tag not in out or not rec.get('exact'):
                out[tag] = rec
    return out


def require_identity() -> Dict[str, bool]:
    """{setting: whether its identity is exact} once every step-6 point has a record; RuntimeError while one has none."""
    recs = identity_records()
    pts = identity_points()
    missing = [tag_of(pt) for pt in pts if tag_of(pt) not in recs]
    if missing:
        raise RuntimeError(f'no identity record yet for {missing}: run --part identity first')
    return {pt.setting: bool(recs[tag_of(pt)].get('exact')) for pt in pts}


def part_identity(lane: Optional[str] = None, reclaim: bool = False, archive: bool = True,
                  reverse: bool = False) -> dict:
    """After the lock (disco's `require_lock('B')`) and the input checks against it (`inputs_check`), each step-6
    point (in PART_B_SETTINGS order, or from the other end with `reverse`) read as a read (`read_one` in disco's
    `results_dir`, its row in the reads' table, the run in disco's `run_dirs`) and compared with the setting's saved
    validation2 reading (`identity_compare`), recorded in identity/identity_<lane>.json (with the input checks). A point
    already recorded exact is skipped, one claimed by another lane is left to it, and one already read but not recorded
    is compared from its saved run. Every point is run and recorded; RuntimeError at the end if any is not exact."""
    M = disco()
    lane = lane_name(lane)
    lock = M.require_lock('B')
    root = M.results_dir()
    path = identity_root() / f'identity_{lane}.json'
    rec = _read_json(path) or dict(lane=lane, host=_host(), script=SCRIPT, records={}, input_checks={})
    pts = identity_points()
    check_lock_points(IDENTITY_STEP, pts, lock)
    rec['input_checks'] = dict(inputs_check(lock), time=_now())
    _write_json(path, rec)
    done = identity_records()
    out: Dict[str, dict] = {}
    for pt in (pts[::-1] if reverse else pts):
        tag = tag_of(pt)
        if done.get(tag, {}).get('exact'):
            out[tag] = done[tag]
            continue
        dirs = dirs_of(pt) if archive else dirs_of(pt)[:1]
        if tag not in set(M.reads_table().tag.astype(str)):
            row = read_one(pt, lane, root, dirs, reclaim=reclaim, label=f'{LABEL} identity')
            gc.collect()
            if row is None:
                continue
        r = dict(identity_compare(pt, dirs), host=_host(), lane=lane, time=_now(), **commits())
        rec['records'][tag] = r
        _write_json(path, rec)
        out[tag] = r
        print(f"{LABEL} identity {tag}: exact {r['exact']}, counts {r['counts']}, {r['n_frames']} stage frames "
              f"(differing {sum(v != 0 for v in r['frames'].values())}, missing {r['frames_missing']}), params equal "
              f"{r['params_equal']} / {r['params_off_equal']}", flush=True)
    bad = {t: r for t, r in out.items() if not r.get('exact')}
    if bad:
        raise RuntimeError(f'{LABEL} identity fails on {sorted(bad)} (recorded; those settings are not read): {bad}')
    return out


# ---------------------------------------------------------------------------
# the reads

def planned(step, reverse: bool = False) -> list:
    """disco's `planned_points(step)` (7) in a lane's order (`reverse`: from the other end)."""
    step = int(step)
    if step not in READ_STEPS:
        raise ValueError(f'{step=}: the reads are steps {READ_STEPS} (step {IDENTITY_STEP} is --part identity)')
    pts = list(disco().planned_points(step))
    return pts[::-1] if reverse else pts


def part_reads(step, lane: Optional[str] = None, reverse: bool = False, reclaim: bool = False,
               max_reads: Optional[int] = None, archive: bool = True) -> dict:
    """One lane of a step's reads (`planned`), each claimed, skipped when done or claimed elsewhere, its input atlas's
    `input_fly`, saved in disco's `run_dirs` (local only without `archive`), its row in reads_<host>_<lane>.csv; after
    the lock (disco's `require_lock('B')`, the step's points the lock's), every setting's identity record
    (`require_identity`: a setting whose identity failed is not read) and the input checks against the lock.
    `max_reads` stops the lane after that many reads of its own. Returns a summary (reads made here, the unheld ones by
    disco's rule, those whose counts are not exactly at their targets, the settings not read for a failed identity,
    the step's done and planned)."""
    M = disco()
    lane = lane_name(lane)
    lock = M.require_lock('B')
    pts = planned(step)
    check_lock_points(int(step), pts, lock)
    ok = require_identity()
    failed = [s for s, v in ok.items() if not v]
    if failed:
        print(f'{LABEL}: the identity of {failed} failed: their reads are not made (no class, the entry\'s (j))',
              flush=True)
    inputs_check(lock)
    root = M.results_dir()
    made, unheld, inexact = [], [], []
    for pt in (pts[::-1] if reverse else pts):
        if not ok.get(pt.setting):
            continue
        dirs = dirs_of(pt)
        row = read_one(pt, lane, root, dirs if archive else dirs[:1], reclaim=reclaim,
                       done=set(M.reads_table().tag.astype(str)))
        gc.collect()
        if row is None:
            continue
        made.append(row['tag'])
        if not row['held']:
            unheld.append(row['tag'])
        if not row['held_exact']:
            inexact.append(row['tag'])
        if max_reads is not None and len(made) >= max_reads:
            break
    tab = M.reads_table()
    want = {tag_of(pt) for pt in pts}
    summary = dict(step=int(step), lane=lane, made_here=len(made), unheld_here=unheld, not_exact_here=inexact,
                   not_read_identity_failed=failed, done_of_step=int(tab.tag.astype(str).isin(want).sum()),
                   planned=len(pts))
    print(json.dumps(summary, indent=1), flush=True)
    return summary


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('inputs', 'identity', 'reads'))
    ap.add_argument('--step', choices=tuple(str(s) for s in READ_STEPS), help='--part reads: the step')
    ap.add_argument('--lane', help="'<host>' (default) or '<host>-<n>'")
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true', help="retake this lane's own stale claims")
    ap.add_argument('--max-reads', type=int)
    ap.add_argument('--no-archive', action='store_true', help='save the runs locally only')
    a = ap.parse_args(argv)
    if a.part in ('identity', 'reads'):
        for k in ('OMP_NUM_THREADS', 'OMP_THREAD_LIMIT'):
            if k not in os.environ:
                print(f'{LABEL}: {k} is not set (CLAUDE.md, "Gotchas": rastermap resets OpenMP to every core without '
                      'OMP_THREAD_LIMIT)', file=sys.stderr, flush=True)
    if a.part == 'inputs':
        try:
            lock = disco().require_lock('B')
        except (NotImplementedError, PermissionError, FileNotFoundError, RuntimeError, KeyError) as e:
            print(f"{LABEL}: no part-B lock yet ({e!r}); the inputs checked without the lock's sha256", file=sys.stderr)
            lock = None
        print(json.dumps(inputs_check(lock), indent=1, default=str))
    elif a.part == 'identity':
        print(json.dumps(part_identity(a.lane, a.reclaim, not a.no_archive, a.reverse), indent=1, default=str))
    else:
        if a.step is None:
            raise SystemExit(f'--part reads needs --step {" or ".join(map(str, READ_STEPS))}')
        part_reads(a.step, a.lane, a.reverse, a.reclaim, a.max_reads, not a.no_archive)


if __name__ == '__main__':
    main()
