#!/usr/bin/env python3
"""E155 step 3, like for like by input fly: the saved model flies read again by part, each against its own ORN fly
(experiment_priorities.md, E155, design step 5; named for hal, taken by disco on 2026-11-29 21:01 since hal never
claimed it). No simulation: the saved runs of E147 (the family's 72 and A1's 36 model flies at megamat's stages), E150
(the family and A1 at validation2 and the mixtures, 180) and E151 (six settings at validation2, 144) are read again,
each model fly (one wiring with one input fly's input) as its own experiment read it, then restricted to each step's
odors as step 2 restricts the saved per-pair parts (experiments/E155_no_step_by_term.py, `setting_parts`).

What is read, per step from the ORNs (megamat's four stages on the 15 odors every ORN fly holds, validation2's six and
the two mixture panels on theirs) and per setting:
- each model fly's terms against the downstream flies' mean (E154's split by term, E155's `terms`), beside its own ORN
  fly's terms on the same odors (E155's `upstream_terms`, E134's locked ORN populations), and the difference, model fly
  minus its own ORN fly; their mean over the model flies on T and E147's `a1_fall` standard error (the larger of that
  over input flies and that over wirings) — a description, deciding no class;
- the population's mean view (the model flies' mean view on T) against the ORN flies' mean view, two fixed predictions
  against the same resampled downstream means (E155's 'fixed' reading deciding; 'paired' beside, each resample
  redrawing the input flies, every model fly with its own ORN fly): its class per term, with the ties counted;
- "the readings agree" (the lock's CLASSES 'readings_agree'): that class is step 2's class of the setting's mean view at
  the averaged input at the same step and term; where they differ the reading's class is "not readable";
- (f), per term ('f_pattern', 'f_strength'; 'not read' where a cell has no class): the readings agree at megamat's
  somata (from the ORNs) and at validation2's six, for the family and A1; the letters already scored that rest on a
  'not readable' cell named; beside, the family's and A1's model flies' mean view at megamat's claws-to-somata step.

CHOICES records the readings where the entry and the lock are silent, decided by disco before any step-3 statistic.

The re-reads are sharded (E152's reread_draws' pattern): one unit per model fly, an exclusive claim per unit in
results/E155_no_step_by_term/claims/step3/, skipped where its output exists, written atomically to
results/E155_no_step_by_term/step3_units/u<index>.parquet; any host may run or resume any shard; `--part step3` refuses
until every unit exists.

Usage (from the repository root, with -m; single-thread processes):
    OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 nice -n 15 ./venv/bin/python -u -m experiments.E155_model_flies_paired \\
        --part reread_step3 --shard k/n [--jobs J]
    ./venv/bin/python -u -m experiments.E155_model_flies_paired --part identities   # the two guards, before step 3
    ./venv/bin/python -u -m experiments.E155_model_flies_paired --part step3        # once every unit exists
"""
from __future__ import annotations

import argparse
import json
import os
import socket
import time
from collections import namedtuple
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E155_no_step_by_term as E
from kcq import harness as H

SCRIPT = 'experiments/E155_model_flies_paired.py'
CHOICES: Tuple[str, ...] = (
    "Step 3's readings where the entry and the lock are silent: proposed by disco, the lock's writer, at 21:03 to 21:11 "
    "and ruled by viki's planner (planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-29 21:05; "
    "posted 21:19; ruled from the text with no E155 results file read; notes/E155_resampling_ruling.md, its last "
    "section), committed and pushed before any step-3 statistic, after steps 0 to 2, 4 and 5 were scored; no lock "
    "revision (step 3's provenance records this commit beside the lock's sha):",
    "1. 'The readings agree' is read per term (the lock's CLASS_TERMS) under 'fixed', which decides: step 2's fixed "
    "class of the setting's mean view at the averaged input equals the class of the model flies' mean view against the "
    "ORN flies' mean view, both fixed predictions against the same resampled downstream means. 'Paired' goes beside, "
    "as the first ruling's item 5 has it: each resample redraws the input flies, every model fly with its own ORN fly.",
    "2. Megamat's cell is the step from the ORNs on 15 odors (orn->kc_soma), and validation2's is orn->validation2/k. "
    "The outcome's megamat step (claws to somata, 17 odors) is not tested by (f); beside, as a description, the "
    "family's and A1's model flies' mean view classed at that step with step 2's class, a difference marked beside the "
    "outcome and changing nothing.",
    "3. T decides: the mean over the model flies on T with equal weight, each read as step 2 reads a wiring; the "
    "family's population on all eight wirings beside.",
    "4. (f) per term: 'f_pattern' and 'f_strength', each read against the lock's prediction; the bare letter (f) only "
    "where both hold; a term with a cell that has no class is 'not read', not 'does not hold'. 'Not readable' marks one "
    "cell (that setting, at that step, on that term) wherever step 3 reads both readings, beside the class as scored, "
    "which is kept with both shares; it does not carry to the other term, another step or a setting without model "
    "flies; (f) is decided by its four cells only. A letter already scored that rests on a marked cell is named with "
    "the class that the model flies read, and goes to Tom and Yang under which reading is a stage's.",
    "5. Each model fly against its own ORN fly is a description, deciding no class: per model fly and term the model "
    "fly's term minus its own ORN fly's term, both against the downstream flies' mean; their mean over the model flies "
    "on T and E147's `a1_fall` standard error (the larger of that over input flies and that over wirings; it holds the "
    "input flies and the wirings, not the downstream flies' sampling). It leans to the model's side (one ORN fly's view "
    "holds its measurement noise in full, a model fly's input only the reproducible part of its deviation), so beside "
    "it go the mean of the model flies' own terms, the mean of the ORN flies' own terms and the two mean views' terms.",
    "6. The model flies as in E147, E150 and E151: an unheld read is left out of every value and counted, and a "
    "population with more than a ninth unheld keeps no class (the sources' rule); step 3 records the count (0 of 432) "
    "as a guard and stops if it is not 0. A population missing a planned read keeps no class (E151's rule): every ORN "
    "fly of the yardstick on each T wiring, 36 model flies at megamat, 24 at validation2, 36 at the mixtures. The "
    "entry's 432 stand: the identity flies and E150's F and K at validation2 are outside them, so at validation2's six "
    "F, K and F at 314 are read at the averaged input alone.",
    "7. The guards, before any class: the lab-input runs of the family and A1 on T read through this path equal step "
    "2's saved views (within IDENTITY_TOL); the ORN flies' mean of their own views is the yardstick's prediction, with "
    "every input fly found among the locked ORN flies; reading 6's two (0 unheld, no planned read missing); and the "
    "family's and A1's lab-input mean view over T, through step 3's path, returns step 2's shares as scored at every "
    "step that step 3 reads, on both terms. The planted test: the ORN flies' mean view put in as the model flies' reads "
    "'level'. If any fails nothing is classed.",
    "8. Numerical: in step 3's shares a difference within TIE_TOL (1e-12) of 0 is a tie and counts in neither share "
    "(the lock's 'ties count in neither share'); every share records its number of ties, which should be 0 for every "
    "real population, and a cell where it is not is named. Step 2's shares stand as scored.",
)
IDENTITY_TOL = 1e-9
# the readings of CHOICES as parameters (defaults disco's, 21:05; a planner's ruling may change them before any
# step-3 statistic)
F_PER_TERM = True                  # (f) as 'f_pattern' / 'f_strength' (CHOICES 4); False: one letter 'f', both terms
DECIDING_WIRINGS = 'T'             # the model flies' mean view on T (CHOICES 3); 'all' would read every saved wiring
STEP3_STEPS: Tuple[str, ...] = ('orn->pn_dendrite', 'orn->pn_bouton', 'orn->kc_claw', 'orn->kc_soma',
                                'orn->validation2/k', 'orn->cmix', 'orn->kmix')
F_STEPS: Tuple[str, ...] = ('orn->kc_soma', 'orn->validation2/k')
F_SETTINGS: Tuple[str, ...] = ('family', 'E136:A1')
MEGAMAT_STAGES: Tuple[str, ...] = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')
# an E155 reading's population key in kcq.stage_readings
READING_KEYS: Dict[str, Tuple[str, str, str]] = {
    **{f'megamat/{st}': (st, 'megamat', 'on') for st in MEGAMAT_STAGES},
    'validation2/k': ('kc_soma', 'validation2', 'on'), 'cmix': ('kc_soma', 'cmix', 'on'),
    'kmix': ('kc_soma', 'kmix', 'on')}
INPUT_READINGS: Dict[str, Tuple[str, ...]] = {'megamat': tuple(f'megamat/{st}' for st in MEGAMAT_STAGES),
                                              'validation2': ('validation2/k',), 'mixtures': ('cmix', 'kmix')}
ORN_SOURCE: Dict[str, str] = {'megamat': 'orn/megamat', 'validation2': 'orn/validation2', 'mixtures': 'orn/cmix'}
E147_SETTINGS: Dict[str, str] = {'family': 'family', 'A1': 'E136:A1'}
E150_SETTINGS: Dict[str, str] = {'family': 'family', 'A1': 'E136:A1'}
CLAIM_STALE_HOURS = 6.0
Unit = namedtuple('Unit', 'index source setting src_setting input fly wiring tag held')
DIRS: Dict[str, Path] = {}

# ---------------------------------------------------------------------------
# the units


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def units_dir() -> Path:
    d = Path(DIRS['units']) if 'units' in DIRS else E.results_dir() / 'step3_units'
    d.mkdir(parents=True, exist_ok=True)
    return d


def claims_dir() -> Path:
    d = Path(DIRS['claims']) if 'claims' in DIRS else E.results_dir() / 'claims' / 'step3'
    d.mkdir(parents=True, exist_ok=True)
    return d


def _rows() -> List[dict]:
    """The entry's 432 model flies: E147's family and A1 on megamat, E150's family and A1 on validation2 and the
    mixtures, E151's six settings on validation2 (identity flies left out), each with its source's row."""
    from experiments import E147_megamat_input_flies as M
    from experiments import E150_heldout_panels_calyx as D
    from experiments import E150_input_flies as I
    from experiments import E151_part_b_score as B51
    from experiments import E151_validation2_other_flies as P51
    out = []
    r = M.reads_table()
    for row in r.drop_duplicates('tag', keep='last').to_dict('records'):
        s, panel, fly, w = M.parse_tag(str(row['tag']))
        if panel == 'megamat' and s in E147_SETTINGS:
            out.append(dict(source='E147', setting=E147_SETTINGS[s], src_setting=s, input='megamat', fly=fly,
                            wiring=w, tag=str(row['tag']), held=bool(M.is_held(row)), row=row))
    pts = I.part_b_points(D.reads_table())
    for row in pts.to_dict('records'):
        if row['identity'] or row['setting'] not in E150_SETTINGS:
            continue
        out.append(dict(source='E150', setting=E150_SETTINGS[row['setting']], src_setting=row['setting'],
                        input=row['input'], fly=row['fly'], wiring=row['wiring'], tag=str(row['tag']),
                        held=bool(row['held']), row=row))
    p51 = B51.points(P51.reads_table(), None)
    for row in p51.to_dict('records'):
        if row['source'] != 'E151' or row['identity']:
            continue
        out.append(dict(source='E151', setting=B51.LAB_SETTING[row['setting']], src_setting=row['setting'],
                        input=row['input'], fly=row['fly'], wiring=row['wiring'], tag=str(row['tag']),
                        held=bool(row['held']), row=row))
    return sorted(out, key=lambda x: (x['source'], x['setting'], x['input'], x['wiring'], x['fly']))


_C: Dict[object, object] = {}


def units_list_path() -> Path:
    return units_dir() / 'units.json'


def read_units_list(p: Path, tries: int = 120, wait: float = 0.5) -> dict:
    """units.json as written: its creator writes it right after creating it exclusively, so a reader that finds it empty
    or cut short (another process between the create and the write) reads it again, every `wait` s, `tries` times."""
    last = None
    for _ in range(int(tries)):
        try:
            txt = p.read_text()
            if txt.strip():
                return json.loads(txt)
        except (OSError, ValueError) as e:      # empty or partly written: the creator is still writing
            last = e
        time.sleep(wait)
    raise RuntimeError(f'{p} stayed empty or unreadable ({last})')


def units() -> List[Unit]:
    """Every unit, in a fixed order: the list written once (units.json beside the units, created exclusively by the
    first host to enumerate them) and read by every host after, so that shards never shift."""
    if 'units' not in _C:
        rows = _rows()
        _C['rows'] = {x['tag']: x['row'] for x in rows}
        built = [dict(index=i, source=x['source'], setting=x['setting'], src_setting=x['src_setting'],
                      input=x['input'], fly=x['fly'], wiring=x['wiring'], tag=x['tag'], held=x['held'])
                 for i, x in enumerate(rows)]
        p = units_list_path()
        if not p.exists():
            try:
                fd = os.open(p, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o666)
                with os.fdopen(fd, 'w') as f:
                    f.write(json.dumps(dict(units=built, host=_host(), time=_now(), **H.code_commits()), indent=1,
                                       default=str))
            except FileExistsError:
                pass
        listed = read_units_list(p)['units']
        _C['units'] = [Unit(**{k: u[k] for k in Unit._fields}) for u in listed]
        missing = [u.tag for u in _C['units'] if u.tag not in _C['rows']]
        if missing:
            raise RuntimeError(f'units listed without a source row now: {missing[:5]}')
    return _C['units']


def shard_of(units_: Sequence[Unit], k: int, n: int) -> List[Unit]:
    """A shard's units: every n-th unit from the k-th (the sources interleave, so shards cost alike)."""
    return [u for u in units_ if u.index % n == k]


def unit_path(u: Unit) -> Path:
    return units_dir() / f'u{u.index:04d}.parquet'


def _pid_alive(pid: int) -> bool:
    try:
        os.kill(int(pid), 0)
        return True
    except (OSError, ValueError):
        return False


def claim(u: Unit) -> bool:
    """Claims a unit (its claim file created exclusively: host, pid, time); a stale claim (this host's with its pid
    gone, or older than CLAIM_STALE_HOURS) is taken over. Claims are never deleted."""
    p = claims_dir() / f'u{u.index:04d}.json'
    rec = json.dumps(dict(unit=u.index, tag=u.tag, host=_host(), pid=os.getpid(), time=_now(), epoch=time.time()))
    try:
        fd = os.open(p, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o666)
        with os.fdopen(fd, 'w') as f:
            f.write(rec)
        return True
    except FileExistsError:
        try:
            old = json.loads(p.read_text())
        except (OSError, ValueError):
            return False
        stale = (old.get('host') == _host() and not _pid_alive(old.get('pid', -1))) or \
            (time.time() - float(old.get('epoch', 0)) > CLAIM_STALE_HOURS * 3600)
        if not stale:
            return False
        tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
        tmp.write_text(rec)
        os.replace(tmp, p)
        return True


def load_run(u: Unit):
    """A unit's saved run (`kcq.stage_readings.SavedRun`), or None."""
    from experiments import E147_megamat_input_flies as M
    from experiments import E150_input_flies as I
    from experiments import E151_part_b_score as B51
    row = _C['rows'][u.tag] if 'rows' in _C else None
    if row is None:
        units()
        row = _C['rows'][u.tag]
    if u.source == 'E147':
        return M.load_point(u.tag)
    if u.source == 'E150':
        return I.load_b(row)
    return B51.load_point(row)


def _refs(input_: str):
    """Per reading of an input, the fly cache and the reference its experiment reads a model fly against."""
    key = ('refs', input_)
    if key not in _C:
        from experiments import E147_megamat_input_flies as M
        stages = list(MEGAMAT_STAGES) if input_ == 'megamat' else ['kc_soma']
        _C[key] = (M._fly_cache(None, stages), stages, {})
    return _C[key]


def read_views(run, wiring: str, input_: str) -> Dict[str, Dict[str, pd.Series]]:
    """A saved run read as its experiment reads a model fly (E147's `read_sides` at megamat's stages, E150's
    `read_panel_sides` at the held-out somata: E134's default readings, all the stage's flies, the wiring's seed index),
    per E155 reading its parts (PARTS) on the reading's odors as the reference holds them."""
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as E136m
    from kcq import population_fit as PF
    from kcq import stage_readings as R
    fc, stages, refs = _refs(input_)
    rd = R.read_run(run, stages=stages, lock=R.require_lock(), flies=fc, seed_index=E136m.seed_index(wiring))
    out = {}
    for name in INPUT_READINGS[input_]:
        k = READING_KEYS[name]
        pop = rd.populations.get(k)
        if pop is None:
            continue
        if name not in refs:
            fl = fc.get(k)
            refs[name] = B.fly_reference_for(fl, list(pop.values.columns))[1]
        v = PF.reference_views(pop, refs[name])
        out[name] = {q: v[q] for q in E.PARTS if q in v}
    return out


def _long(views: Mapping[str, Mapping[str, pd.Series]]) -> pd.DataFrame:
    rows = []
    for name, parts in views.items():
        for q, s in parts.items():
            rows += [dict(reading=name, part=q, entry=str(e), value=float(v)) for e, v in s.items()]
    return pd.DataFrame(rows)


def run_unit(u: Unit) -> dict:
    """A unit's re-read, written atomically (rows reading, part, entry, value; 'missing' where the run is not saved)."""
    t0 = time.time()
    run = load_run(u)
    if run is None:
        df = pd.DataFrame([dict(reading='missing', part='', entry='', value=np.nan)])
    else:
        df = _long(read_views(run, u.wiring, u.input))
        del run
    for c in ('source', 'setting', 'src_setting', 'input', 'fly', 'wiring', 'tag'):
        df[c] = getattr(u, c)
    df['held'] = bool(u.held)
    p = unit_path(u)
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    df.to_parquet(tmp, index=False)
    os.replace(tmp, p)
    return dict(unit=u.index, rows=int(len(df)), seconds=round(time.time() - t0, 1))


def _worker(args) -> List[dict]:
    k, n, j, jobs = args
    mine = shard_of(units(), k, n)[j::jobs]
    done = []
    for u in mine:
        if unit_path(u).exists() or not claim(u):
            continue
        done.append(run_unit(u))
        print(f'unit {u.index} {u.tag} {done[-1]["seconds"]} s', flush=True)
    return done


def part_reread_step3(shard: str = '0/1', jobs: int = 1) -> dict:
    """One shard's re-reads (`--shard k/n`), in `jobs` processes; resumable (a unit with its output is skipped)."""
    E.require_lock()
    E.require_step0()
    k, n = (int(x) for x in shard.split('/'))
    t0 = time.time()
    args = [(k, n, j, jobs) for j in range(jobs)]
    if jobs > 1:
        import multiprocessing as mp
        with mp.get_context('fork').Pool(jobs) as pool:
            res = pool.map(_worker, args)
    else:
        res = [_worker(a) for a in args]
    done = [x for r in res for x in r]
    rec = dict(shard=shard, jobs=jobs, units=len(shard_of(units(), k, n)), read=len(done),
               seconds=round(time.time() - t0, 1), host=_host(), time=_now(), **H.code_commits())
    E._write_json(E.results_dir() / 'claims' / f'step3_shard_{k}of{n}_{_host()}_{os.getpid()}.json', rec)
    return rec


def unit_table() -> pd.DataFrame:
    """Every unit's re-read; RuntimeError until every unit exists."""
    us = units()
    missing = [u.index for u in us if not unit_path(u).exists()]
    if missing:
        raise RuntimeError(f'{len(missing)} of {len(us)} step-3 units are not read yet (e.g. {missing[:5]})')
    return pd.concat([pd.read_parquet(unit_path(u)) for u in us], ignore_index=True)


# ---------------------------------------------------------------------------
# the model flies at a step

def _orn_name(fly: str, input_: str) -> str:
    """An input fly's E134 ORN fly name (E147's or E150's fly key)."""
    from experiments import E147_megamat_input_flies as M
    from experiments import E150_input_flies as I
    return M.fly_key(fly) if input_ == 'megamat' else I.fly_key(fly, input_)


def fly_views(table: pd.DataFrame, step_name: str, reading: Optional[str] = None
              ) -> Tuple[pd.DataFrame, List[Dict[str, pd.Series]], int]:
    """The model flies at a step (or at `reading` on the step's odors): their index (setting, wiring, fly, orn fly,
    tag) and each one's parts on the step's odors (strength as multiples of the model fly's mean over them, as step 2
    restricts the saved parts); an unheld read is left out of every value and counted (CHOICES 6): (index, views, number
    left out)."""
    from experiments import E152_odor_sampling as P
    s = E.STEPS[step_name]
    od = E.step_odors(step_name)
    x = table[table['reading'] == (s.down if reading is None else reading)]
    idx, views, unheld = [], [], 0
    for tag, g in x.groupby('tag', sort=True):
        r0 = g.iloc[0]
        if not bool(r0['held']):
            unheld += 1
            continue
        parts = {}
        for q, gq in g.groupby('part', sort=False):
            row = pd.DataFrame([gq['value'].to_numpy(dtype=float)], columns=gq['entry'].astype(str).tolist())
            parts[q] = P.restrict(row, q, od).iloc[0]
        idx.append(dict(setting=r0['setting'], wiring=r0['wiring'], fly=r0['fly'], input=r0['input'],
                        orn_fly=_orn_name(r0['fly'], r0['input']), tag=tag))
        views.append(parts)
    return pd.DataFrame(idx), views, unheld


def step_rows(table: pd.DataFrame, step_name: str) -> pd.DataFrame:
    """Per model fly at a step: its terms, its own ORN fly's terms and the difference (model minus ORN), each against
    the downstream flies' mean."""
    idx, views, _ = fly_views(table, step_name)
    if not len(idx):
        return pd.DataFrame()
    ref = E.reference(step_name)
    mt = E.terms(views, ref)
    up = E.upstream_terms(step_name)
    rows = []
    for i, r in idx.iterrows():
        rec = dict(step=step_name, **r.to_dict())
        for c in E.TERM_COLUMNS:
            if c in mt.columns:
                o = float(up.loc[r['orn_fly'], c]) if r['orn_fly'] in up.index else np.nan
                rec[f'model:{c}'] = float(mt.loc[i, c])
                rec[f'orn:{c}'] = o
                rec[f'diff:{c}'] = float(mt.loc[i, c]) - o
        rows.append(rec)
    return pd.DataFrame(rows)


def paired_rows(per_fly: pd.DataFrame, wirings: Sequence[str] = E.T_WIRINGS, tag: str = 'T') -> pd.DataFrame:
    """Per step, setting and term: the mean over the model flies on `wirings` of the model fly minus its own ORN fly,
    with E147's `a1_fall` standard error (a description; it leans to the model's side, CHOICES 5), and beside it the
    mean of the model flies' own terms and of their ORN flies' own terms."""
    from experiments import E147_megamat_input_flies as M
    rows = []
    x = per_fly[per_fly['wiring'].isin(list(wirings))]
    for (st, setting), g in x.groupby(['step', 'setting'], sort=False):
        for c in E.CLASS_TERMS + ('level',):
            ch = pd.DataFrame({'change': g[f'diff:{c}'].to_numpy(dtype=float)},
                              index=pd.MultiIndex.from_arrays([g['wiring'], g['fly']], names=['wiring', 'fly'])).dropna()
            f = M.a1_fall(ch)
            rows.append(dict(key=E._key('paired', tag, st, setting, c), wirings=tag, step=st, setting=setting, term=c,
                             n=f.get('n', 0), n_flies=f.get('n_flies'), n_wirings=f.get('n_wirings'),
                             mean_difference=f.get('mean_change'), se=f.get('se'),
                             se_over_input_flies=f.get('se_over_input_flies'), se_over_wirings=f.get('se_over_wirings'),
                             n_model_flies_nearer=int((ch['change'] < 0).sum()) if len(ch) else 0,
                             mean_model_term=float(g[f'model:{c}'].mean()), mean_orn_term=float(g[f'orn:{c}'].mean())))
    return pd.DataFrame(rows)


TIE_TOL = 1e-12


def shares(a_rows: pd.DataFrame, b_rows: pd.DataFrame, term: str, tol: float = TIE_TOL) -> Tuple[float, float, int]:
    """The shares of resamples on which `a` is below and above `b` on a term, a difference within `tol` a tie in
    neither (CHOICES 8), and the number of ties."""
    a, b = a_rows[term].to_numpy(dtype=float), b_rows[term].to_numpy(dtype=float)
    ok = np.isfinite(a) & np.isfinite(b)
    if not ok.any():
        return np.nan, np.nan, 0
    d = a[ok] - b[ok]
    return float(np.mean(d < -tol)), float(np.mean(d > tol)), int(np.sum(np.abs(d) <= tol))


def _mean_view(views: Sequence[Mapping[str, pd.Series]], ref) -> Dict[str, pd.Series]:
    from experiments import E147_megamat_input_flies as M
    return {q: pd.Series(M._nanmean0(np.array([v[q].reindex(ref.mean[q].index).to_numpy(dtype=float)
                                                for v in views])), index=ref.mean[q].index)
            for q in E.PARTS if q in ref.mean}


def _weighted(per_fly: Mapping[str, Mapping[str, pd.Series]], flies: Sequence[str], W: np.ndarray, ref
              ) -> Dict[str, np.ndarray]:
    """Per part, resamples x entries: the per-fly views weighted by each resample's counts of the flies (W resamples x
    flies, columns in `flies`' order), NaN-aware."""
    out = {}
    for q in E.PARTS:
        if q not in ref.mean:
            continue
        A = np.array([per_fly[f][q].reindex(ref.mean[q].index).to_numpy(dtype=float) for f in flies])
        fin = np.isfinite(A)
        with np.errstate(invalid='ignore', divide='ignore'):
            out[q] = (W @ np.where(fin, A, 0.0)) / (W @ fin.astype(float))
    return out


def planned_count(step_name: str, wirings: Sequence[str]) -> int:
    """The planned model flies of a setting at a step on `wirings`: every ORN fly of the yardstick on each wiring."""
    return len(E.source_flies(E.STEPS[step_name].up)) * len(wirings)


def mean_view_classes(table: pd.DataFrame, step_name: str, modes: Sequence[str], wirings: Sequence[str] = E.T_WIRINGS,
                      tag: str = 'T', n_boot: int = E.N_BOOT) -> pd.DataFrame:
    """Per setting at a step: the model flies' mean view on `wirings` (equal weight, NaN-aware entry by entry) against
    the ORN flies' mean view (the input flies' own views' mean): under 'fixed' two fixed predictions against the same
    resampled downstream means (deciding); under 'paired' (beside) each resample redraws the input flies (the upstream
    draws), every model fly with its own ORN fly, so that both mean views are the drawn flies' against the same
    resampled downstream mean. Per term and mode the shares, the ties and the class; no class for a population missing a
    planned read on T (CHOICES 6)."""
    idx, views, unheld = fly_views(table, step_name)
    if not len(idx):
        return pd.DataFrame()
    s = E.STEPS[step_name]
    ref = E.reference(step_name)
    Wd, Wu = E.paired_weights(step_name, n_boot)
    means = ref.means_of(Wd)
    ups = E.upstream_fly_views(step_name)
    up_names = E.source_flies(s.up)
    rows = []
    for setting, g in idx.groupby('setting', sort=False):
        g = g[g['wiring'].isin(list(wirings))]
        if not len(g):
            continue
        mv = _mean_view([views[i] for i in g.index], ref)
        flies = sorted(set(g['orn_fly']))
        ov = _mean_view([ups[f] for f in flies], ref)
        yv = E.yardstick_views(step_name)
        orn_vs_yard = max(float(np.nanmax(np.abs(ov[q].to_numpy() - yv[q].reindex(ov[q].index).to_numpy())))
                          for q in ov)
        val = E.terms([mv], ref).iloc[0]
        oval = E.terms([ov], ref).iloc[0]
        planned = planned_count(step_name, wirings)
        missing = planned - int(len(g))
        no_class = (tag == 'T' and missing > 0) or setting in E.NO_CLASS_BAND
        rec = dict(key=E._key('meanview', tag, step_name, setting), wirings=tag, step=step_name, setting=setting,
                   n_model_flies=int(len(g)), planned=planned, missing_planned=missing, n_orn_flies=len(flies),
                   orn_mean_vs_yardstick=orn_vs_yard, **{f'value:{c}': float(val[c]) for c in E.TERM_COLUMNS
                                                         if c in val},
                   **{f'orn:{c}': float(oval[c]) for c in E.TERM_COLUMNS if c in oval})
        for m in modes:
            if m == 'fixed':
                res = E.terms([mv], ref, means)
                y = E.terms([ov], ref, means)
            else:
                # each resample redraws the input flies with the upstream draws (columns: the yardstick's ORN flies)
                col = [up_names.index(f) for f in flies]
                Wf = Wu[:, col]
                per_model = {f: _mean_view([views[i] for i in g.index[(g['orn_fly'] == f).to_numpy()]], ref)
                             for f in flies}
                res = E.terms_arrays(_weighted(per_model, flies, Wf, ref), ref, means)
                y = E.terms_arrays(_weighted({f: ups[f] for f in flies}, flies, Wf, ref), ref, means)
            for c in E.CLASS_TERMS:
                lo, hi, ties = shares(res, y, c)
                rec.update({f'{m}:{c}:below': lo, f'{m}:{c}:above': hi, f'{m}:{c}:ties': ties,
                            f'{m}:{c}:cls': 'no class' if no_class else E.classify(lo, hi)})
        rows.append(rec)
    return pd.DataFrame(rows)


def agree_rows(mv: pd.DataFrame, step2: pd.DataFrame, mode: str) -> pd.DataFrame:
    """Per setting, step and term, wherever step 3 reads both readings: step 2's class at the averaged input and the
    model flies' mean view's, both with their shares, and whether they agree; 'not readable' marks the cell where they
    do not (beside the class as scored, which is kept; the ruling of 21:19, item 2)."""
    s2 = step2.set_index(['step', 'name'])
    rows = []
    for r in mv[mv['wirings'] == DECIDING_WIRINGS].to_dict('records'):
        k = (r['step'], r['setting'])
        for c in E.CLASS_TERMS:
            a = s2[f'{mode}:{c}:cls'].get(k) if k in s2.index else None
            b = r[f'{mode}:{c}:cls']
            ok = None if a is None or a == 'no class' or b == 'no class' else bool(a == b)
            rows.append(dict(key=E._key('agree', r['step'], r['setting'], c), step=r['step'], setting=r['setting'],
                             term=c, averaged_input=a,
                             averaged_input_below=s2[f'{mode}:{c}:below'].get(k) if k in s2.index else None,
                             averaged_input_above=s2[f'{mode}:{c}:above'].get(k) if k in s2.index else None,
                             model_flies=b, model_flies_below=r[f'{mode}:{c}:below'],
                             model_flies_above=r[f'{mode}:{c}:above'], agree=ok,
                             readable='not readable' if ok is False else ('readable' if ok else 'no class')))
    return pd.DataFrame(rows)


def letters_f(ag: pd.DataFrame, per_term: Optional[bool] = None) -> dict:
    """(f) per term (the ruling of 21:19, item 2): 'holds' where the readings agree at megamat's somata and at
    validation2's six for the family and A1, 'not read' where a cell has no class, 'does not hold' otherwise; the bare
    letter only where both terms hold (`per_term` False gives the one letter 'f')."""
    per_term = F_PER_TERM if per_term is None else per_term
    out = {}
    for c in E.CLASS_TERMS:
        x = ag[(ag['term'] == c) & ag['step'].isin(list(F_STEPS)) & ag['setting'].isin(list(F_SETTINGS))]
        cells = {f"{r.step}|{r.setting}": r.agree for r in x.itertuples()}
        complete = len(cells) == len(F_STEPS) * len(F_SETTINGS) and all(v is not None for v in cells.values())
        status = 'not read' if not complete else ('holds' if all(cells.values()) else 'does not hold')
        out[f'f_{c}'] = dict(status=status, applies=status == 'holds', complete=complete, cells=cells)
    if per_term:
        return out
    both = all(v['status'] == 'holds' for v in out.values())
    return {'f': dict(status='holds' if both else ('not read' if any(v['status'] == 'not read' for v in out.values())
                                                     else 'does not hold'), applies=both, by_term=out)}


# the letters already scored and the cells (steps, term, settings) they rest on that step 3 also reads
LETTER_CELLS: Dict[str, Tuple[Tuple[str, ...], str, Tuple[str, ...]]] = {
    'a': (('orn->validation2/k', 'orn->cmix'), 'pattern', E.ELEVEN),
    'b': (('orn->validation2/k', 'orn->cmix'), 'pattern', E.ELEVEN),
    'c': (('orn->validation2/k', 'orn->cmix'), 'pattern', E.ELEVEN),
    'd': (('orn->pn_dendrite', 'orn->pn_bouton'), 'pattern', E.D_SETTINGS),
    'g': (('orn->validation2/k',), 'strength', tuple(E.P.SETTINGS)),
}


def letters_on_marked(ag: pd.DataFrame) -> Dict[str, List[dict]]:
    """Per letter already scored, the 'not readable' cells it rests on, each with the class the model flies read."""
    out = {}
    for letter, (steps, term, names) in LETTER_CELLS.items():
        x = ag[ag['step'].isin(list(steps)) & (ag['term'] == term) & ag['setting'].isin(list(names)) &
               (ag['readable'] == 'not readable')]
        if len(x):
            out[letter] = x[['step', 'setting', 'term', 'averaged_input', 'model_flies']].to_dict('records')
    return out


def claws_somata_beside(table: pd.DataFrame, step2: pd.DataFrame, n_boot: int = E.N_BOOT) -> pd.DataFrame:
    """Beside (the ruling of 21:19, item 2): the family's and A1's model flies' mean view at megamat's somata (on T, on
    the claws-to-somata step's 17 odors) classed against the claw flies' mean as the outcome's step reads it (the
    yardstick fixed, the downstream flies resampled), with step 2's class; a difference marked, changing nothing."""
    name = 'kc_claw->kc_soma'
    idx, views, _ = fly_views(table, name, reading='megamat/kc_soma')
    ref = E.reference(name)
    Wd, _ = E.paired_weights(name, n_boot)
    means = ref.means_of(Wd)
    y = E.yardstick_rows(name, 'fixed', n_boot)
    s2 = step2.set_index(['step', 'name'])
    rows = []
    for setting in F_SETTINGS:
        g = idx[(idx['setting'] == setting) & idx['wiring'].isin(list(E.T_WIRINGS))] if len(idx) else idx
        if not len(g):
            continue
        mv = _mean_view([views[i] for i in g.index], ref)
        res = E.terms([mv], ref, means)
        val = E.terms([mv], ref).iloc[0]
        for c in E.CLASS_TERMS:
            lo, hi, ties = shares(res, y, c)
            cls = E.classify(lo, hi)
            a = s2[f'fixed:{c}:cls'].get((name, setting)) if (name, setting) in s2.index else None
            rows.append(dict(key=E._key('claws_somata', setting, c), step=name, setting=setting, term=c,
                             n_model_flies=int(len(g)), value=float(val[c]), below=lo, above=hi, ties=ties,
                             model_flies=cls, averaged_input=a, differs=bool(a is not None and a != cls)))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# the guards

def _lab_views() -> Dict[Tuple[str, str, str], Dict[str, Dict[str, pd.Series]]]:
    """The lab-input runs of the family and A1 on T read through this path: {(setting, input, wiring): views}."""
    if 'lab' not in _C:
        from experiments import E143_megamat_fly_sampling as E143
        out = {}
        for name in F_SETTINGS:
            for input_ in INPUT_READINGS:
                got = E143.setting_runs(E143.SETTING_BY_NAME[name], input_, list(E.T_WIRINGS))
                for w in E.T_WIRINGS:
                    out[(name, input_, w)] = read_views(got[w], w, input_) if w in got else None
        _C['lab'] = out
    return _C['lab']


def identity_lab_runs() -> pd.DataFrame:
    """The lab-input runs of the family and A1 on T read through this path, against step 2's saved views (E148's at
    megamat, E152's at the held-out somata), per reading and part, on the whole reading."""
    from experiments import E152_odor_sampling as P
    rows = []
    for (name, input_, w), views in _lab_views().items():
        if views is None:
            rows.append(dict(key=E._key('lab', name, input_, w), setting=name, input=input_, wiring=w,
                             reading='missing', part='', max_abs_diff=np.inf))
            continue
        for rd, parts in views.items():
            od = tuple(P.reading_odors(rd))
            saved = E.setting_parts(None, name, (w,), reading=rd, odors=od)
            for q, s in parts.items():
                here = P.restrict(pd.DataFrame([s.to_numpy(dtype=float)], columns=[str(e) for e in s.index]),
                                  q, od).iloc[0]
                sv = saved[q].iloc[0] if q in saved and len(saved[q]) else None
                if sv is None:
                    d = np.inf
                else:
                    a = here.reindex(sv.index).to_numpy(dtype=float)
                    b = sv.to_numpy(dtype=float)
                    both = np.isfinite(a) & np.isfinite(b)
                    d = float(np.max(np.abs(a[both] - b[both]))) if both.any() else np.inf
                    if (np.isfinite(a) != np.isfinite(b)).any():
                        d = np.inf
                rows.append(dict(key=E._key('lab', name, rd, w, q), setting=name, input=input_, wiring=w,
                                 reading=rd, part=q, max_abs_diff=d))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= IDENTITY_TOL
    return out


def identity_lab_shares() -> pd.DataFrame:
    """The family's and A1's lab-input mean view over T through step 3's path returns step 2's shares as scored, at
    every step step 3 reads and on both terms ('fixed' below and above; 'paired' as step 2 reads it, the setting fixed
    against the yardstick with the upstream flies redrawn)."""
    from experiments import E152_odor_sampling as P
    st2 = pd.read_csv(E.results_dir() / 'step2_settings.csv').set_index(['step', 'name'])
    lab = _lab_views()
    rows = []
    for n in STEP3_STEPS:
        s = E.STEPS[n]
        inp = 'megamat' if s.down.startswith('megamat/') else ('validation2' if s.down.startswith('validation2')
                                                                else 'mixtures')
        ref = E.reference(n)
        Wd, _ = E.paired_weights(n, E.N_BOOT)
        means = ref.means_of(Wd)
        for name in F_SETTINGS:
            vs = [lab[(name, inp, w)] for w in E.T_WIRINGS]
            if any(v is None or s.down not in v for v in vs):
                rows.append(dict(key=E._key('labshare', n, name), step=n, setting=name, term='', passed=False))
                continue
            od = E.step_odors(n)
            rv = [{q: P.restrict(pd.DataFrame([x.to_numpy(dtype=float)], columns=[str(e) for e in x.index]), q,
                                 od).iloc[0] for q, x in v[s.down].items()} for v in vs]
            mv = _mean_view(rv, ref)
            res = E.terms([mv], ref, means)
            for m, y in (('fixed', E.yardstick_rows(n, 'fixed')), ('paired', E.yardstick_rows(n, 'paired'))):
                for c in E.CLASS_TERMS:
                    lo, hi, ties = shares(res, y, c)
                    want_lo = float(st2.loc[(n, name), f'{m}:{c}:below'])
                    want_hi = float(st2.loc[(n, name), f'{m}:{c}:above'])
                    rows.append(dict(key=E._key('labshare', n, name, m, c), step=n, setting=name, mode=m, term=c,
                                     below=lo, above=hi, ties=ties, step2_below=want_lo, step2_above=want_hi,
                                     passed=bool(lo == want_lo and hi == want_hi)))
    return pd.DataFrame(rows)


def identity_orn_mean() -> pd.DataFrame:
    """The ORN flies' mean of their own views (every input fly of the step's source) against the yardstick's
    prediction, and every input fly found among E134's ORN flies."""
    from experiments import E147_megamat_input_flies as M
    from experiments import E150_input_flies as I
    rows = []
    for n in STEP3_STEPS:
        inp = 'megamat' if E.STEPS[n].up == 'orn/megamat' else ('validation2' if 'validation2' in n else 'mixtures')
        flies = M.input_flies('megamat') if inp == 'megamat' else I.input_flies(inp)
        names = [_orn_name(f, inp) for f in flies]
        ups = E.upstream_fly_views(n)
        found = all(x in ups for x in names) and len(set(names)) == len(E.source_flies(E.STEPS[n].up))
        yv = E.yardstick_views(n)
        d = 0.0
        if found:
            for q in yv:
                m = np.nanmean(np.array([ups[x][q].reindex(yv[q].index).to_numpy(dtype=float) for x in names]), axis=0)
                d = max(d, float(np.nanmax(np.abs(m - yv[q].to_numpy(dtype=float)))))
        rows.append(dict(key=E._key('orn_mean', n), step=n, input_flies=len(names), all_found=found,
                         max_abs_diff=d if found else np.inf))
    out = pd.DataFrame(rows)
    out['passed'] = out['all_found'] & (out['max_abs_diff'] <= IDENTITY_TOL)
    return out


def identity_reads() -> pd.DataFrame:
    """Reading 6's two guards: no unheld read among the 432, and no planned read missing on T (every ORN fly of the
    yardstick on each T wiring, per setting and input)."""
    us = units()
    rows = [dict(key='unheld', what='unheld reads among the units', count=int(sum(not u.held for u in us)),
                 of=len(us), passed=bool(all(u.held for u in us)))]
    n_orn = {'megamat': len(E.source_flies('orn/megamat')), 'validation2': len(E.source_flies('orn/validation2')),
             'mixtures': len(E.source_flies('orn/cmix'))}
    by = {}
    for u in us:
        if u.wiring in E.T_WIRINGS:
            by.setdefault((u.setting, u.input), set()).add((u.fly, u.wiring))
    for (setting, inp), got in sorted(by.items()):
        want = n_orn[inp] * len(E.T_WIRINGS)
        rows.append(dict(key=E._key('planned', setting, inp), what=f'{setting} at {inp} on T', count=len(got),
                         of=want, passed=len(got) == want))
    return pd.DataFrame(rows)


def part_identities() -> dict:
    """The guards (step3_identity_*.csv): the lab runs' views, the lab mean views' shares, the ORN flies' mean and the
    reads; nothing is classed if any fails."""
    lock = E.require_lock()
    E.require_step0()
    commits = H.code_commits()
    out = {}
    for nm, fn in (('reads', identity_reads), ('orn_mean', identity_orn_mean), ('lab_runs', identity_lab_runs),
                   ('lab_shares', identity_lab_shares)):
        df = fn()
        E._write_csv(df, f'step3_identity_{nm}.csv')
        fin = df['max_abs_diff'][np.isfinite(df['max_abs_diff'])] if 'max_abs_diff' in df else pd.Series(dtype=float)
        out[nm] = dict(rows=int(len(df)), passed=bool(df['passed'].all()),
                       max_abs_diff=float(fin.max()) if len(fin) else None,
                       failed=df.loc[~df['passed'].astype(bool), 'key'].tolist()[:20])
        print(f'step 3 identity {nm}: {out[nm]["passed"]}', flush=True)
    rec = dict(part='step3_identities', identities=out, passed=all(v['passed'] for v in out.values()), host=_host(),
               time=_now(), lock_sha256=lock.get('sha256'), choices_commit=commits.get('queue_commit'))
    E._write_json(E.results_dir() / 'step3_identities.json', rec)
    E.provenance('step3_identities', lock, commits, choices_commit=commits.get('queue_commit'))
    return rec


# ---------------------------------------------------------------------------
# step 3 and the score's call

def part_step3() -> dict:
    """Step 3 from every unit: per model fly (step3_model_flies.csv), paired (step3_paired.csv, with the two mean
    views' terms), the mean views' classes (step3_mean_views.csv), the agreement (step3_agree.csv), the claws-to-somata
    beside (step3_claws_somata.csv) and (f) per term (step3.json)."""
    lock = E.require_lock()
    E.require_step0()
    ids = E.results_dir() / 'step3_identities.json'
    if not ids.exists() or not json.loads(ids.read_text()).get('passed'):
        raise RuntimeError('the step-3 guards have not passed (--part identities)')
    commits = H.code_commits()
    t0 = time.time()
    dec, bes = E.lock_modes(lock)
    modes = [dec] + ([bes] if bes else [])
    tab = unit_table()
    missing = sorted(set(tab.loc[tab['reading'] == 'missing', 'tag']))
    per, mvs = [], []
    for n in STEP3_STEPS:
        r = step_rows(tab, n)
        if not len(r):
            continue
        per.append(r)
        mvs.append(mean_view_classes(tab, n, modes))
        mvs.append(mean_view_classes(tab, n, modes, wirings=E.WIRINGS, tag='all'))
        print(f'step 3 {n} {time.time() - t0:.0f} s', flush=True)
    per = pd.concat(per, ignore_index=True)
    per['key'] = [E._key('fly', a, b, c) for a, b, c in zip(per['step'], per['setting'], per['tag'])]
    mv = pd.concat(mvs, ignore_index=True)
    pai = pd.concat([paired_rows(per), paired_rows(per, E.WIRINGS, 'all')], ignore_index=True)
    mvi = mv.set_index(['wirings', 'step', 'setting'])
    pai['mean_view_model'] = [mvi[f'value:{t}'].get((w, s, x)) for w, s, x, t in
                              zip(pai['wirings'], pai['step'], pai['setting'], pai['term'])]
    pai['mean_view_orn'] = [mvi[f'orn:{t}'].get((w, s, x)) for w, s, x, t in
                            zip(pai['wirings'], pai['step'], pai['setting'], pai['term'])]
    st2 = pd.read_csv(E.results_dir() / 'step2_settings.csv')
    ag = agree_rows(mv, st2, dec)
    f = letters_f(ag)
    cs = claws_somata_beside(tab, st2)
    ties = [dict(step=r['step'], setting=r['setting'], wirings=r['wirings'], column=c, ties=int(r[c]))
            for r in mv.to_dict('records') for c in mv.columns if c.endswith(':ties') and r[c]]
    E._write_csv(per, 'step3_model_flies.csv')
    E._write_csv(pai, 'step3_paired.csv')
    E._write_csv(mv, 'step3_mean_views.csv')
    E._write_csv(ag, 'step3_agree.csv')
    E._write_csv(cs, 'step3_claws_somata.csv')
    outcomes = [k for k, v in f.items() if v['applies']]
    rec = dict(part='step3', outcomes=outcomes, f=f, f_both=bool(all(v.get('applies') for v in f.values())),
               not_readable=ag.loc[ag['readable'] == 'not readable', 'key'].tolist(),
               letters_on_marked=letters_on_marked(ag), claws_somata=cs.to_dict('records'), ties=ties,
               missing_runs=missing, n_model_flies=int(per['tag'].nunique()), modes=modes, host=_host(), time=_now(),
               lock_sha256=lock.get('sha256'), choices_commit=commits.get('queue_commit'),
               seconds=round(time.time() - t0, 1))
    E._write_json(E.results_dir() / 'step3.json', rec)
    E.provenance('step3', lock, commits, choices_commit=commits.get('queue_commit'))
    return rec


def score_step_3(lock: Mapping) -> dict:
    """The score's call: step 3's (f) per term from step3.json when it was written on this lock (`--part step3` writes
    it), else RuntimeError; 'outcomes' the letters among 'f_pattern' and 'f_strength' that hold."""
    p = E.results_dir() / 'step3.json'
    if not p.exists():
        raise RuntimeError('step 3 has not run (--part step3)')
    rec = json.loads(p.read_text())
    if rec.get('lock_sha256') != lock.get('sha256'):
        raise RuntimeError('step3.json was written on another lock')
    return dict(outcomes=list(rec.get('outcomes') or []), f=rec.get('f'), f_both=rec.get('f_both'),
                not_readable=rec.get('not_readable'), letters_on_marked=rec.get('letters_on_marked'),
                claws_somata=rec.get('claws_somata'), ties=rec.get('ties'), missing_runs=rec.get('missing_runs'),
                n_model_flies=rec.get('n_model_flies'), choices_commit=rec.get('choices_commit'))


PARTS_CLI: Tuple[str, ...] = ('reread_step3', 'identities', 'step3', 'units')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS_CLI)
    ap.add_argument('--shard', default='0/1')
    ap.add_argument('--jobs', type=int, default=1)
    a = ap.parse_args(argv)
    if a.part == 'reread_step3':
        out = part_reread_step3(a.shard, a.jobs)
    elif a.part == 'units':
        us = units()
        out = dict(n=len(us), by_source={s: sum(u.source == s for u in us) for s in ('E147', 'E150', 'E151')},
                   done=sum(unit_path(u).exists() for u in us))
    else:
        out = globals()[f'part_{a.part}']()
    print(json.dumps(out, indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()
