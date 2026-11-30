#!/usr/bin/env python3
"""E156 step 3 (viki's part; experiment_priorities.md, E156, design step 4; planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-11-29 21:33; viki's parts claimed 2026-11-29 21:57): the populations of model
flies against the model flies' own inputs. No simulation, no fit, no gate adopted: saved runs are read again at the ORN
stage only, and on the pattern of sharing every class is a description (E155's `wording`).

It builds on disco's module, experiments/E156_yardstick_like_for_like.py (imported as L: the lock, the pairing, the
populations' settings, the model's own input and its reading, the folders), on E155's step 3
(experiments/E155_model_flies_paired.py, S3: the 432 units, their saved runs and their views at the downstream stages,
the mean views, the weighted resamples, the reads guard) and on E155's module (E: the steps, the references, the split
by term, the resamples), and copies none of them.

What is read (the lock's DEFINITIONS 'model_fly_inputs' and 'pairing', its RESAMPLING_RULE, its POPULATION_SETTINGS):
- each of E155's 432 saved model flies (S3's units, in the order of E155's units.json) is read again at the ORN stage
  from its run's saved input (`kcq.stage_readings.read_run` with stages ['orn'], E134's default ORN reading: the
  stage's curve, noise and criterion, the flies of all ORN recordings, the wiring's seed index, E136's `seed_index`),
  per panel its input is read on (megamat; validation2; the mixtures on both cmix and kmix); its values are kept
  (`run_unit`) and its views on a step's odors made exactly as the model's own input's are (L's
  `model_input_wiring_views`: the ORN stage's criterion on the values, `population_views` on the step's odors);
- per step from the ORNs with model flies (POPULATION_SETTINGS) and per setting: the population's mean view on T (its
  model flies' views at the downstream stage from E155's step-3 units, equal weight, L's `population_views`) against
  the model flies' own inputs' mean view over the same model flies, two fixed predictions against the same resampled
  downstream means (L's `pair`, E143's draws of the downstream flies; deciding), with per term the values, the shares
  below and above, the ties within 1e-12 (counted in neither share) and the class; beside, the paired share as E155's
  step 3 reads it (each resample redraws the input flies with E155's upstream draws, every model fly with its own
  input); and E155's step-3 class as scored (against the ORN flies' mean view) beside;
- all eight wirings beside for the settings saved on eight (the family; the lock's judgment 9), each side over the same
  model flies.

The guards, read before any class (the entry's step 3, E155's step-3 rulings, the lock's 'no_class'):
- 'reads': no unheld read among the 432, and no planned read missing on T (E155 step 3's `identity_reads`);
- 'orn_reads': every unit's ORN stage read from its run's saved input;
- 'populations': every population on T holds every planned model fly (every ORN fly of the yardstick on each T
  wiring) at the downstream stage and an own input for each of them; for the all-eight rows, on all eight wirings;
- 'input_flies': every model fly's input fly is among the yardstick's ORN flies (the paired draws' columns);
- 'e155_values': the populations' mean views through this path give E155's step-3 values (step3_mean_views.csv, every
  term column, on T and on all eight) within the lock's identity_tol;
- 'reading_path': the family's lab-input runs (E143's `setting_runs`, E134's held runs) read at the ORN stage through
  this path give E134's saved ORN-stage populations (the model's own input, group '<input>_fitted', L's
  `model_input_path`) within identity_tol, values and views on every step's odors, on every wiring found (a T wiring
  not found fails it; an S wiring not found is named and takes the class of the all-eight rows only).
A failing 'reads', 'orn_reads', 'input_flies' or deciding 'reading_path' row classes nothing (every population 'no
class'); a failing row of one population takes that population's class (and S keeps none, as the lock's 'no_class'
says). Each failing guard row is named in 'guards_failed', which the score reads for (j).

Beside, a description deciding nothing: the family's own-input pattern at validation2's six and at the control mixtures
against the entry's prose values (1.158, 1.260; PROBE_BESIDE), within the lock's probe_tol.

Outputs (`--part step3`, after every unit is read): in <shared>/results/E156_yardstick_like_for_like/
step3_populations.csv (T, one row per step, setting and term: the score's 'populations'), step3_populations_all.csv
(all eight wirings beside), step3_guard_<name>.csv, step3.json and provenance_step3.json; every table has a `key`
column of ASCII row names. The units' reads stay local, in outputs/E156_yardstick_like_for_like/step3_units/ (one
parquet per unit, written atomically; units.json published once, atomically, and checked against E155's list).

Usage (from the repository root, with -m; single-thread processes; the reads take about a minute or two):
    OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 nice -n 10 ./venv/bin/python -u -m experiments.E156_model_fly_inputs \\
        --part reread --shard k/n [--jobs J]     # resumable; any shard split, on this host
    ./venv/bin/python -u -m experiments.E156_model_fly_inputs --part units     # the units' count and how many are read
    ./venv/bin/python -u -m experiments.E156_model_fly_inputs --part step3     # once every unit is read
"""
from __future__ import annotations

import argparse
import json
import os
import socket
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd

from experiments import E155_model_flies_paired as S3
from experiments import E155_no_step_by_term as E
from experiments import E156_yardstick_like_for_like as L
from kcq import harness as H

SCRIPT = 'experiments/E156_model_fly_inputs.py'
PART = 'step3'
STEPS: Tuple[str, ...] = tuple(L.POPULATION_SETTINGS)
# the panels a model fly's input is read on at the ORN stage (kcq.stage_readings' `run_panels` of its input)
INPUT_PANELS: Dict[str, Tuple[str, ...]] = {'megamat': ('megamat',), 'validation2': ('validation2',),
                                            'mixtures': ('cmix', 'kmix')}
DECIDING, BESIDE_ALL = 'T', 'all'
IDENTITY_TOL, TIE_TOL, PROBE_TOL = L.IDENTITY_TOL, L.TIE_TOL, L.PROBE_TOL
N_BOOT = L.N_BOOT
FAMILY = 'family'
# the entry's prose ("the model flies' own inputs 1.158 ... 1.260"), the family's own-input pattern; beside, no guard
PROBE_BESIDE: Dict[Tuple[str, str], float] = {('orn->validation2/k', FAMILY): 1.158, ('orn->cmix', FAMILY): 1.260}
GLOBAL_GUARDS: Tuple[str, ...] = ('reads', 'orn_reads', 'input_flies')
CLAIM_STALE_HOURS = 6.0
DIRS: Dict[str, Path] = {}
_C: Dict[object, object] = {}


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


# ---------------------------------------------------------------------------
# the units and their reads

def units_dir() -> Path:
    d = Path(DIRS['units']) if 'units' in DIRS else L.local_dir('step3_units')
    d.mkdir(parents=True, exist_ok=True)
    return d


def claims_dir() -> Path:
    d = Path(DIRS['claims']) if 'claims' in DIRS else L.local_dir('step3_claims')
    d.mkdir(parents=True, exist_ok=True)
    return d


def units() -> List[S3.Unit]:
    """E155's 432 units (its units.json order, S3's `units`)."""
    return list(S3.units())


def units_list_path() -> Path:
    return units_dir() / 'units.json'


def publish_units_list(us: Sequence[S3.Unit]) -> Path:
    """units.json beside the reads: written whole to a temporary file and published by one hard link (atomic, and
    refused if it exists), so that no reader sees it empty or cut short (E155's race, a99c829); where it exists already
    its list must be `us` (index and tag), else RuntimeError."""
    p = units_list_path()
    if not p.exists():
        body = json.dumps(dict(units=[u._asdict() for u in us], host=_host(), time=_now(), **H.code_commits()),
                          indent=1, default=str) + '\n'
        tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
        tmp.write_text(body)
        try:
            os.link(tmp, p)
        except FileExistsError:
            pass
        except OSError:                     # a file system without hard links: replace only if still absent
            if not p.exists():
                os.replace(tmp, p)
        finally:
            if tmp.exists():
                tmp.unlink()
    listed = json.loads(p.read_text())['units']
    if [(int(x['index']), str(x['tag'])) for x in listed] != [(int(u.index), str(u.tag)) for u in us]:
        raise RuntimeError(f"{p} lists other units than E155's units.json")
    return p


def shard_of(us: Sequence[S3.Unit], k: int, n: int) -> List[S3.Unit]:
    return [u for u in us if u.index % n == k]


def unit_path(u: S3.Unit) -> Path:
    return units_dir() / f'u{u.index:04d}.parquet'


def _pid_alive(pid: int) -> bool:
    try:
        os.kill(int(pid), 0)
        return True
    except (OSError, ValueError):
        return False


def claim(u: S3.Unit) -> bool:
    """An exclusive claim of a unit (host, pid, time); a stale one (this host's with its pid gone, or older than
    CLAIM_STALE_HOURS) is taken over. Claims are never deleted."""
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


def _e134_lock() -> Mapping:
    if 'e134_lock' not in _C:
        from kcq import stage_readings as R
        _C['e134_lock'] = R.require_lock()
    return _C['e134_lock']


def _flies():
    """The ORN flies a model fly's ORN stage is read against: all the stage's recordings (a FlyCache, E134's)."""
    if 'flies' not in _C:
        from kcq import stage_readings as R
        _C['flies'] = R.FlyCache()
    return _C['flies']


def read_orn(run, wiring: str, flies=None, lock: Optional[Mapping] = None) -> Dict[str, pd.DataFrame]:
    """A saved run's ORN stage (its saved input) read as E134 read the family's (`read_run`, the default ORN reading,
    the wiring's seed index): per panel, the population's values (glomeruli x odors, after the curve and the noise),
    APL on."""
    from experiments import E136_stage_population_fit as E136m
    from kcq import stage_readings as R
    rd = R.read_run(run, stages=['orn'], lock=_e134_lock() if lock is None else lock,
                    flies=_flies() if flies is None else flies, seed_index=E136m.seed_index(wiring))
    out = {}
    for (st, pan, cond), pop in rd.populations.items():
        if st == 'orn' and cond == 'on':
            v = pop.values.copy()
            v.index = [str(g) for g in v.index]
            v.columns = [str(o) for o in v.columns]
            out[pan] = v
    return out


def values_long(vals: Mapping[str, pd.DataFrame]) -> pd.DataFrame:
    """Per panel the values as long rows (panel, glomerulus, odor, value) in their row and column order."""
    rows = []
    for pan, V in vals.items():
        g = np.repeat(np.asarray(V.index, dtype=object), V.shape[1])
        o = np.tile(np.asarray(V.columns, dtype=object), V.shape[0])
        rows.append(pd.DataFrame(dict(panel=pan, glomerulus=g, odor=o, value=V.to_numpy(dtype=float).ravel())))
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=['panel', 'glomerulus', 'odor',
                                                                                 'value'])


def values_wide(rows: pd.DataFrame, panel: str) -> Optional[pd.DataFrame]:
    """`values_long`'s inverse for one panel (rows and columns in their saved order); None if the panel is absent."""
    x = rows[rows['panel'] == panel]
    if not len(x):
        return None
    gl, od = list(pd.unique(x['glomerulus'].astype(str))), list(pd.unique(x['odor'].astype(str)))
    V = x.assign(glomerulus=x['glomerulus'].astype(str), odor=x['odor'].astype(str)).pivot(
        index='glomerulus', columns='odor', values='value').reindex(index=gl, columns=od)
    V.index.name, V.columns.name = None, None
    return V.astype(float)


def run_unit(u: S3.Unit) -> dict:
    """A unit's ORN stage read again and written atomically (`values_long` rows with the unit's fields; one row
    'missing' where its run or its saved input is not found)."""
    t0 = time.time()
    run = S3.load_run(u)
    if run is None or getattr(run, 'orn', None) is None:
        df = pd.DataFrame([dict(panel='missing', glomerulus='', odor='', value=np.nan)])
    else:
        df = values_long(read_orn(run, u.wiring))
        if not len(df):
            df = pd.DataFrame([dict(panel='missing', glomerulus='', odor='', value=np.nan)])
        del run
    for c in ('index', 'source', 'setting', 'src_setting', 'input', 'fly', 'wiring', 'tag'):
        df[c] = getattr(u, c)
    df['held'] = bool(u.held)
    p = unit_path(u)
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    df.to_parquet(tmp, index=False)
    os.replace(tmp, p)
    return dict(unit=u.index, rows=int(len(df)), seconds=round(time.time() - t0, 2))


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


def part_reread(shard: str = '0/1', jobs: int = 1) -> dict:
    """One shard's reads (`--shard k/n`) in `jobs` processes; resumable (a unit with its file is skipped). The lock and
    disco's step 0 first; the reads are values only (no share, no class)."""
    L.require_lock()
    L.require_step0()
    k, n = (int(x) for x in shard.split('/'))
    us = units()
    publish_units_list(us)
    t0 = time.time()
    args = [(k, n, j, jobs) for j in range(jobs)]
    if jobs > 1:
        import multiprocessing as mp
        with mp.get_context('fork').Pool(jobs) as pool:
            res = pool.map(_worker, args)
    else:
        res = [_worker(a) for a in args]
    done = [x for r in res for x in r]
    rec = dict(shard=shard, jobs=jobs, units=len(shard_of(us, k, n)), read=len(done),
               seconds=round(time.time() - t0, 1), host=_host(), time=_now(), **H.code_commits())
    L._write_json(units_dir() / f'shard_{k}of{n}_{_host()}_{os.getpid()}.json', rec)
    return rec


def unit_table(us: Optional[Sequence[S3.Unit]] = None) -> pd.DataFrame:
    """Every unit's read; RuntimeError until every unit is read."""
    us = units() if us is None else list(us)
    missing = [u.index for u in us if not unit_path(u).exists()]
    if missing:
        raise RuntimeError(f'{len(missing)} of {len(us)} step-3 ORN reads are not done yet (e.g. {missing[:5]})')
    return pd.concat([pd.read_parquet(unit_path(u)) for u in us], ignore_index=True)


# ---------------------------------------------------------------------------
# the model flies' own inputs

def own_input_views(values: pd.DataFrame, odors: Sequence[str], name: str = '') -> Dict[str, pd.Series]:
    """One model fly's own input read as the model's own input is (L's `model_input_wiring_views`): the ORN stage's
    criterion on the values, `population_views` on `odors`."""
    from data_prep import stage_population_data as D
    from kcq import population_fit as PF
    pop = PF.Population.from_criterion(values, float(D.CRITERIA['orn']), name=name or 'model_fly_input',
                                       named_units=True)
    return PF.population_views(pop, list(odors), parts=list(E.PARTS))


def own_views_at(orn_table: pd.DataFrame, step_name: str, tags: Optional[Sequence[str]] = None
                 ) -> Dict[str, Dict[str, pd.Series]]:
    """Per model fly (tag) its own input's views on a step's odors, at the step's ORN panel; a fly whose read lacks
    the panel is left out."""
    inp, pan = L.INPUT_PANEL[step_name]
    od = tuple(E.step_odors(step_name))
    x = orn_table[orn_table['panel'] == pan]
    if tags is not None:
        x = x[x['tag'].isin(list(tags))]
    out = {}
    for tag, g in x.groupby('tag', sort=True):
        key = ('own', str(tag), pan, od)
        if key not in _C:
            _C[key] = own_input_views(values_wide(g, pan), od, name=str(tag))
        out[str(tag)] = _C[key]
    return out


# ---------------------------------------------------------------------------
# the populations against their own inputs

def fly_views(pop_table: pd.DataFrame, step_name: str):
    """E155 step 3's `fly_views` of the population table at a step (index, views, unheld left out), cached per table
    object and step."""
    key = ('fv', id(pop_table), step_name)
    if key not in _C:
        _C[key] = S3.fly_views(pop_table, step_name)
    return _C[key]


def _mean_view(views: Sequence[Mapping[str, pd.Series]], ref) -> Dict[str, pd.Series]:
    return S3._mean_view(views, ref)


def population_class(pop_views: Sequence[Mapping[str, pd.Series]], own_views: Sequence[Mapping[str, pd.Series]],
                     orn_flies: Sequence[str], step_name: str, n_boot: int = N_BOOT) -> dict:
    """A population's mean view (its model flies' views, equal weight) against its model flies' own inputs' mean view
    (the same model flies, in the same order): 'fixed' (deciding) two fixed predictions against the same resampled
    downstream means (L's `pair`); 'paired' (beside) each resample redrawing the input flies with E155's upstream draws
    (E's `paired_weights`), every model fly with its own input. Per class term the values, shares, ties and classes."""
    ref = E.reference(step_name)
    mv, ov = _mean_view(pop_views, ref), _mean_view(own_views, ref)
    p = L.pair(mv, ov, step_name, n_boot=n_boot)
    out = {}
    for c in L.CLASS_TERMS:
        out.update({f'value:{c}': p[f'{c}:a'], f'own_inputs:{c}': p[f'{c}:b'], f'fixed:{c}:below': p[f'{c}:below'],
                    f'fixed:{c}:above': p[f'{c}:above'], f'fixed:{c}:ties': p[f'{c}:ties'],
                    f'fixed:{c}:cls': p[f'{c}:cls']})
    out['value:level'], out['own_inputs:level'] = p['level:a'], p['level:b']
    # beside: the input flies redrawn (E155 step 3's 'paired')
    s = E.STEPS[step_name]
    Wd, Wu = E.paired_weights(step_name, n_boot)
    means = ref.means_of(Wd)
    up_names = list(E.source_flies(s.up))
    flies = sorted(set(orn_flies))
    Wf = Wu[:, [up_names.index(f) for f in flies]]
    fl = np.asarray(list(orn_flies), dtype=object)
    per_pop = {f: _mean_view([pop_views[i] for i in np.flatnonzero(fl == f)], ref) for f in flies}
    per_own = {f: _mean_view([own_views[i] for i in np.flatnonzero(fl == f)], ref) for f in flies}
    res = E.terms_arrays(S3._weighted(per_pop, flies, Wf, ref), ref, means)
    y = E.terms_arrays(S3._weighted(per_own, flies, Wf, ref), ref, means)
    for c in L.CLASS_TERMS:
        lo, hi, ties = L.shares(res, y, c)
        out.update({f'paired:{c}:below': lo, f'paired:{c}:above': hi, f'paired:{c}:ties': ties,
                    f'paired:{c}:cls': E.classify(lo, hi)})
    return out


def _e155_mean_views() -> pd.DataFrame:
    p = L.lock_files()['e155_step3_mean_views']
    return pd.read_csv(p, float_precision='round_trip')


def population_rows(pop_table: pd.DataFrame, own: Mapping[str, Mapping[str, Mapping[str, pd.Series]]],
                    steps: Sequence[str] = STEPS, n_boot: int = N_BOOT,
                    no_class_global: bool = False, failed: Optional[Set[Tuple[str, str, str]]] = None,
                    e155: Optional[pd.DataFrame] = None) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Per step, setting and wirings ('T' deciding; 'all' beside where the setting holds model flies on every wiring):
    one row per class term (`population_class`), with the counts, the planned reads and E155's step-3 class as scored
    beside. `own` is per step the model flies' own-input views by tag (`own_views_at`). 'no class' for S (the lock's
    no_class), for every population when `no_class_global`, for a (wirings, step, setting) in `failed`, and for a
    population missing a planned read on T (at the downstream stage or in its own inputs). Returns (the population
    rows, a summary row per population)."""
    failed = set(failed or ())
    e3 = None
    if e155 is not None and len(e155):
        e3 = e155.set_index(['wirings', 'step', 'setting'])
    rows, summ = [], []
    for n in steps:
        idx, views, unheld = fly_views(pop_table, n)
        if not len(idx):
            continue
        ow = own.get(n, {})
        for setting in L.POPULATION_SETTINGS.get(n, ()):
            for tag, wirings in ((DECIDING, tuple(E.T_WIRINGS)), (BESIDE_ALL, tuple(E.WIRINGS))):
                g = idx[(idx['setting'] == setting) & idx['wiring'].isin(list(wirings))]
                planned = S3.planned_count(n, wirings)
                if tag == BESIDE_ALL and int(len(g)) < planned:
                    continue                        # all eight beside only for the settings saved on eight
                have = [i for i in g.index if str(idx.loc[i, 'tag']) in ow]
                missing_down, missing_own = planned - int(len(g)), int(len(g)) - len(have)
                rec0 = dict(wirings=tag, step=n, setting=setting, n_model_flies=int(len(g)), planned=planned,
                            missing_planned=missing_down, missing_own_inputs=missing_own,
                            n_input_flies=int(g['orn_fly'].nunique()) if len(g) else 0, unheld_left_out=int(unheld))
                why = []
                if setting in L.NO_CLASS:
                    why.append("S keeps no class (the lock's no_class)")
                if no_class_global:
                    why.append('a guard of every population failed')
                if (tag, n, setting) in failed:
                    why.append("this population's guard failed")
                if missing_down > 0 or missing_own > 0:
                    why.append('a planned read is missing')
                if not have:
                    summ.append(dict(key=L._key('pop', tag, n, setting), **rec0, read=False,
                                     no_class_why='; '.join(why)))
                    continue
                res = population_class([views[i] for i in have], [ow[str(idx.loc[i, 'tag'])] for i in have],
                                       [str(idx.loc[i, 'orn_fly']) for i in have], n, n_boot)
                nc = bool(why)
                summ.append(dict(key=L._key('pop', tag, n, setting), **rec0, read=True, no_class=nc,
                                 no_class_why='; '.join(why)))
                for c in L.CLASS_TERMS:
                    cls = 'no class' if nc else res[f'fixed:{c}:cls']
                    pcls = 'no class' if nc else res[f'paired:{c}:cls']
                    scored = scored_v = None
                    if e3 is not None and (tag, n, setting) in e3.index:
                        scored = e3.loc[(tag, n, setting), f'fixed:{c}:cls']
                        scored_v = float(e3.loc[(tag, n, setting), f'value:{c}'])
                    rows.append(dict(key=L._key('pop', tag, n, setting, c), wirings=tag, step=n, setting=setting,
                                     term=c, value=res[f'value:{c}'], own_inputs=res[f'own_inputs:{c}'],
                                     level=res['value:level'], own_inputs_level=res['own_inputs:level'],
                                     below=res[f'fixed:{c}:below'], above=res[f'fixed:{c}:above'],
                                     ties=int(res[f'fixed:{c}:ties']), cls=cls, wording=L.wording(cls, c),
                                     paired_below=res[f'paired:{c}:below'], paired_above=res[f'paired:{c}:above'],
                                     paired_ties=int(res[f'paired:{c}:ties']), paired_cls=pcls,
                                     modes_differ=bool(cls != pcls), e155_value_as_scored=scored_v,
                                     e155_cls_as_scored=scored, beside=bool(n in L.BESIDE_STEPS or tag != DECIDING),
                                     **{k: v for k, v in rec0.items() if k not in ('wirings', 'step', 'setting')},
                                     no_class_why='; '.join(why)))
    return pd.DataFrame(rows), pd.DataFrame(summ)


# ---------------------------------------------------------------------------
# the guards

def _frame(rows: List[dict]) -> pd.DataFrame:
    df = pd.DataFrame(rows)
    if not len(df):
        df = pd.DataFrame(columns=['key', 'passed'])
    return df


def guard_reads() -> pd.DataFrame:
    """E155 step 3's reads guard: no unheld read among the units, every planned read on T (S3's `identity_reads`)."""
    return S3.identity_reads()


def guard_orn_reads(orn_table: pd.DataFrame, us: Sequence[S3.Unit]) -> pd.DataFrame:
    """Every unit's ORN stage read, on every panel its input is read on."""
    rows = []
    got = orn_table.groupby('tag')['panel'].agg(lambda s: sorted(set(map(str, s)))).to_dict() if len(orn_table) else {}
    for u in us:
        want = sorted(INPUT_PANELS.get(u.input, ()))
        have = [p for p in got.get(u.tag, []) if p != 'missing']
        rows.append(dict(key=L._key('orn_read', u.index), unit=u.index, tag=u.tag, input=u.input,
                         panels=';'.join(have), passed=bool(want and all(p in have for p in want))))
    return _frame(rows)


def guard_populations(summ: pd.DataFrame) -> pd.DataFrame:
    """Every population (T, and all eight where read) holds every planned model fly and an own input for each."""
    if not len(summ):
        return _frame([])
    x = summ.copy()
    x['passed'] = (x['missing_planned'] == 0) & (x['missing_own_inputs'] == 0) & x['read'].astype(bool)
    return x[['key', 'wirings', 'step', 'setting', 'n_model_flies', 'planned', 'missing_planned',
              'missing_own_inputs', 'passed']]


def guard_input_flies(pop_table: pd.DataFrame, steps: Sequence[str] = STEPS) -> pd.DataFrame:
    """Every model fly's input fly among the yardstick's ORN flies (the paired draws' columns)."""
    rows = []
    for n in steps:
        idx, _, _ = fly_views(pop_table, n)
        up = set(E.source_flies(E.STEPS[n].up))
        for setting in L.POPULATION_SETTINGS.get(n, ()):
            g = idx[idx['setting'] == setting] if len(idx) else idx
            bad = sorted(set(map(str, g['orn_fly'])) - up) if len(g) else []
            rows.append(dict(key=L._key('input_flies', n, setting), step=n, setting=setting,
                             n_input_flies=int(g['orn_fly'].nunique()) if len(g) else 0, not_found=';'.join(bad),
                             passed=bool(len(g) and not bad)))
    return _frame(rows)


def guard_e155_values(pop_table: pd.DataFrame, e155: pd.DataFrame, steps: Sequence[str] = STEPS) -> pd.DataFrame:
    """The populations' mean views through this path give E155's step-3 values (every term column E155 saved), on T
    and on all eight."""
    rows = []
    for n in steps:
        idx, views, _ = fly_views(pop_table, n)
        ref = E.reference(n)
        for r in e155[e155['step'] == n].to_dict('records'):
            ws = tuple(E.T_WIRINGS) if r['wirings'] == DECIDING else tuple(E.WIRINGS)
            g = idx[(idx['setting'] == r['setting']) & idx['wiring'].isin(list(ws))] if len(idx) else idx
            if not len(g):
                rows.append(dict(key=L._key('e155', r['wirings'], n, r['setting']), wirings=r['wirings'], step=n,
                                 setting=r['setting'], max_abs_diff=np.inf, passed=False))
                continue
            t = E.terms([_mean_view([views[i] for i in g.index], ref)], ref).iloc[0]
            cols = [c for c in E.TERM_COLUMNS if f'value:{c}' in r and c in t.index]
            d = max(E._diff(t[c], r[f'value:{c}']) for c in cols)
            rows.append(dict(key=L._key('e155', r['wirings'], n, r['setting']), wirings=r['wirings'], step=n,
                             setting=r['setting'], n_columns=len(cols), max_abs_diff=d,
                             passed=bool(d <= IDENTITY_TOL)))
    return _frame(rows)


def _lab_runs(input_: str, wirings: Sequence[str] = E.WIRINGS) -> Dict[str, object]:
    from experiments import E143_megamat_fly_sampling as E143
    return E143.setting_runs(E143.SETTING_BY_NAME[FAMILY], input_, list(wirings))


def guard_reading_path(lab_runs: Optional[Mapping[str, Mapping[str, object]]] = None) -> pd.DataFrame:
    """The family's lab-input runs read at the ORN stage through `read_orn` against E134's saved ORN-stage populations
    of group '<input>_fitted' (the model's own input): the values (same glomeruli and odors, NaN where NaN) and the
    views on every step's odors (against L's `model_input_wiring_views`), per input, panel and wiring found."""
    rows = []
    for inp, pans in INPUT_PANELS.items():
        runs = _lab_runs(inp) if lab_runs is None else dict(lab_runs.get(inp, {}))
        for w in E.WIRINGS:
            deciding = w in E.T_WIRINGS
            if w not in runs:
                rows.append(dict(key=L._key('path', inp, w), input=inp, panel='', wiring=w, deciding=deciding,
                                 found=False, max_abs_diff=np.inf, passed=False))
                continue
            vals = read_orn(runs[w], w)
            for pan in pans:
                p = L.model_input_path(w, inp, pan)
                if pan not in vals or not p.exists():
                    rows.append(dict(key=L._key('path', inp, pan, w), input=inp, panel=pan, wiring=w,
                                     deciding=deciding, found=pan in vals, max_abs_diff=np.inf, passed=False))
                    continue
                a, b = vals[pan], pd.read_parquet(p)
                b.index, b.columns = [str(x) for x in b.index], [str(x) for x in b.columns]
                same = list(a.index) == list(b.index) and list(a.columns) == list(b.columns)
                A, B = a.to_numpy(dtype=float), b.reindex(index=a.index, columns=a.columns).to_numpy(dtype=float)
                d = float(np.nanmax(np.abs(A - B))) if same and np.isfinite(A).any() else np.inf
                if same and (np.isnan(A) != np.isnan(B)).any():
                    d = np.inf
                dv = 0.0
                for n in STEPS:
                    if L.INPUT_PANEL[n] != (inp, pan):
                        continue
                    mine = own_input_views(a, E.step_odors(n))
                    theirs = L.model_input_wiring_views(n, w)
                    if theirs is None:
                        dv = np.inf
                        continue
                    for q, s in theirs.items():
                        x, y = mine[q].reindex(s.index).to_numpy(dtype=float), s.to_numpy(dtype=float)
                        if (np.isnan(x) != np.isnan(y)).any():
                            dv = np.inf
                        elif np.isfinite(x).any():
                            dv = max(dv, float(np.nanmax(np.abs(x - y))))
                rows.append(dict(key=L._key('path', inp, pan, w), input=inp, panel=pan, wiring=w, deciding=deciding,
                                 found=True, same_labels=bool(same), max_abs_diff=max(d, dv), values_diff=d,
                                 views_diff=dv, passed=bool(same and d <= IDENTITY_TOL and dv <= IDENTITY_TOL)))
    return _frame(rows)


def judge_guards(guards: Mapping[str, pd.DataFrame]) -> Tuple[bool, Set[Tuple[str, str, str]], List[str]]:
    """(every population without a class, the (wirings, step, setting) without one, the failing rows' keys): a failing
    'reads', 'orn_reads' or 'input_flies' row, or a deciding 'reading_path' row (a T wiring), classes nothing; a failing
    non-deciding 'reading_path' row takes the all-eight rows' classes; a failing 'populations' or 'e155_values' row its
    population's; an 'input_flies' row of a step and setting fails that setting at every wirings too."""
    no_global, failed, keys = False, set(), []
    for name, df in guards.items():
        if not len(df) or 'passed' not in df:
            continue
        bad = df[~df['passed'].astype(bool)]
        keys += [f'{name}:{k}' for k in bad['key'].astype(str)]
        if not len(bad):
            continue
        if name in GLOBAL_GUARDS:
            no_global = True
        elif name == 'reading_path':
            if bad['deciding'].astype(bool).any():
                no_global = True
            else:
                failed |= {(BESIDE_ALL, n, s) for n, ss in L.POPULATION_SETTINGS.items() for s in ss}
        elif name in ('populations', 'e155_values'):
            failed |= {(str(r['wirings']), str(r['step']), str(r['setting'])) for r in bad.to_dict('records')}
    return no_global, failed, keys


def probe_beside(rows: pd.DataFrame) -> List[dict]:
    """The family's own-input pattern against the entry's prose values (a description; no guard)."""
    out = []
    x = rows[(rows['wirings'] == DECIDING) & (rows['term'] == 'pattern')] if len(rows) else rows
    for (n, s), v in PROBE_BESIDE.items():
        y = x[(x['step'] == n) & (x['setting'] == s)] if len(x) else x
        here = float(y['own_inputs'].iloc[0]) if len(y) else np.nan
        d = E._diff(here, v)
        out.append(dict(key=L._key('probe_own_inputs', n, s), step=n, setting=s, here=here, printed=v,
                        max_abs_diff=d, within=bool(d <= PROBE_TOL)))
    return out


# ---------------------------------------------------------------------------
# step 3 and the score's call

def part_step3(n_boot: int = N_BOOT) -> dict:
    """Step 3 on the lock, after disco's step 0 and every unit's read: the guards first (step3_guard_*.csv), then the
    populations against their own inputs (step3_populations.csv on T, step3_populations_all.csv beside), step3.json."""
    lock = L.require_lock()
    L.require_step0()
    commits = H.code_commits()
    t0 = time.time()
    us = units()
    publish_units_list(us)
    orn = unit_table(us)
    pop = L.step3_table()
    e155 = _e155_mean_views()
    own = {n: own_views_at(orn, n) for n in STEPS}
    print(f'step 3: {len(us)} reads, own views {time.time() - t0:.0f} s', flush=True)
    guards = {'reads': guard_reads(), 'orn_reads': guard_orn_reads(orn, us), 'input_flies': guard_input_flies(pop),
              'e155_values': guard_e155_values(pop, e155), 'reading_path': guard_reading_path()}
    # the populations' guard needs the counts, read without classing (the classes are made below, after judging)
    _, summ0 = _counts_only(pop, own)
    guards['populations'] = guard_populations(summ0)
    for nm, df in guards.items():
        L._write_csv(df, f'step3_guard_{nm}.csv')
        print(f"step 3 guard {nm}: {bool(df['passed'].all()) if len(df) else 'empty'} {time.time() - t0:.0f} s",
              flush=True)
    no_global, failed, keys = judge_guards(guards)
    rows, summ = population_rows(pop, own, n_boot=n_boot, no_class_global=no_global, failed=failed, e155=e155)
    t_rows = rows[rows['wirings'] == DECIDING].reset_index(drop=True)
    a_rows = rows[rows['wirings'] != DECIDING].reset_index(drop=True)
    L._write_csv(t_rows, 'step3_populations.csv')
    L._write_csv(a_rows, 'step3_populations_all.csv')
    L._write_csv(summ, 'step3_population_counts.csv')
    ties = [dict(key=r['key'], ties=int(r['ties'])) for r in t_rows.to_dict('records') if r['ties']]
    rec = dict(part=PART, script=SCRIPT, outcomes=[], guards={k: dict(rows=int(len(v)),
                                                                     passed=bool(v['passed'].all()) if len(v) else None)
                                                             for k, v in guards.items()},
               guards_failed=keys, no_class_global=no_global, failed_populations=sorted('|'.join(x) for x in failed),
               n_units=len(us), n_model_flies=int(len(set(orn['tag']))), ties=ties, probe_beside=probe_beside(rows),
               tables=['step3_populations.csv', 'step3_populations_all.csv', 'step3_population_counts.csv'] +
               [f'step3_guard_{k}.csv' for k in guards], n_boot=n_boot, seconds=round(time.time() - t0, 1),
               host=_host(), time=_now(), lock_sha256=lock.get('sha256'))
    L._write('step3.json', rec)
    L._write(f'provenance_{PART}.json', dict(part=PART, script=SCRIPT, **commits, host=_host(), time=_now(),
                                             lock_sha256=lock.get('sha256'), seconds=rec['seconds'],
                                             units_list=str(units_list_path()),
                                             e155_units=str(L.lock_files()['e155_step3_units'])))
    return {k: rec[k] for k in ('guards', 'guards_failed', 'no_class_global', 'n_model_flies', 'probe_beside',
                                'seconds')}


def _counts_only(pop: pd.DataFrame, own: Mapping[str, Mapping[str, Mapping[str, pd.Series]]],
                 steps: Optional[Sequence[str]] = None) -> Tuple[None, pd.DataFrame]:
    """The populations' counts (model flies, planned, missing at the downstream stage and in the own inputs), with no
    share and no class."""
    summ = []
    for n in (tuple(L.POPULATION_SETTINGS) if steps is None else steps):
        idx, _, unheld = fly_views(pop, n)
        if not len(idx):
            continue
        ow = own.get(n, {})
        for setting in L.POPULATION_SETTINGS.get(n, ()):
            for tag, wirings in ((DECIDING, tuple(E.T_WIRINGS)), (BESIDE_ALL, tuple(E.WIRINGS))):
                g = idx[(idx['setting'] == setting) & idx['wiring'].isin(list(wirings))]
                planned = S3.planned_count(n, wirings)
                if tag == BESIDE_ALL and int(len(g)) < planned:
                    continue
                have = sum(str(t) in ow for t in g['tag'])
                summ.append(dict(key=L._key('pop', tag, n, setting), wirings=tag, step=n, setting=setting,
                                 n_model_flies=int(len(g)), planned=planned, missing_planned=planned - int(len(g)),
                                 missing_own_inputs=int(len(g)) - int(have), read=bool(have)))
    return None, pd.DataFrame(summ)


def score_step_3(lock: Mapping) -> dict:
    """The score's call (disco's `part_step4` and `part_score`): step 3's populations (step3_populations.csv, T: one row
    per step, setting and term) and the failing guard rows ('guards_failed', for (j)), read back when step3.json was
    written on this lock; RuntimeError otherwise (`--part step3` writes them on viki, where the reads are)."""
    p = L.results_dir() / 'step3.json'
    if not p.exists():
        raise RuntimeError('step 3 has not run (--part step3)')
    rec = json.loads(p.read_text())
    if rec.get('lock_sha256') != lock.get('sha256'):
        raise RuntimeError('step3.json was written on another lock')
    rd = L.results_dir()
    pops = pd.read_csv(rd / 'step3_populations.csv')
    alls = pd.read_csv(rd / 'step3_populations_all.csv') if (rd / 'step3_populations_all.csv').exists() else None
    return dict(outcomes=[], populations=pops.to_dict('records'),
                populations_all=[] if alls is None else alls.to_dict('records'),
                guards_failed=list(rec.get('guards_failed') or []), guards=rec.get('guards'),
                no_class_global=rec.get('no_class_global'), n_model_flies=rec.get('n_model_flies'),
                ties=rec.get('ties'), probe_beside=rec.get('probe_beside'), lock_sha256=rec.get('lock_sha256'))


PARTS_CLI: Tuple[str, ...] = ('reread', 'units', 'step3')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS_CLI)
    ap.add_argument('--shard', default='0/1')
    ap.add_argument('--jobs', type=int, default=1)
    a = ap.parse_args(argv)
    if a.part == 'reread':
        out = part_reread(a.shard, a.jobs)
    elif a.part == 'units':
        us = units()
        out = dict(n=len(us), by_source={s: sum(u.source == s for u in us) for s in ('E147', 'E150', 'E151')},
                   read=sum(unit_path(u).exists() for u in us))
    else:
        out = part_step3()
    print(json.dumps(out, indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()
