#!/usr/bin/env python3
"""E177's outcome (a) read as a population of model flies: the arms of the letter, their bases and the unrefitted
family, megamat's four stages on each wiring, their mean and the error of the wirings' mean views (no simulation).

The entry's outcome (a) of the depletion at the PN boutons under the weaker normalization, at both pulses (E177;
experiment_priorities.md) reads: "It is read as a population of model flies and through the flies' sampling for a
near-tie." A model read as a population of flies (docs/main_goal.md, "The model as a population of flies") is read on
its wirings, each as one fly: every wiring's error, their mean, and the error of the wirings' mean views (the error
common to the wirings, hal's `wirings_as_flies`, row 'common'), as E136's stage table gives it. E177's score
(experiments/E177_bouton_depletion_pulses.py, `--part score`) kept each wiring's error on megamat (score_megamat.csv)
and the held-out panels' 'mean' and 'common' rows (score_panels.csv), but not megamat's 'common'; this reads it.

What is read (`part_population`), for each arm of the letter (classes.json's outcome 'arms'), its base and the family:
- at the flies' pulses the arm itself, and at 0.5 s its half-second twin ('-p05'), each against the references of
  that pulse as E177's score names them (`ref_names`: E175's reads at the flies' pulses, the reads of record at 0.5 s);
- megamat's four stages by E136's `score_megamat` on the saved reads, as E177's score reads them (the same names, the
  same registration, strength by odor, E136's readings): on T against the held-out half (the classes' reading), and
  beside on all eight wirings against all the flies;
- per name and reading: each wiring's stage error and each stage's error, their mean ('mean') and the error of the
  wirings' mean views ('common'); per arm the change from its base and from the family on 'mean' and on 'common', and
  the wirings on which it lies under each (`compare`). A description: it changes no class, letter or score table.

Not read here: the flies' sampling (E143's resamples). E177's lock and rulings define no resampled reading, and the one
precedent that read E143's resamples for a later experiment's classes (E144's `part_resampled`) did so only under a
lock amendment committed before any resampled number; that reading waits on a ruling.

Outputs, beside the score's tables in results/E177_bouton_depletion_pulses/: population.csv (one row per pulse, name,
reading and row), population.json (the comparisons) and provenance_population.json. Kept out of E177's script, so that
the read path's code state (E177's CODE_FILES) is unchanged.

Usage (from the repository root; no simulation):
    nice -n 10 ./venv/bin/python -u -m experiments.E177_population
"""
from __future__ import annotations

import argparse
import time
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E175_flies_pulse_stages as P
from experiments import E177_bouton_depletion_pulses as M

SCRIPT = 'experiments/E177_population.py'
# the readings: (label, half of the flies (None: all of them), which wirings): T against the held-out half (the
# classes'), and beside all eight against all the flies
READINGS: Tuple[Tuple[str, Optional[str], str], ...] = (('T, held-out half', 'held', 'T'),
                                                        ('all eight, all flies', None, 'all'))
SUMMARY_ROWS: Tuple[str, ...] = ('mean', 'common')


def population_rows(sc: Mapping[str, float], stages: Sequence[str], wirings: Sequence[str], **label) -> List[dict]:
    """One reading's rows from E136's `StageLoss` dict (`sc`, of `score_megamat` on `wirings`): one per wiring (its
    stage error 'stage' and each stage's error), 'mean' (their mean over the wirings) and 'common' (the error of the
    wirings' mean views: `sc`'s 'stage_error' and '<stage>_error'), each with `label`'s columns."""
    rows = [dict(label, row=w, stage=float(sc[f'stage_error_{w}']),
                 **{st: float(sc[f'{st}_error_{w}']) for st in stages}) for w in wirings]
    keys = ['stage', *stages]
    rows.append(dict(label, row='mean', **{k: float(np.mean([r[k] for r in rows])) for k in keys}))
    rows.append(dict(label, row='common', stage=float(sc['stage_error']),
                     **{st: float(sc[f'{st}_error']) for st in stages}))
    return rows


def compare(df: pd.DataFrame, arm: str, ref: str, reading: str, pulse: str) -> dict:
    """An arm against a reference in `population_rows`' rows (`df`: columns pulse, name, reading, row, stage): on
    'mean' and 'common' the arm minus the reference (megamat's stage error), and the wirings on which the arm's stage
    error lies under the reference's (of those both have); 'not read' where either lacks the reading."""
    x = df[(df.pulse == pulse) & (df.reading == reading)]
    a, r = x[x.name == arm].set_index('row'), x[x.name == ref].set_index('row')
    if not len(a) or not len(r):
        return dict(status='not read', arm=arm, ref=ref)
    ws = [w for w in a.index if w not in SUMMARY_ROWS and w in r.index]
    under = [w for w in ws if float(a.loc[w, 'stage']) < float(r.loc[w, 'stage'])]
    return dict(status='read', arm=arm, ref=ref, reading=reading, pulse=pulse,
                **{f'{k}_arm': float(a.loc[k, 'stage']) for k in SUMMARY_ROWS},
                **{f'{k}_ref': float(r.loc[k, 'stage']) for k in SUMMARY_ROWS},
                **{f'{k}_change': float(a.loc[k, 'stage'] - r.loc[k, 'stage']) for k in SUMMARY_ROWS},
                n_under=len(under), n_wirings=len(ws), under=under)


def targets(classes: Mapping) -> Dict[str, Dict[str, Dict[str, str]]]:
    """Per pulse, per arm of the letter (classes.json's outcome 'arms'; at 0.5 s its half-second twin): its registered
    name, its base's and the family's (E177's `ref_names` at the pulse)."""
    out: Dict[str, Dict[str, Dict[str, str]]] = {pk: {} for pk in M.PULSE_KEYS}
    for a in (classes.get('outcome') or {}).get('arms') or []:
        s = M.parse_spec(a)
        for pk in M.PULSE_KEYS:
            sp = s if pk == 'flies' else M.make_spec(s.base, s.steady, s.slowed, M.HALF_PULSE)
            refs = M.ref_names(pk)
            out[pk][sp.name] = dict(name=M.variant_name(sp.name), base=refs[s.base], family=refs[M.FAMILY])
    return out


def _stages(F) -> Tuple[str, ...]:
    """E177's stages (its `stages_read`, without writing stage_classes.json): E136's LOSS_STAGES, each readable on the
    measure in force; RuntimeError otherwise."""
    cl = F.stage_classes_on_measure(F.MEASURES[F.MEASURE])
    bad = [s for s in F.LOSS_STAGES if cl[s]['cls'] in ('not readable', 'not scored')]
    if bad:
        raise RuntimeError(f'on the measure {F.MEASURE!r} the stages {bad} are not readable: {cl}')
    return tuple(F.LOSS_STAGES)


def part_population(log=print) -> dict:
    """The arms of the letter read as a population of model flies (the module's docstring), under E177's committed
    lock and rulings and after its score (classes.json): population.csv, population.json, provenance_population.json."""
    from experiments import E139_normalization_ladder as E139
    t0 = time.time()
    lock = M.require_lock()
    rul = M.require_rulings(lock)
    cl = P._read_json(M.out_dir() / 'classes.json')
    if not (cl.get('outcome') or {}).get('arms'):
        raise RuntimeError('classes.json names no arm of the letter: run --part score first (or there is none)')
    tg = targets(cl)
    rows: List[dict] = []
    with P.e136() as F:
        F.require_gate()
        stages, measure = _stages(F), F.MEASURE
        W, T = tuple(F.WIRINGS), tuple(F.T_WIRINGS)
        M.register(F, sorted({M.parse_variant_name(n['name']) for v in tg.values() for n in v.values()}
                             | {M.FAMILY, M.CALYX, M.FITTED}))
        E139.register_variants(F, [M.REFS_HALF[M.CALYX]])
        for pk, arms in tg.items():
            names = list(dict.fromkeys(n for v in arms.values() for n in (v['name'], v['base'], v['family'])))
            for n in names:
                for label, half, wset in READINGS:
                    ws = T if wset == 'T' else W
                    sc = F.score_megamat(n, stages, half, ws)
                    if sc is None:
                        log(f'E177 population {pk}: {n} {label}: a run is missing')
                        continue
                    rows += population_rows(sc, stages, ws, pulse=pk, name=n, reading=label)
                log(f'E177 population {pk}: {n} read')
    df = pd.DataFrame(rows)
    comps = {pk: {a: {ref: [compare(df, v['name'], v[ref], label, pk) for label, _, _ in READINGS]
                      for ref in ('base', 'family')} for a, v in arms.items()} for pk, arms in tg.items()}
    d = M.out_dir()
    df.to_csv(d / 'population.csv', index=False)
    out = dict(lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'], stages=list(stages), measure=measure,
               readings=[dict(label=lb, half=h or 'all', wirings=w) for lb, h, w in READINGS], targets=tg,
               comparisons=comps, file='population.csv',
               text=("the arms of the letter read as a population of model flies: each wiring's megamat stage error, "
                     "their mean ('mean') and the error of the wirings' mean views ('common'); a description, in no "
                     "class; the flies' sampling (E143's resamples) is not read, for want of a ruling"))
    P._write_json(d / 'population.json', out)
    P._write_json(d / 'provenance_population.json', dict(
        part='population', script=SCRIPT, lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'],
        seconds=round(time.time() - t0, 1), host=P._host(), time=P._now(), **P._commits()))
    log(f'E177 population: {len(df)} rows ({time.time() - t0:.0f} s)')
    return out


def main(argv: Optional[Sequence[str]] = None) -> None:
    argparse.ArgumentParser(description=__doc__.split('\n\n')[0]).parse_args(argv)
    part_population()


if __name__ == '__main__':
    main()
