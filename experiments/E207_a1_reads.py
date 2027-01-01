#!/usr/bin/env python3
"""Step 2 of E207's amendment a1: the mushroom-body reads of the weighting that a1 keeps (experiments/E207_a1_orn_ln_weights.py,
whose lock, experiments/E207_a1_lock.json, sends "a kept Wa or Wb" to "E207's step 2 as locked (6 reads)").

The reads, the score and the outcome's letters are E207's own functions (`E207.run_read`, `score_reads`, `outcome_letter`),
run for the block with a1's folders and a1's table (`as_a1`); E207's module and both locks are as they were. So, as E207's
lock has it: megamat on the wirings real and M1 with three arms each, the base (the fitted model, nothing imposed), the kept
rung and its permuted table; the rung's PN rates on the 28 shared glomeruli, each odor from the fold fit that left it out,
times that fit's scale factor, clipped to what the stage's PNs reach, given by route 1 (`pn_rates`); both response rates
held again; the gate against the held-out half. A rung kept at the family's normalization is read on the fitted model's
calyx all the same: its 28 glomeruli then change their normalization too, and the score names it ('crosses_normalizations').

The permuted arm (PERMUTED_RULE, ruled before any read). E207's lock moves a rung's terms together by one permutation of the
28 per wiring. a1's weights sit on 36 glomeruli, so each of the 28 takes another's gain and that one's weight together,
and the 8 without a gain keep their own weights; the records name them and the share of the pool's weight that stays.

In results/E207_antennal_lobe_sensitivity/a1/: runs_<host>_<lane>.csv, provenance_reads_<host>_<lane>.json,
identity_reads_<host>_<lane>.json, claims/<tag>/, score2.json, variants.csv. The runs are in
outputs/E207_antennal_lobe_sensitivity/a1_reads/ and the model-output archive's folder of that name. Step 3 (the held-out
panels) is not coded: a candidate stops at 'waits for step 3'.

Usage (from the repository root, with -m; both locks committed and this checkout's read path clean):
    export OMP_NUM_THREADS=17 OMP_THREAD_LIMIT=17 OPENBLAS_NUM_THREADS=17     # one olfsysm build a read, ~22 GB
    PY="nice -n 10 ./venv/bin/python -u -m experiments.E207_a1_reads"
    $PY --part list                        # the reads, done, claimed and open
    $PY --part read --lane hal-1           # by claims: another lane, or this one again, takes what is left
    $PY --part score2
    $PY --part variants                    # variants.csv, for archive_tools/archive_model_outputs.py
"""
from __future__ import annotations

import argparse
import contextlib
import json
import time
from pathlib import Path
from typing import Dict, Iterator, List, Mapping, Optional, Sequence, Tuple

import pandas as pd

from experiments import E135_antennal_lobe_dendrites as AL
from experiments import E207_a1_orn_ln_weights as A1
from experiments import E207_antennal_lobe_sensitivity as E207

LABEL = 'E207 a1'
SCRIPT = 'experiments/E207_a1_reads.py'
READS = 'a1_reads'

PERMUTED_RULE: Dict[str, str] = {
    'rule': "one permutation of the 28 shared glomeruli per wiring (E207's `permuted_names`, at E135's seed for the wiring): "
            "each takes another's gain and that one's weight in the LN pool together; the glomeruli with a weight and no gain "
            'keep their own weights',
    'reason': "E207's lock has \"gains and sensitivities move together, one permutation per wiring\"; neither lock says how "
              "weights on 36 glomeruli move. Ruled by hal's queue session before any read, 2026-12-31",
}


def read_dirs() -> List[Path]:
    """Where a1's reads are written and read: outputs/<experiment>/a1_reads/, then the archive's folder."""
    if 'local' in E207.DIRS:
        return [E207.local_dir(READS)]
    from kcq import stage_readings as R
    return R._archive_dirs(E207.EXPERIMENT, READS)


@contextlib.contextmanager
def as_a1() -> Iterator[None]:
    """For the block, E207's read path works for a1: its records go to a1/, its runs to `read_dirs`, under this script's
    name, and an arm's table is `read_table`'s. Its module is put back after. Inside the block E207's `out_dir` is a1/
    itself, so a1's own folder functions (`A1.a1_dir`) are called before it."""
    new = dict(LABEL=LABEL, SCRIPT=SCRIPT, read_table=read_table, read_dirs=read_dirs)
    old, old_dirs = {k: getattr(E207, k) for k in new}, dict(E207.DIRS)
    E207.DIRS['results'] = A1.a1_dir()
    try:
        for k, v in new.items():
            setattr(E207, k, v)
        yield
    finally:
        for k, v in old.items():
            setattr(E207, k, v)
        E207.DIRS.clear()
        E207.DIRS.update(old_dirs)


# ---------------------------------------------------------------------------
# the table a read imposes

def permuted_fit(f: Mapping, names: Mapping[str, str]) -> dict:
    """A fit's record with its glomerulus labels mapped as E207's `SensTerms.relabeled` maps them (names[g] takes g's),
    gains and weights together; a weight on a glomerulus that `names` does not hold stays."""
    w = f['weights']
    return dict(f, gains={names[g]: x for g, x in f['gains'].items()},
                weights={**w, **{names[g]: w.get(g, 1.0) for g in names}})


def permuted_record(names: Mapping[str, str], fits: Mapping[str, Mapping], glomeruli: Sequence[str]) -> dict:
    """What the permuted arm leaves in place on a wiring: PERMUTED_RULE, the glomeruli with a weight and no gain, those the
    permutation maps to themselves, and by fit the share of the pool's total weight on both, over the weighted glomeruli and
    over every one of the stage's (`glomeruli`; the ones without a weight of their own are at 1, and stay too)."""
    weighted = list(fits['all']['weights'])

    def share(w, among):
        x = {g: float(w.get(g, 1.0)) for g in among}
        return sum(v for g, v in x.items() if names.get(g, g) == g) / sum(x.values())
    return dict(**PERMUTED_RULE, names=dict(names), keep_their_weights=[g for g in weighted if g not in names],
                mapped_to_themselves=[g for g in names if names[g] == g], n_weighted=len(weighted), n_pool=len(glomeruli),
                share_of_weight_in_place={k: dict(of_the_weighted=share(f['weights'], weighted),
                                                  of_the_pool=share(f['weights'], glomeruli)) for k, f in fits.items()})


def rung_table(stage, fits: Mapping[str, Mapping], norm: str, glomeruli: Sequence[str]) -> pd.DataFrame:
    """The kept rung's PN rates on megamat's input for a read, E207's `rung_table` for a1's fits: each odor from the fold
    fit that left it out (`A1.run_terms`, 'preset' reading), times that fit's scale factor, on the shared `glomeruli`."""
    fold = {o: k for k, f in fits.items() if k != 'all' for o in f['held_out']}
    runs = {k: A1.run_terms(stage, norm, fits[k], 'preset') * float(fits[k]['scale']) for k in set(fold.values())}
    return pd.DataFrame({o: runs[fold[o]].loc[list(glomeruli), o] for o in stage.odors})


def read_table(stage, choice: Mapping, fits: Mapping[str, Mapping], row: Mapping, glomeruli: Sequence[str]
               ) -> Tuple[pd.DataFrame, dict]:
    """A read's table and its record, as E207's `read_table`: `rung_table` on the shared glomeruli, every other one at the
    stage's own rates (not set), clipped to the stage's reach. The record holds every fold's terms as applied, absolute
    values included, and for the permuted arm `permuted_record`."""
    if row['panel'] != E207.PANEL:
        raise ValueError(f"{row['panel']}: a1 reads megamat alone (step 3 is not coded)")
    gl, norm = list(glomeruli), choice['norm']
    names = E207.permuted_names(row['wiring'], gl) if str(row['arm']).endswith(E207.PERM_SUFFIX) else None
    used = dict(fits) if names is None else {k: permuted_fit(f, names) for k, f in fits.items()}
    tab = stage.run(reading='preset')
    tab.loc[gl] = rung_table(stage, used, norm, gl)
    tab, clip = AL.clip_table(tab, stage.rate_bounds(), gl, None, AL.CLIP_POLICY)
    terms = {k: dict(held_out=f['held_out'], **E207.NORMS[norm], ln_inhsc=float(stage.sp.ln_inhsc) * float(f['factor']),
                     factor=f['factor'], a=f.get('a'), lam=f.get('lam'), scale=float(f['scale']), gains=f['gains'],
                     weights=f['weights']) for k, f in used.items() if k != 'all'}
    rec = dict(arm=row['arm'], norm=norm, rung=choice['rung'], set_glomeruli=gl, set_odors=list(tab.columns),
               permuted=names, clip=clip, scale={k: float(f['scale']) for k, f in fits.items()}, terms=terms)
    if names is not None:
        rec['permuted_rule'] = permuted_record(names, fits, stage.glomeruli)
    return tab, rec


# ---------------------------------------------------------------------------
# the records a read rests on

def require_ready(part: str) -> Tuple[dict, dict]:
    """`A1.require_ready`, this script without uncommitted changes too: (a1's lock, E207's)."""
    lock, e = A1.require_ready(part)
    dirty = E207.dirty_files((SCRIPT,))
    if dirty:
        raise PermissionError(f'the checkout has uncommitted changes to the read path; commit them first:\n{dirty}')
    return lock, e


def kept_score(lock: Mapping) -> Optional[dict]:
    """a1's score where it was made under this lock and keeps a weighting; None otherwise."""
    s = E207._read_json(A1.a1_dir() / 'score.json')
    if s is None or s.get('lock_sha256') != lock['sha256'] or not s.get('step2_choice'):
        return None
    if s['outcome']['letter'] != 'step 2' or s['step2_choice']['rung'] not in A1.DEALT:
        raise RuntimeError(f"a1's score names {s['step2_choice']} at outcome {s['outcome']}: not a kept weighting")
    return s


def kept_fits(choice: Mapping, lock: Mapping) -> Dict[str, dict]:
    """The kept rung's fits to all seven PN flies, fold by fold and over all 17 odors, made under this lock."""
    p = E207.Piece(choice['norm'], choice['rung'], 'all')
    if not A1.piece_done(p, lock):
        raise FileNotFoundError(f'{A1.piece_path(p)} is not there')
    return E207._read_json(A1.piece_path(p))['fits']


def read_lock(lock: Mapping, e: Mapping) -> dict:
    """The lock E207's functions are given: E207's (its glomeruli, spreads and settings), with a1's sha256 as the one that
    the runs carry. Its core hash, which they carry beside, is E207's."""
    return dict(e, sha256=lock['sha256'])


# ---------------------------------------------------------------------------
# the parts

def part_read(lane: str, tags: Optional[Sequence[str]] = None, reclaim: bool = False) -> int:
    """A lane of step 2: E207's six reads for the kept rung, those no lane has done or claimed, one at a time (E207's
    `part_read`). Returns how many it ran."""
    from experiments import E134_population_baseline as E134R
    from experiments import E142_imposed_calyx_runs as E142
    lock, e = require_ready('read')
    AL.require_e134_gate()
    E134R.check_wirings()
    s = kept_score(lock)
    if s is None:
        print(f'{LABEL}: no read is allowed (no weighting is kept under this lock, or no score yet)', flush=True)
        return 0
    choice = s['step2_choice']
    rows = [r for r in E207.step2_rows(choice) if not tags or r['tag'] in set(tags)]
    point = E142.a1_point()
    if point['pn_kws'] != E207.NORMS['fitted']:
        raise RuntimeError(f"the fitted model's normalization is {point['pn_kws']}, not the lock's")
    fits, n = kept_fits(choice, lock), 0
    with as_a1():
        for row in rows:
            if row['tag'] not in set(E207.runs_table()['tag'].astype(str)):
                n += E207.run_read(row, lane, read_lock(lock, e), choice, fits, point, reclaim) is not None
    print(f'{LABEL} lane {lane}: {n} reads run of {len(rows)} allowed', flush=True)
    return n


def loader(arm: str, lock: Mapping, e: Mapping):
    """E207's `loader` of an arm's reads; RuntimeError for a run made under another lock."""
    inner = E207.loader(arm, e)

    def load(pt, claw_after: bool = False):
        run = inner(pt, claw_after)
        if run is not None and run.info.get('lock_sha256') != lock['sha256']:
            raise RuntimeError(f"{run.tag} was read under another lock ({run.info.get('lock_sha256')})")
        return run
    return load


def part_score2() -> dict:
    """Step 2's score and a1's outcome by E207's letters, in score2.json: E207's `score_reads` on the six reads, what the
    permuted arm leaves in place, and what the outcome names. A candidate waits for step 3."""
    from experiments import E139_normalization_ladder as E139
    t0 = time.time()
    lock, e = require_ready('score2')
    s = kept_score(lock)
    if s is None:
        raise RuntimeError('no weighting is kept under this lock, or a1 is not scored: no step 2')
    choice, out = s['step2_choice'], A1.a1_dir()
    fits, arm = kept_fits(choice, lock), E207.arm_name(choice)
    names = {x: f'{LABEL}:{x}' for x in (E207.BASE, arm, arm + E207.PERM_SUFFIX)}
    pool = E207.load_stage(e).glomeruli
    rec: dict = dict(identity_ok=True, any_kept=True, step2_choice=choice)
    with as_a1(), E139.e136() as F, F.paths(out=E207.local_dir('a1_score')):
        runs = E207.runs_table()
        try:
            for x, nm in names.items():
                F.register_variant(nm, loader(x, lock, e))
            rec.update(E207.score_reads(F, names, arm, e))
        finally:
            for nm in names.values():
                F.VARIANT_LOADERS.pop(nm, None)
    rec['outcome'] = E207.outcome_letter(True, True, rec['step2']['candidate'], (rec.get('step3') or {}).get('holds'))
    rec['permuted_arm'] = {w: permuted_record(E207.permuted_names(w, e['glomeruli']), fits, pool)
                           for w in E207.STEP2_WIRINGS}
    rec['to_name'] = dict(
        crosses_normalizations=choice['crosses_normalizations'], kept_rules_differ=s.get('rules_differ'),
        readings_differ=s.get('readings_differ'),
        values_at_bounds={k: f['at_bounds'] for k, f in fits.items() if f.get('at_bounds')},
        rates_clipped=dict(zip(runs['tag'], runs['clip_n_clipped'])) if 'clip_n_clipped' in runs else {})
    run = dict(A1.run_record(lock, e, t0), script=SCRIPT)
    E207._write_json(out / 'score2.json', dict(rec, **run))
    A1._provenance('score2', run)
    held = rec['step2']['held']
    print(pd.DataFrame([dict(arm=a, wiring=w, **{k: v[k] for k in ('stage', *E207.STAGES)})
                        for a, x in held['values'].items() for w, v in x.items()]).round(4).to_string(index=False))
    print(f"(megamat's stage error and each stage's, in one-fly units against the held-out half; lower is better)\n"
          f"{LABEL}: gate {held['gate']}; outcome {rec['outcome']}; to name {rec['to_name']}", flush=True)
    for w, r in rec['permuted_arm'].items():
        x = r['share_of_weight_in_place']['all']
        print(f"permuted arm on {w}: {len(r['keep_their_weights'])} glomeruli keep their weights "
              f"({', '.join(r['keep_their_weights'])}), {', '.join(r['mapped_to_themselves']) or 'none'} mapped to itself; in place "
              f"{x['of_the_weighted']:.3f} of the {r['n_weighted']} glomeruli's weight and {x['of_the_pool']:.3f} of all "
              f"{r['n_pool']}'s (shares, the fit to all 17 odors)", flush=True)
    return rec


def part_list() -> List[dict]:
    """The reads done, claimed and open."""
    lock, _ = A1.require_lock()
    s, out = kept_score(lock), A1.a1_dir()
    with as_a1():
        done = set(E207.runs_table()['tag'].astype(str))
    rows = []
    for r in E207.step2_rows(s and s['step2_choice']):
        c = E207._read_json(out / 'claims' / r['tag'] / 'claim.json')
        rows.append(dict(read=r['tag'], state='done' if r['tag'] in done else 'claimed' if c else 'open',
                         lane=(c or {}).get('lane', ''), since=(c or {}).get('time', '')))
    print(pd.DataFrame(rows).to_string(index=False) if rows else 'no read is allowed: no weighting is kept under this lock')
    print(f"{LABEL}: score2 {'done' if (out / 'score2.json').exists() else 'not made'}", flush=True)
    return rows


def part_variants() -> pd.DataFrame:
    """a1/variants.csv for the model-output archive: E207's row per saved read (both conditions' absolute parameters), and in
    'pn_terms' (JSON) what makes an arm's table again: by fold the odors it gives, its normalization, ln_inhsc, power,
    scale, gains and weights as applied."""
    out = A1.a1_dir()
    with as_a1():
        df = E207.part_variants()
    if not len(df):
        return df
    prov = {}
    for p in sorted(out.glob('provenance_reads_*.json')):
        prov.update(E207._read_json(p)['reads'])
    df['part'] = df['subdir'] = READS
    df['pn_terms'] = [None if a == E207.BASE else json.dumps(prov[t]['table']['terms'], sort_keys=True)
                      for t, a in zip(df['tag'], df['arm'])]
    E207._write_csv(out / 'variants.csv', df)
    return df


PARTS: Tuple[str, ...] = ('list', 'read', 'score2', 'variants')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    ap.add_argument('--lane', default=None, help="'<host>-<n>', for --part read")
    ap.add_argument('--tags', nargs='*', default=None, help='--part read: only these reads')
    ap.add_argument('--reclaim', action='store_true', help="take claims whose lane has died (never a running one's)")
    a = ap.parse_args(argv)
    if a.part == 'read':
        if not a.lane:
            ap.error('--part read needs --lane')
        part_read(a.lane, a.tags, a.reclaim)
    else:
        {'list': part_list, 'score2': part_score2, 'variants': part_variants}[a.part]()


if __name__ == '__main__':
    main()
