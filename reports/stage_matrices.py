#!/usr/bin/env python3
"""The APL16 distance-matrix figures that a page's `!button[...](results/apl_effect/matrices/<name>.png)` opens, for
the models of the stage-target experiments (Tom, 2026-12-07: the same buttons as the APL16 Summary's best-models table,
on every table of the other pages, starting with "Calyx organization effects").

A button's figure is kcq.apl_effect's `draw`: the KC data's row (the control flies, APL output blocked (TNT), their
difference) above the model's (APL on, APL off, their difference, with the APL-effect loss, its mean and ρ on the per-pair
APL effect against the KC data), each the cosine distance across KCs on the 16 APL16 odors, the model's on spike counts as
the APL16 Summary's buttons read them. A name is one of:
- `data`: the KC data alone;
- `<results folder>__<tag>`: a variant of an earlier experiment, from its results/<folder>/model_pair_distances_long.csv
  (kcq.apl_effect's own path);
- `stage__<source>__<arm>[__<wiring>]`: a stage-target model from its saved APL16 runs, the distances the mean over the
  wirings it was read on (E83's `population` of each run's `pair_distances(o, 'raw')`), its response rates the mean over
  them; with `__<wiring>` that one wiring alone. `<source>` is one of SOURCES (each with the arms its loader takes):
  - 'E136': the best family ('family', E90's part-B runs) and E136's arms (A0 to A4), by E136's `load_read` on its
    adopted measure (strength by odor; MEASURE_E136);
  - 'E135': the PN stages put into the family ('imposed', 'R1', 'rung'), E135's step-2 runs;
  - 'E139': E139's settings ('F_inhadd<rung>', whose APL16 runs are E102's part-B points, 'B_inhadd<rung>',
    'K_inhadd<rung>') by its `load_variant_run`, and its step-3 fits ('A0_inhadd<rung>') from its reads;
  - 'E141': the forms of the rise of the inhibition among KCs ('<arm>_inhadd1000'), by its `load_variant_run`;
  - 'E142': step 1's arms ('a1stage_imposed', ...), by E142_imposed_calyx_runs' `load_variant_run`;
  - 'E102': E102's part-B points by step ('inhadd<rung>', 'gain_fixed', 'identity'), by E139's `load_e102_run`;
  - 'E144': '<calyx>_<setting>' (e.g. 'L_A1') on that calyx's wirings (E144's WIRINGS_OF);
  - 'E145': the fits made again ('X', 'F', 'W'), by E145_score's `cell_loader`;
  - 'E149': the picks under strength and sharing ('A1e46', 'Xe21', ...), from step 1's reads, else step 2's;
  - 'E158': a new cell of the grid ('a1000_k5p832_b1', ...), by E158_calyx_grid_reads' `run_location` (a saved cell is
    read from its own experiment);
  - 'E161', 'E162', 'E163' and 'E164': each experiment's `load_variant_run`, which reads only runs under its committed
    lock (E163's arm is '<arm>_<base>', e.g. 'C1_fam'; E162's 'U<coupling>');
  - 'E167': its arms ('<form><draw>-<dose>' on the hemibrain, e.g. 'DA0-D5.8'; '<calyx>-<form>-<dose>' on a male
    calyx, e.g. 'R-KD-D5.8') on their calyx's four wirings (its `wirings_of`), from its reads under its committed lock;
  - 'E170': the fit of the calyx's gains in combination ('start', the fit's start, and 'twin', the twin's point), by its
    `load_point_run` on E136's eight wirings, which reads only runs under its committed lock.
  - 'E171': the oracle's variants ('<arm>_x<dose>', e.g. 'F-N_x4'), by E171_score's `load_variant_run` on E136's eight
    wirings, which reads only runs under its committed lock.
  - 'E174': the PN gain ladder's variants ('<calyx>_a<term>_g<gain>', e.g. 'BK_a1000_g1'), by its `load_variant_run`
    on E136's eight wirings (the cell at ×1 through E158's read on record).
  - 'E175': the arms at the flies' pulses ('family', 'calyx1000', 'fitted' and the six adapted arms, e.g.
    'family-ceil3'), the APL16 input at its 2 s pulse, by its `load_variant_run` on E136's eight wirings.
  - 'E176': threshold accommodation's arms at the flies' pulses ('<base>-a<tau in ms><h|t>', e.g. 'calyx1000-a500t',
    and 'calyx1000-kk0-a500t'), the APL16 input at its 2 s pulse, by its `load_variant_run`: step 1's arms on T's four
    wirings, step 2's two on E136's eight.
  - 'E177': the depletion's arms with APL16 reads of their own ('fitted-dep0.01', 'fitted-dep0.03' and the slowed
    'calyx1000-dep0.0x-r3' at the APL16 input's 2 s pulse; 'calyx1000-dep0.0x-p05' and 'calyx1000-p05' at 0.5 s), by
    its `load_variant_run` on E136's eight wirings; the calyx at 1000 with a depletion at 2 s is E175's
    ('calyx1000-dep0.01', 'calyx1000-dep0.03').
  - 'E178': the additive term's cells read on the APL16 input, part P's as its score named them ('BK-a3141-g1',
    'BK-a3141-g0p36'), at the APL16 input's 2 s pulse, by its `load_variant_run` on E136's eight wirings.
  - 'E180': the slowed APL's arms at the flies' pulses ('family-taum1', 'family-taum3', 'fitted-taum1',
    'fitted-taum3'), the APL16 input at its 2 s pulse, by its `load_variant_run`, on T's four wirings; their bases are
    E175's 'family' and 'fitted'.
  - 'E181': the bound and the depletion's arms with APL16 reads: step 1's ten at the APL16 input's 2 s pulse (the
    fitted model's six and the cell at 3141's four, e.g. 'fitted-dep0.01-ceil3', 'BK-a3141-g1-dep0.03'), and at 0.5 s
    the arms that its score names for step 3p under its committed lock ('fitted-dep0.01-ceil3-p05'), by its
    `load_variant_run`: step 2's five and the arm at 0.5 s on E136's eight wirings, the other five on T's four.
  - 'E183': the screen's two arms of amendment a2 ('F-E-aplkc-x2' and 'F-E-aplbouton-x2', E14's eight at ×2 at
    APL→KC and at APL→bouton: its committed lock's `panel_reads.a2.arms`), read on the APL16 input, by its
    `load_variant_run` (only runs made with the lock's profiles and arm), on T's four wirings.
  - 'E184': the fit's point of record ('sparse', the sparse solution at ×1: score_F_aplbouton.json's
    `point_of_record`), its APL16 reads of the record stage (read_list.csv's stage 'record_panel', e.g.
    'F-E184p-aplbouton-sparse-x1_apl16_P3'), by its `load_run`, on E136's eight wirings.
  - 'E186': the plasticity rule's arms with APL16 reads, by their names in its lock ('G-B', 'V-B', the second start
    'Vf-B' and the control 'X1' on E136's eight wirings; 'V-A', 'Vf-A', the forms 'N1-A' to 'N2-B' and the controls
    'C100' and 'C10' on T's four), by its `load_variant_run`, which reads only runs under its committed lock and gives
    None for a wiring with no saved read (S's four, for the arms read on T alone).
  - 'E188': the one arm of the permuted control drawn again with an APL16 read ('F-C-aplkc-d2', the screen's C at
    APL→KC at dose 2, which E188's step 2 read on the APL16 input), by its `load_variant_run`, on E136's eight wirings;
    its other arms and its draws have no APL16 read and give None.
  - 'E191': the six arms of the nonlinear maps from APL's activity to its inhibition that were read on the APL16
    input under one APL (its `A_ARMS`: 'P2-cb', 'P4-c', 'P4-cb', 'H-c', 'S-b', 'S-cb'), by its `load_run` on the
    read tag of the context 'F', on T's four wirings; its megamat arms have no APL16 read.
  - 'E192': the fitted per-glomerulus gains read on the held-out panels, by its `p_name`: its four pairs of a point and
    a base ('F-J', 'F-B', 'A1-J', 'A1-B': E190's joint point J and its APL→bouton point B, at the unrefitted family and
    at the fitted model) on E136's eight wirings, and J's and B's label draws at the family ('F-Jd1', 'F-Jd2', 'F-Bd1',
    'F-Bd2') on T's four, by its `load_run` on its read tag ('<base>-<E190 label>_apl16_<wiring>'); part D's arms are
    megamat alone and have no APL16 read.
  - 'E193': the per-glomerulus gains fitted on megamat, validation2 and the APL16 panel at once, by its write-up's
    names ('<context>-<label>': its `writeup_names` of its score.json, without part G's arms): the three fits'
    points of record and ridge points at the unrefitted family ('F-E193f-Pb-s1-free-x2', ...) and the two points
    read at the fitted model ('A1-E193f-Pbk-s2-free-x0p5', 'A1-E193f-Pb-s1-free-x2'), on E136's eight wirings, by
    its `load_run` on its read tag ('<context>-<label>_apl16_<wiring>'); its fits to odor-permuted flies, its map
    reads and its folds are no models of a page, and part G's arms are megamat alone: all are refused.
  - 'E195': APL driven by the KCs' spikes under the stage target, by its read sets' names ('<base>-<arm>': its
    `name_of`): the three drives at the fitted model and at the unrefitted family ('A1-S', 'A1-Sb', 'A1-C',
    'F-S', 'F-Sb', 'F-C'), by its `load_run` on its read tag ('<base>-<arm>_apl16_<wiring>'). The screen read
    the hemibrain's wiring and M1 alone (Tom, 2026-12-20 10:11), so five of the six figures are the mean over
    two wirings; 'A1-Sb', the final candidate, was read on all eight. Part I's identity reads ('A1-base',
    'F-base') are the bases' own runs and are refused: the bases are E136's 'A1' and 'family'.
  - 'E198': megamat's bar at the flies' pulses, with the held-out panels of the fall there that had none: its one
    arm, E181's accommodation at 3141 ('BK-a3141-g1-a500t'), on the APL16 input at its 2 s pulse, by its
    `load_arm_run` on E136's eight wirings (part P's reads on S, E181's step-1 reads on T). Part B's model flies
    are megamat reads with no APL16 read, and are refused.
The figures go to <shared>/results/apl_effect/matrices/<name>.png, where the page builder embeds them.

A stage-target figure is drawn once and kept (STAGE_INDEX records its label and the wirings read; saved runs do not
change, and its title is the label of the first page that drew it); `--redraw` (make_figures' `redraw`) draws them all
again, with the labels of the templates given.

Usage: ./venv/bin/python -m reports.stage_matrices [--redraw] reports/calyx_organization_template.md [more templates]
"""
from __future__ import annotations

import argparse
import functools
import json
import re
import sys
from pathlib import Path
from types import SimpleNamespace
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import apl_effect as A
from kcq import harness as H

STAGE_PREFIX = 'stage__'
APL16 = 'apl16'
# E136's measure in force, under which its arms' reads are saved (E136's measure_<name>/ folders)
MEASURE_E136 = 'strength'
# the stage-target figures drawn so far: name -> label, wirings read, when (make_figures keeps them)
STAGE_INDEX = A.OUT / 'matrices' / 'stage_figures.json'


def _e136_loader(arm: str, wiring: str):
    from experiments import E136_stage_population_fit as F
    old = F.MEASURE
    F.set_measure(MEASURE_E136)
    try:
        return F.load_read(F.ReadPoint(arm, APL16, wiring, None))
    finally:
        F.set_measure(old)


def _variant_loader(module: str, prefix: str = '') -> Callable[[str, str], object]:
    """A loader through `module`'s `load_variant_run` (a point with .arm, .panel, .wiring), the arm `prefix` + arm."""
    def load(arm: str, wiring: str):
        import importlib
        m = importlib.import_module(f'experiments.{module}')
        return m.load_variant_run(SimpleNamespace(arm=prefix + arm, panel=APL16, wiring=wiring))
    return load


def _step3(tag: str, dirs):
    from kcq import stage_readings as R
    try:
        return R.load_step3_run(tag, dirs=dirs)
    except FileNotFoundError:
        return None


def _e135_loader(arm: str, wiring: str):
    from experiments import E135_antennal_lobe_dendrites as E
    return _step3(f'{APL16}_{arm}_{wiring}', E.step2_dirs())


def _e139_loader(arm: str, wiring: str):
    from experiments import E139_normalization_ladder as E
    if E.fit_rung(arm) is not None:
        return _step3(f'{arm}_{APL16}_{wiring}', E.read_dirs())
    return E.load_variant_run(SimpleNamespace(arm=arm, panel=APL16, wiring=wiring))


def _e102_loader(arm: str, wiring: str):
    from experiments import E102_antennal_lobe_normalization as E102
    from experiments import E139_normalization_ladder as E
    if arm == E102.STEP_IDENTITY:
        rung = None
    elif arm == 'gain_fixed':
        rung = E102.FIXED_GAIN_INHADD
    elif arm.startswith('inhadd'):
        rung = float(arm[len('inhadd'):])
    else:
        raise ValueError(f'{arm!r}: not a step of E102 part B')
    return E.load_e102_run(rung, wiring)


def _e144_loader(arm: str, wiring: str):
    from experiments import E144_a1_malecns_calyces as E
    calyx, _, setting = arm.partition('_')
    return _step3(E.point_tag(E.Point(calyx, setting, wiring, APL16)), E.read_dirs())


_E145_LOADERS: Dict[str, Callable] = {}


def _e145_loader(arm: str, wiring: str):
    from experiments import E145_score as E
    if arm not in _E145_LOADERS:
        _E145_LOADERS[arm] = E.cell_loader(arm)
    return _E145_LOADERS[arm](SimpleNamespace(arm=arm, panel=APL16, wiring=wiring))


def _e149_loader(arm: str, wiring: str):
    from experiments import E149_two_view_picks as E
    for step in (1, 2):
        rel = Path(f'step{step}') / arm / APL16 / wiring
        dirs = [d for d in (H.HERE / 'outputs' / E.EXPERIMENT / rel, E.archive_dir() / rel) if d.is_dir()]
        if dirs:
            run = _step3(E.point_tag(arm, APL16, wiring), dirs)
            if run is not None:
                return run
    return None


def _e158_loader(arm: str, wiring: str):
    from experiments import E158_calyx_grid_reads as G
    from experiments import E158_calyx_released_panels as M
    cells = {c.name: c for c in M.CELLS}
    if arm not in cells:
        raise ValueError(f'{arm!r}: not a cell of E158\'s grid')
    loc = G.run_location(cells[arm], APL16, wiring)
    return None if loc is None else _step3(*loc)


def _e167_loader(arm: str, wiring: str):
    """An E167 arm's read on a wiring (its read folders), None if absent or read under another lock than the committed
    one (as E164's `load_variant_run`)."""
    from experiments import E167_calyx_neighbourhood_kckc as E
    from kcq import stage_readings as R
    try:
        run = R.load_step3_run(E.point_tag(E.Point(arm, APL16, wiring)), dirs=E.read_dirs())
    except FileNotFoundError:
        return None
    return run if (run.info or {}).get('lock_sha256') == E.require_lock()['sha256'] else None


# E170's arms with an APL16 read (its constrained fit has no point, and its control is a yardstick)
E170_ARMS = ('start', 'twin')


def _e170_loader(arm: str, wiring: str):
    from experiments import E170_calyx_gains_fit as E
    if arm not in E170_ARMS:
        raise ValueError(f'{arm!r}: not one of E170\'s arms with APL16 reads {E170_ARMS}')
    return E.load_point_run(SimpleNamespace(arm='E170:' + arm, panel=APL16, wiring=wiring))


def _e175_loader(arm: str, wiring: str):
    """An E175 arm's APL16 read at the flies' pulse on a wiring, by its `load_variant_run` with the arm as its
    registered variant name in the view of record ('E175:<arm>@record'); None if absent."""
    from experiments import E175_flies_pulse_stages as E
    if arm not in E.ARM_BY_NAME:
        raise ValueError(f'{arm!r}: not one of E175\'s arms {tuple(E.ARM_BY_NAME)}')
    return E.load_variant_run(SimpleNamespace(arm=E.variant_name(arm), panel=APL16, wiring=wiring))


@functools.lru_cache(maxsize=1)
def _e176_arms() -> Tuple[str, ...]:
    """E176's arms with APL16 reads: step 1's twelve (each named point of its committed lock's ladder at each base),
    then step 2's at the flies' pulses (KC-KC at x1 and at zero, at the point its classes.json names). Step 2's megamat
    twins at 0.5 s have no APL16 read and are not among them."""
    from experiments import E176_threshold_accommodation as E
    lock = json.loads(E.LOCK_COPY.read_text())
    names = [s.name for s in E.step1_specs(lock)]
    point = E.step2_point(lock)
    if point is not None:
        names += [s.name for s in E.step2_specs(point) if s.pulse is None and s.name not in names]
    return tuple(names)


def _e176_loader(arm: str, wiring: str):
    """An E176 arm's APL16 read at the flies' pulse on a wiring, by its `load_variant_run` with the arm as its
    registered variant name in the view of record ('E176:<arm>@record'); None if absent."""
    from experiments import E176_threshold_accommodation as E
    arms = _e176_arms()
    if arm not in arms:
        raise ValueError(f'{arm!r}: not one of E176\'s arms of step 1 or step 2 {arms}')
    return E.load_variant_run(SimpleNamespace(arm=E.variant_name(arm), panel=APL16, wiring=wiring))


@functools.lru_cache(maxsize=1)
def _e177_arms() -> Tuple[str, ...]:
    """E177's arms with APL16 reads of their own: those of parts A, B and C whose groups' panels hold the APL16 input
    (PART_GROUPS), named by `make_spec`. The calyx at 1000 with a depletion at the flies' pulses is E175's arm on the
    APL16 input (E175's source), and the fitted model's arms at 0.5 s were read on megamat alone."""
    from experiments import E177_bouton_depletion_pulses as E
    names = [E.make_spec(base, steady, slowed, pulse).name
             for part in ('A', 'B', 'C') for base, steady, slowed, pulse, panels in E.PART_GROUPS[part]
             if APL16 in panels]
    return tuple(dict.fromkeys(names))


def _e177_loader(arm: str, wiring: str):
    """An E177 arm's own APL16 read on a wiring (`_e177_arms`), by its `load_variant_run` with the arm as its
    registered variant name in the view of record ('E177:<arm>@record'); None if absent."""
    from experiments import E177_bouton_depletion_pulses as E
    arms = _e177_arms()
    if arm not in arms:
        raise ValueError(f'{arm!r}: not one of E177\'s arms with APL16 reads of their own {arms}')
    return E.load_variant_run(SimpleNamespace(arm=E.variant_name(arm), panel=APL16, wiring=wiring))


@functools.lru_cache(maxsize=1)
def _e178_arms() -> Tuple[str, ...]:
    """E178's arms with APL16 reads: part P's cells as its score named them (`part_p_cells`, from its classes.json),
    by their arm names ('BK-a3141-g1'); the other cells were read on megamat alone, and () before the score."""
    from experiments import E178_additive_term_pulses as E
    return tuple(E.arm_name(c) for c in E.part_p_cells())


def _e178_loader(arm: str, wiring: str):
    """An E178 arm's APL16 read at the flies' pulse on a wiring (`_e178_arms`), by its `load_variant_run` with the arm
    as its registered variant name in the view of record ('E178:<arm>@record'); None if absent."""
    from experiments import E178_additive_term_pulses as E
    arms = _e178_arms()
    if arm not in arms:
        raise ValueError(f'{arm!r}: not one of E178\'s cells read on the APL16 input (part P) {arms}')
    return E.load_variant_run(SimpleNamespace(arm=E.variant_name(arm), panel=APL16, wiring=wiring))


@functools.lru_cache(maxsize=1)
def _e180_arms() -> Tuple[str, ...]:
    """E180's slowed arms (`step1_specs`: APL's time constant at each value at each base), each read on the APL16 input
    at its 2 s pulse on T's four wirings; its bases are E175's arms (E175's source)."""
    from experiments import E180_building_inhibition as E
    return tuple(s.name for s in E.step1_specs())


def _e180_loader(arm: str, wiring: str):
    """An E180 arm's APL16 read at the flies' pulse on a wiring (`_e180_arms`), by its `load_variant_run` with the arm
    as its registered variant name in the view of record ('E180:<arm>@record'); None if absent (S's four wirings)."""
    from experiments import E180_building_inhibition as E
    arms = _e180_arms()
    if arm not in arms:
        raise ValueError(f'{arm!r}: not one of E180\'s slowed arms {arms}')
    return E.load_variant_run(SimpleNamespace(arm=E.variant_name(arm), panel=APL16, wiring=wiring))


@functools.lru_cache(maxsize=1)
def _e181_arms() -> Tuple[str, ...]:
    """E181's arms with APL16 reads: step 1's ten (ARM_NAMES, at the APL16 input's 2 s pulse), then the 0.5 s twins of
    the arms that its score names for step 3p (`gate_of`: classes.json's 'step3p', only from a score under its committed
    lock; none before). The arms of step 3, at 0.5 s on megamat alone, are not among them."""
    from experiments import E181_bound_and_depletion_terms as E
    lock = json.loads(E.LOCK_COPY.read_text())
    half = [E.parse_spec(a).half().name for a in E.gate_of('step3p', lock)]
    return tuple(dict.fromkeys([*E.ARM_NAMES, *half]))


def _e181_loader(arm: str, wiring: str):
    """An E181 arm's APL16 read on a wiring (`_e181_arms`), by its `load_variant_run` with the arm as its registered
    variant name in the view of record ('E181:<arm>@record'); None if absent (S's four wirings of the arms that step 2
    did not name)."""
    from experiments import E181_bound_and_depletion_terms as E
    arms = _e181_arms()
    if arm not in arms:
        raise ValueError(f'{arm!r}: not one of E181\'s arms with APL16 reads {arms}')
    return E.load_variant_run(SimpleNamespace(arm=E.variant_name(arm), panel=APL16, wiring=wiring))


@functools.lru_cache(maxsize=1)
def _e183_arms() -> Tuple[str, ...]:
    """E183's arms with APL16 reads: amendment a2's two (its committed lock's `panel_reads.a2.arms`), read on T's four
    wirings; the screen's other arms were read on megamat alone."""
    from experiments import E183_glomerulus_apl_screen as E
    lock = json.loads(E.LOCK_COPY.read_text())
    return tuple(lock['panel_reads'][E.A2]['arms'])


def _e183_loader(arm: str, wiring: str):
    """An E183 arm's APL16 read on a wiring (`_e183_arms`), by its `load_variant_run`, which reads only runs made with
    the lock's profiles and arm; None if absent (S's four wirings)."""
    from experiments import E183_glomerulus_apl_screen as E
    arms = _e183_arms()
    if arm not in arms:
        raise ValueError(f'{arm!r}: not one of E183\'s arms read on the APL16 input (amendment a2) {arms}')
    return E.load_variant_run(SimpleNamespace(arm=arm, panel=APL16, wiring=wiring))


# the site of E184's one round (its score_F_aplbouton.json)
E184_SITE = 'aplbouton'


@functools.lru_cache(maxsize=1)
def _e184_record() -> Tuple[str, Dict[str, str]]:
    """E184's point of record (score_<base>_<site>.json's `point_of_record`) and its APL16 reads' tags by wiring
    (read_list.csv's rows of stage 'record_panel' on the APL16 panel for that solution)."""
    from experiments import E184_glomerulus_apl_fit as E
    score = json.loads((E.out_dir() / f'score_{E.BASE}_{E184_SITE}.json').read_text())
    point = str(score['point_of_record'])
    rl = E.read_list()
    x = rl[(rl['site'].astype(str) == E184_SITE) & (rl['stage'].astype(str) == 'record_panel')
           & (rl['panel'].astype(str) == APL16) & (rl['solution'].astype(str) == point)]
    return point, dict(zip(x['wiring'].astype(str), x['tag'].astype(str)))


def _e184_loader(arm: str, wiring: str):
    """E184's point of record's APL16 read on a wiring (`_e184_record`), by its `load_run`; None if absent."""
    from experiments import E184_glomerulus_apl_fit as E
    point, tags = _e184_record()
    if arm != point:
        raise ValueError(f'{arm!r}: not E184\'s point of record ({point!r}), the one solution read on the APL16 input')
    return E.load_run(tags[wiring]) if wiring in tags else None


def _e191_loader(arm: str, wiring: str):
    """An E191 arm's APL16 read on a wiring (its `A_ARMS`, wave A's six under one APL), by its `load_run` on the read
    tag of the context 'F'; None where no read is saved (S's four wirings)."""
    from experiments import E191_apl_output_maps as E
    if arm not in E.A_ARMS:
        raise ValueError(f'{arm!r}: not one of E191\'s arms read on the APL16 input (wave A) {E.A_ARMS}')
    return E.load_run(E.read_tag('F', arm, APL16, wiring))


def _e192_loader(arm: str, wiring: str):
    """An E192 arm's APL16 read on a wiring, the arm by its `p_name` ('<base>-<key>'): the four pairs of a point and a
    base ('F-J', 'F-B', 'A1-J', 'A1-B') and, at the family alone, the label draws ('F-Jd1', 'F-Jd2', 'F-Bd1',
    'F-Bd2'), by its `load_run` on its read tag; None where no read is saved (S's four wirings, for the draws)."""
    from experiments import E192_fitted_gains_panels as E
    pairs = [E.p_name(b, k) for b in E.P_BASES for k in E.POINTS]
    draws = [E.p_name(E.FAMILY, k) for k in E.DRAWS]
    if arm not in pairs + draws:
        raise ValueError(f'{arm!r}: not one of E192\'s pairs {pairs} nor its label draws at the family {draws}')
    base, _, key = arm.partition('-')
    return E.load_run(E.read_tag(base, E.LABELS[key], APL16, wiring))


def _e193_score() -> dict:
    """E193's score of record (its score.json)."""
    from experiments import E193_pooled_glomerulus_gains as E
    return json.loads((E.out_dir() / E.SCORE_FILE).read_text())


def _e193_names() -> Dict[str, Tuple[str, str]]:
    """E193's names with APL16 reads, name -> (context, label): its write-up's names (`writeup_names` of its
    score.json) but part G's arms, which are megamat alone."""
    from experiments import E193_pooled_glomerulus_gains as E
    return {n: v for n, v in E.writeup_names(_e193_score()).items() if v[0] != E.G_CONTEXT}


def _e193_loader(arm: str, wiring: str):
    """An E193 arm's APL16 read on a wiring, the arm by its write-up's name ('<context>-<label>': the three fits'
    points of record and ridge points at the family, 'F-E193f-Pb-s1-free-x2', ..., and the two points read at the
    fitted model, 'A1-E193f-Pbk-s2-free-x0p5', 'A1-E193f-Pb-s1-free-x2'), by its `load_run` on its read tag; None where
    no read is saved."""
    from experiments import E193_pooled_glomerulus_gains as E
    names = _e193_names()
    if arm not in names:
        raise ValueError(f'{arm!r}: not one of E193\'s points read on the APL16 input {sorted(names)}')
    context, label = names[arm]
    return E.load_run(E.read_tag(context, label, APL16, wiring))


def _e195_loader(arm: str, wiring: str):
    """An E195 arm's APL16 read on a wiring, the arm by its read set's name ('<base>-<arm>', its `name_of`: 'A1-S',
    'A1-Sb', 'A1-C', 'F-S', 'F-Sb', 'F-C'), by its `load_run` on its read tag; None where no read is saved (every
    wiring but the hemibrain's and M1, for every arm but 'A1-Sb'). Part I's identity reads ('A1-base', 'F-base') are
    refused: the bases' figures are E136's 'A1' and 'family'."""
    from experiments import E195_apl_drive_stages as E
    names = {E.name_of(b, a): (b, a) for b in E.BASES for a in E.ARMS}
    if arm not in names:
        raise ValueError(f'{arm!r}: not one of E195\'s read sets {sorted(names)}')
    base, a = names[arm]
    return E.load_run(E.read_tag(base, a, APL16, wiring))


def _e198_loader(arm: str, wiring: str):
    """E198's one arm with APL16 reads, E181's accommodation at 3141 ('BK-a3141-g1-a500t', its `ACCOM_ARM`), on a
    wiring, by its `load_arm_run` with the arm as its registered name ('E198:<arm>@record'): this experiment's reads
    (part P, S's four wirings) first, then E181's (step 1, T's four); None where no read is saved. Part B's model flies
    ('family-<fly>') are megamat reads with no APL16 read, and are refused with every other name."""
    from experiments import E198_pulse_bar_panels as E
    if arm != E.ACCOM_ARM:
        raise ValueError(f'{arm!r}: not E198\'s one arm with APL16 reads ({E.ACCOM_ARM!r})')
    return E.load_arm_run(SimpleNamespace(arm=E.arm_variant_name(arm), panel=APL16, wiring=wiring))


SOURCES: Dict[str, Callable[[str, str], object]] = {
    'E136': _e136_loader,
    'E135': _e135_loader,
    'E139': _e139_loader,
    'E141': _variant_loader('E141_kckc_rise_forms'),
    'E142': _variant_loader('E142_imposed_calyx_runs', prefix='E142_'),
    'E102': _e102_loader,
    'E144': _e144_loader,
    'E145': _e145_loader,
    'E149': _e149_loader,
    'E158': _e158_loader,
    'E161': _variant_loader('E161_kc_specific_gains'),
    'E162': _variant_loader('E162_local_apl'),
    'E163': _variant_loader('E163_claw_forms'),
    'E164': _variant_loader('E164_apl_evenness_stages'),
    'E167': _e167_loader,
    'E170': _e170_loader,
    'E171': _variant_loader('E171_score'),
    'E174': _variant_loader('E174_pn_gain_ladder'),
    'E175': _e175_loader,
    'E176': _e176_loader,
    'E177': _e177_loader,
    'E178': _e178_loader,
    'E180': _e180_loader,
    'E181': _e181_loader,
    'E183': _e183_loader,
    'E184': _e184_loader,
    'E186': _variant_loader('E186_apl_plasticity_rule'),
    'E188': _variant_loader('E188_permuted_control_redrawn'),
    'E191': _e191_loader,
    'E192': _e192_loader,
    'E193': _e193_loader,
    'E195': _e195_loader,
    'E198': _e198_loader,
}


def wirings(source: str = 'E136', arm: str = '') -> Tuple[str, ...]:
    """The wirings a source's arm is read on: E136's eight, or for E144 its calyx's (WIRINGS_OF), for E167 its arm's
    calyx's four (`wirings_of`)."""
    if source == 'E144':
        from experiments import E144_a1_malecns_calyces as E
        return tuple(E.WIRINGS_OF[arm.partition('_')[0]])
    if source == 'E167':
        from experiments import E167_calyx_neighbourhood_kckc as E
        return tuple(E.wirings_of(arm))
    from experiments import E136_stage_population_fit as F
    return tuple(F.WIRINGS)


def parse_stage(name: str) -> Tuple[str, str, Optional[str]]:
    """(source, arm, wiring or None) of a `stage__<source>__<arm>[__<wiring>]` name; ValueError for any other."""
    if not name.startswith(STAGE_PREFIX):
        raise ValueError(name)
    parts = name[len(STAGE_PREFIX):].split('__')
    if len(parts) not in (2, 3) or parts[0] not in SOURCES or not all(parts):
        raise ValueError(f'{name!r}: not stage__<source>__<arm>[__<wiring>] with a source of {sorted(SOURCES)}')
    return parts[0], parts[1], (parts[2] if len(parts) == 3 else None)


def run_outputs(run) -> Dict[str, tuple]:
    """{'on', 'off'}: (responses, spike counts) of a saved APL16 run, odors by abbreviation."""
    from kcq import stage_readings as R
    out = {}
    for c in R.CONDITIONS:
        r, s = run.conditions[c]['responses'], run.conditions[c]['spike_counts']
        ren = {k: str(k).split(' @ ')[0] for k in s.columns}
        out[c] = (r.rename(columns=ren), s.rename(columns=ren))
    return out


def stage_model(source: str, arm: str, wirings_: Optional[Sequence[str]] = None) -> Optional[dict]:
    """A stage-target model's APL16 pair distances (the mean over the wirings it was read on, cosine on spike counts),
    its mean response rates with APL on and off, and the wirings read; None where no run is saved."""
    from experiments import E83_cross_wiring_fit as E83
    load = SOURCES[source]
    ds, rates, read = [], [], []
    for w in (wirings_ or wirings(source, arm)):
        run = load(arm, w)
        if run is None:
            continue
        o = run_outputs(run)
        ds.append(E83.pair_distances(o, 'raw'))
        rates.append({c: float((o[c][0].to_numpy(dtype=float) > 0.5).mean()) for c in o})
        read.append(w)
    if not ds:
        return None
    d = E83.population(ds)
    return dict(on=d['on'], off=d['off'], wirings=read,
                rates=dict(rate_on=float(np.mean([r['on'] for r in rates])),
                           rate_off=float(np.mean([r['off'] for r in rates]))))


# ---------------------------------------------------------------------------
# the buttons of a template

def _cells(line: str) -> List[str]:
    return [c.strip() for c in line.strip().strip('|').split('|')]


def _plain(text: str) -> str:
    t = re.sub(r'\{span=\d+\}', '', text)
    t = re.sub(r'\s*<br>\s*', ' ', t)
    t = re.sub(r'!button\[[^\]]*\]\([^)]*\)', '', t)
    return re.sub(r'[*`]', '', t).strip(' ,')


def _filled(text: str) -> str:
    """`text` with its placeholders filled (reports/fill_report.py), or removed where one does not resolve."""
    if '{{' not in text:
        return text
    try:
        from reports import fill_report as F
        return F.fill(text, tooltips=False)[0]
    except Exception:
        return re.sub(r'\s*\{\{[^}]*\}\}', '', text)


def _expand(cells: List[str]) -> List[str]:
    """A header row's cells by column (a cell ending in `{span=N}` repeated N times)."""
    out: List[str] = []
    for c in cells:
        m = re.search(r'\{span=(\d+)\}\s*$', c)
        out += [c] * (int(m.group(1)) if m else 1)
    return out


def button_labels(template: str, fill: bool = False) -> Dict[str, str]:
    """{figure name: label} for every matrices button of a template, from the first button that names it: the row's
    first cell (the row above's where it is empty, as in a first column merged down, with the second cell beside it; the
    second cell beside it too where the same first cell is on several rows), or where the first cell is empty in the
    first row or only names the buttons, the column's headers (a spanning header above it first); then the button's own
    text where it is not 'matrices'. With `fill`, placeholders in a label are filled (`_filled`)."""
    out: Dict[str, str] = {}
    header: List[List[str]] = []
    rows: List[List[str]] = []
    f = (lambda t: _plain(_filled(t))) if fill else _plain

    def column(k: int) -> str:
        parts: List[str] = []
        for h in header:
            c = f(h[k]) if k < len(h) else ''
            if c and c not in parts:
                parts.append(c)
        return ', '.join(parts)

    def flush():
        firsts = [r[0] for r in rows if r and r[0]]
        last = ''
        for cells in rows:
            first = cells[0] if cells else ''
            carried = not first and bool(last)
            first = first or last
            last = first
            for k, cell in enumerate(cells):
                for text, name in A.BUTTON.findall(cell):
                    if name in out:
                        continue
                    row = f(first)
                    row = row if row and 'matrices' not in row.lower() else ''
                    if row and not re.search(r'[A-Za-z]', row) and header[-1]:
                        row = f'{f(header[-1][0])} {row}'
                    if row and (carried or firsts.count(first) > 1) and k > 1 and not A.BUTTON.search(cells[1]):
                        second = f(cells[1])
                        if second and second not in ('—', '-'):
                            if not re.search(r'[A-Za-z]', second) and len(header[-1]) > 1:
                                second = f'{f(header[-1][1])} {second}'
                            row = f'{row}, {second}'
                    parts = [q for q in (row, '' if row else column(k), text if text != 'matrices' else '') if q]
                    out[name] = ': '.join(parts) or name

    pending: List[List[str]] = []
    for ln in template.split('\n') + ['']:
        if not ln.startswith('|'):
            flush()
            header, pending, rows = [], [], []
            continue
        cells = _cells(ln)
        if all(re.fullmatch(r':?-{3,}:?', c) for c in cells if c):
            header = [_expand(h) for h in pending]
            continue
        if not header:
            pending.append(cells)
            continue
        rows.append(cells)
    return out


def draw_button(name: str, label: str, data_on: pd.Series, data_off: pd.Series, by_variant: Optional[pd.DataFrame]
                ) -> Path:
    """Draws one button's figure (module docstring) and returns its path."""
    out = A.OUT / 'matrices' / f'{name}.png'
    if name == 'data':
        A.draw(name, "KC data (Yang's APL16 recordings): the control flies (APL on), APL output blocked (TNT) (APL off) "
               'and their difference', data_on, data_off, None, out)
        return out
    target = H.apl_effect(data_on, data_off)
    if name.startswith(STAGE_PREFIX):
        source, arm, wiring = parse_stage(name)
        m = stage_model(source, arm, None if wiring is None else (wiring,))
        if m is None:
            raise KeyError(f'button {name!r}: no saved APL16 run of {arm!r} in {source}')
        model = dict(on=m['on'], off=m['off'], stats=H.apl_effect_stats(m['on'], m['off'], target),
                     rates=m['rates'], flag='')
        where = (f"the wiring {m['wirings'][0]}" if len(m['wirings']) == 1 else
                 f"the mean over {len(m['wirings'])} wirings: {' '.join(m['wirings'])}")
        A.draw(name, f"{label}  ({source}, {arm}; cosine on spike counts, {where})", data_on, data_off, model, out)
        _index_put(name, label, m['wirings'])
        return out
    folder, _, tag = name.partition('__')
    pairs = A.model_pairs(A.RESULTS / folder).get(tag)
    if pairs is None:
        raise KeyError(f'button {name!r}: no saved distances for tag {tag!r} in results/{folder}')
    r = None
    if by_variant is not None:
        row = by_variant[(by_variant.folder == folder) & (by_variant.tag == tag)]
        r = row.iloc[0] if len(row) else None
    model = dict(on=pairs[0], off=pairs[1], stats=H.apl_effect_stats(*pairs, target),
                 rates=None if r is None else dict(rate_on=r.rate_on, rate_off=r.rate_off),
                 flag=r.realism_flag if r is not None and isinstance(r.realism_flag, str) else '')
    A.draw(name, f'{label}  ({folder}, {tag})', data_on, data_off, model, out)
    return out


def _index() -> Dict[str, dict]:
    import json
    try:
        return json.loads(STAGE_INDEX.read_text())
    except (FileNotFoundError, ValueError):
        return {}


def _index_put(name: str, label: str, read: Sequence[str]) -> None:
    import json
    import time
    idx = _index()
    idx[name] = dict(label=label, wirings=list(read), drawn=time.strftime('%Y-%m-%d %H:%M'))
    STAGE_INDEX.parent.mkdir(parents=True, exist_ok=True)
    STAGE_INDEX.write_text(json.dumps(idx, indent=1, sort_keys=True) + '\n')


def make_figures(templates: Sequence[Path], redraw: bool = False) -> List[str]:
    """Draws every matrices button's figure of `templates` (labelled as the first template that names it labels it; a
    stage-target figure only where this module has not drawn it yet, unless `redraw`); returns the names drawn."""
    labels: Dict[str, str] = {}
    for t in templates:
        for name, label in button_labels(Path(t).read_text(), fill=True).items():
            labels.setdefault(name, label)
    if not labels:
        return []
    data_on, data_off = H.yang_mean_rdm('TNT3c'), H.yang_mean_rdm('TNT')
    bv = A.OUT / 'by_variant.csv'
    by_variant = pd.read_csv(bv) if bv.exists() else None
    idx = _index()
    made = []
    for name, label in labels.items():
        if name.startswith(STAGE_PREFIX) and not redraw and name in idx and (A.OUT / 'matrices' / f'{name}.png').exists():
            continue
        draw_button(name, label, data_on, data_off, by_variant)
        made.append(name)
    return made


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('templates', nargs='+', type=Path)
    ap.add_argument('--redraw', action='store_true', help='draw the stage-target figures again even where kept')
    a = ap.parse_args(argv)
    made = make_figures(a.templates, redraw=a.redraw)
    print(f'{len(made)} figures -> {A.OUT / "matrices"}: {", ".join(made)}', flush=True)


if __name__ == '__main__':
    main()
