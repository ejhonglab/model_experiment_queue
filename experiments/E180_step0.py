#!/usr/bin/env python3
"""E180's step 0, two forms before the calyx read at the PN stage alone: a slower lateral term and an adapting input,
at megamat's 3 s pulse, with no mushroom-body simulation and no lane (experiment_priorities.md, E180; planned by a
Fable subagent, claude-fable-5-2, spawned from viki 2026-12-13 12:44; notes/new_directions_2026-12-13.md).

STUB: the interface only, written by viki's Opus code subagent with E180's runner (experiments/E180_building_inhibition.py)
so that atlas's Opus code subagent implements it (the work claim "E180's step 0" in experiment_priorities.md). The
bodies raise NotImplementedError. The constants are the entry's definitions; E180's lock records them
(`E180_building_inhibition.lock_contents` reads `step0_definitions`), so a change to one before the lock is recorded
goes to viki in chat.md, and after it is a new lock.

The entry's definitions:
- the slowed lateral term: the slow part of olfsysm's lateral inhibition (the LNs' GABA-B time constant, mp.ln.tauGB,
  0.4 s; E135's StageParams.ln_tauGB) at 1.2 s and at 4 s (LATERAL_TAU_GB);
- the adapting input: the odor part of the ORN input multiplied from the onset by a profile that falls over 1 s to a
  plateau of 0.7 or 0.5 of its start (INPUT_PLATEAUS, INPUT_FALL_S), scaled so that its mean over 0 to 3 s is 1, so the
  input over the lab's window stays the recorded one (`input_profile`);
- the terms: each form at the antennal lobe's additive terms 31.4, 1000 and 3141 (STEP0_TERMS; at the gain of E180's
  lock, an open point of the lock: STEP0_GAIN);
- the PN stage read as boutons: the PN rates counted by the hemibrain's boutons through the bouton stage's reading, with
  no APL (the rung of the dendrite recordings read as the model's boutons are read, E157's
  `model_dendrite_population`).

Design (the entry's step 0 and "What step 0 reads"):
1. the numpy port of olfsysm's ORN, LN and PN layers at megamat's 3 s pulse (E178's `step0_stage`, `port_windows`;
   E135's StageParams, orn_layer, ln_layer, pn_layer): twelve cells with a form (four forms x three terms) and three
   without (the three terms), which return E178's step-0 values exactly (its step0.csv, the points of the same term
   and gain);
2. the PN dendrites over 0 to 0.5 s, 0 to 2 s and 0 to 3 s (STEP0_WINDOWS), scored as E175 scores them (E178's
   `pn_dendrite_errors`: E136's StageLoss on the eight wirings' seed index, strength by odor, against the held-out half,
   the fit half and all flies);
3. the PN stage read as boutons by window (E179's early 0.5 to 1 s and late 2 to 3 s): the responders late over early,
   E179's index through the curve and in the model's own values (E179's `model_index`, `own_units_index`), and the
   spread of strength over the odors early and late (the flies' 0.29 and 0.40, FLIES_STRENGTH_SPREAD); beside, each
   through an exponential kernel of 0.53 s (BOUTON_KERNEL_TAU, the boutons' decay in E179);
4. the class "a form passes at the PN stage" (`passes_at_pn_stage`): at the term 1000 or 3141, on 6 of 8 wirings'
   bouton counts, the PN stage read as boutons lies inside the flies' intervals of the fall (E173's, at the boutons)
   and of the index (E179's, at the boutons); and the PN dendrites' error over 0 to 3 s is not above the same term's
   without the form by more than its spread (PN_DENDRITE_SPREAD, 0.098). Outcome (f) of E180 and the gate of its step 3
   read it.

Outputs (results/E180_building_inhibition/): step0.csv (per cell, window, half and wiring: the PN dendrites' error),
step0_boutons.csv (per cell, window reading, kernel, wiring: responders, the index, the spread of strength),
step0_summary.csv, step0.json (with 'passes' per form and 'quotable'), provenance_step0.json.

Holds (CLAUDE.md, the entry): no mushroom-body simulation and no olfsysm change; no input factor searched (the two
profiles and the two time constants are named beforehand); only Pratyush's hemibrain (the bouton counts); only Remy's
processed data, without the bouton fly 2022-10-21 fly02; the forms are named as hard to defend (no megamat ORN time
course on hand; a lateral term ten times slower than olfsysm's). Concentrations: megamat at 10^-3.

Usage (from the repository root; no lane, a few threads):
    nice -n 10 ./venv/bin/python -u -m experiments.E180_step0
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

SCRIPT = 'experiments/E180_step0.py'
IMPLEMENTED = False  # atlas's Opus code subagent sets this True with the bodies

# ---------------------------------------------------------------------------
# the entry's definitions (recorded by E180's lock through `step0_definitions`)

STEP0_PULSE = 3.0
# the antennal lobe's additive terms (olfsysm's default 31.4088, E178's STEP0_TERMS' 1000 and 3141)
STEP0_TERMS: Tuple[float, ...] = (31.4088, 1000.0, 3141.0)
# the gain the terms are read at: E178's step 0 read the gains 0.36 and 1 (E178's STEP0_GAINS); the entry names none
# (an open point of E180's lock, 'step0_gain'; the lock's draft proposes 1, olfsysm's pn_inhsc unscaled)
STEP0_GAIN: float = 1.0
# the slow part of olfsysm's lateral inhibition (mp.ln.tauGB, s) and the slowed values
LATERAL_TAU_GB_DEFAULT = 0.4
LATERAL_TAU_GB: Tuple[float, ...] = (1.2, 4.0)
# the adapting input: falls over INPUT_FALL_S from the onset to a plateau of its start; mean 1 over INPUT_MEAN_WINDOW
INPUT_PLATEAUS: Tuple[float, ...] = (0.7, 0.5)
INPUT_FALL_S = 1.0
INPUT_MEAN_WINDOW: Tuple[float, float] = (0.0, 3.0)
# the windows of the PN dendrites (E178's STEP0_WINDOWS)
STEP0_WINDOWS: Dict[str, Tuple[float, float]] = {'to0p5': (0.0, 0.5), 'to2': (0.0, 2.0), 'to3': (0.0, 3.0)}
# the PN stage read as boutons: E179's windows
BOUTON_WINDOWS: Dict[str, Tuple[float, float]] = {'early': (0.5, 1.0), 'late': (2.0, 3.0)}
# the boutons' decay in E179 (s): each bouton reading also through an exponential kernel of this time constant
BOUTON_KERNEL_TAU = 0.53
# the flies' spread of strength over the odors at the boutons, early and late (the entry's)
FLIES_STRENGTH_SPREAD: Dict[str, float] = {'early': 0.29, 'late': 0.40}
# the class "a form passes at the PN stage"
PASS_TERMS: Tuple[float, ...] = (1000.0, 3141.0)
PASS_MIN_WIRINGS = 6
PN_DENDRITE_SPREAD = 0.098


@dataclass(frozen=True)
class Form:
    """One of step 0's forms.

    Attributes:
        name: 'lat1p2', 'lat4' (the slowed lateral term at 1.2 s, 4 s), 'in0p7', 'in0p5' (the adapting input to a plateau
            of 0.7, 0.5), or '' (no form).
        kind: 'lateral', 'input' or ''.
        value: ln_tauGB (s) for 'lateral', the plateau for 'input', None for no form.
    """
    name: str
    kind: str
    value: Optional[float]


FORMS: Tuple[Form, ...] = (Form('lat1p2', 'lateral', 1.2), Form('lat4', 'lateral', 4.0),
                           Form('in0p7', 'input', 0.7), Form('in0p5', 'input', 0.5))
NO_FORM = Form('', '', None)


def step0_definitions() -> dict:
    """The entry's definitions as E180's lock records them (constants only; no data read)."""
    return dict(pulse=STEP0_PULSE, terms=list(STEP0_TERMS), gain=STEP0_GAIN,
                lateral=dict(olfsysm_ln_tauGB=LATERAL_TAU_GB_DEFAULT, values=list(LATERAL_TAU_GB)),
                input=dict(plateaus=list(INPUT_PLATEAUS), fall_s=INPUT_FALL_S, mean_window=list(INPUT_MEAN_WINDOW)),
                forms=[dict(name=f.name, kind=f.kind, value=f.value) for f in FORMS],
                windows={k: list(v) for k, v in STEP0_WINDOWS.items()},
                bouton_windows={k: list(v) for k, v in BOUTON_WINDOWS.items()}, bouton_kernel_tau=BOUTON_KERNEL_TAU,
                flies_strength_spread=dict(FLIES_STRENGTH_SPREAD),
                passes=dict(terms=list(PASS_TERMS), min_wirings=PASS_MIN_WIRINGS,
                            pn_dendrite_spread=PN_DENDRITE_SPREAD),
                n_cells=len(FORMS) * len(STEP0_TERMS) + len(STEP0_TERMS))


# ---------------------------------------------------------------------------
# the cells and the forms

def cell_name(form: Form, term: float) -> str:
    """'<form>_a<term>' ('.' as 'p'), or 'a<term>' without a form (E178's step0_name without the gain)."""
    raise NotImplementedError('atlas implements E180 step 0')


def cells() -> Dict[str, dict]:
    """The fifteen cells: each form of FORMS at each term of STEP0_TERMS, then each term without a form; per cell its
    form, term, gain, coordinates and pn_kws (E136's `pn_norm_kws`, as E178's `step0_points`)."""
    raise NotImplementedError('atlas implements E180 step 0')


def input_profile(t: np.ndarray, plateau: float, fall_s: float = INPUT_FALL_S,
                  mean_window: Tuple[float, float] = INPUT_MEAN_WINDOW) -> np.ndarray:
    """The adapting input's factor at times `t` (s from the onset): 1 before the onset; from the onset a fall over
    `fall_s` to `plateau` of its start (the form of the fall is the implementer's, named in step0.json), the whole scaled
    so that its mean over `mean_window` is 1."""
    raise NotImplementedError('atlas implements E180 step 0')


def port_windows_form(stage, cell: Mapping, windows: Mapping[str, Tuple[float, float]]) -> Dict[str, pd.DataFrame]:
    """E178's `port_windows` with the cell's form: the LN layer with ln_tauGB at the form's value, or the ORN layer's
    odor part times `input_profile`; per window the PN rates' mean (glomeruli x odors) and 'pre_settled'."""
    raise NotImplementedError('atlas implements E180 step 0')


def bouton_readings(pn_windows: Mapping[str, pd.DataFrame], wiring: str, kernel: bool = False) -> dict:
    """The PN stage read as boutons on one wiring (E157's `model_dendrite_population` at the wiring's seed index, the
    hemibrain's bouton counts, no APL) by E179's early and late windows (through BOUTON_KERNEL_TAU's kernel where
    `kernel`): responders late over early, E179's index through the curve and in the model's own values, and the
    spread of strength over the odors early and late."""
    raise NotImplementedError('atlas implements E180 step 0')


def passes_at_pn_stage(rows: pd.DataFrame, fall_interval: Mapping[str, float], index_interval: Mapping[str, float],
                       pn_errors: Mapping[str, float]) -> Dict[str, dict]:
    """"A form passes at the PN stage", per form: at the term 1000 or 3141 (PASS_TERMS), on PASS_MIN_WIRINGS of the
    eight wirings the PN stage read as boutons lies inside the flies' interval of the fall (E173's at the boutons) and
    of the index (E179's at the boutons), and the PN dendrites' error over 0 to 3 s (held-out half, the mean over the
    eight) is not above the same term's without the form by more than PN_DENDRITE_SPREAD. Returns per form dict(passes,
    terms, counts, pn_dendrite_change, ...)."""
    raise NotImplementedError('atlas implements E180 step 0')


def step0_result(path: Optional[Path] = None) -> Optional[dict]:
    """step0.json of record (results/E180_building_inhibition/step0.json), or None before step 0 has run: E180's score
    reads 'passes' for outcome (f) and the gate of step 3."""
    raise NotImplementedError('atlas implements E180 step 0')


def part_step0(log=print) -> dict:
    """Step 0 under E180's committed lock and rulings (`E180_building_inhibition.require_lock`, `require_rulings`):
    the cells read and classed, the three cells without a form returned against E178's step0.csv, the outputs above."""
    raise NotImplementedError('atlas implements E180 step 0')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.parse_args(argv)
    part_step0()


if __name__ == '__main__':
    main()
