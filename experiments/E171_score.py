"""E171's score, its rulings' record and the score identity, all without a simulation (experiment_priorities.md, E171;
experiments/E171_oracle_coresponders_stages.py, whose `part_score` this is). Kept out of the read module, which the read
lanes load, so that this file can change while the lanes run (E108's `_still_clean` checks only the files a lane has
loaded), as experiments/E167_score.py is kept out of E167's.

The rulings: notes/E171_rulings.md (the planner's ruling on the rescale, before any read; recorded in the lock as
RULINGS['rescale'] and held verbatim in the rulings' record here). The score's own readings of the entry's classes and
outcomes are APPLIED; where the entry or the rulings left a choice open, the most literal reading was applied and the
point listed in OPEN_POINTS, for a planner's rulings. A planner ruled on them after the first score (16:24, kept in
results/.../score_before_rulings/): notes/E171_score_rulings.md (SCORE_RULINGS_NOTE, planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-12-09 16:26), one line per point in RULED; its edits are in APPLIED
('base_coresponse', 'cls_as_scored', 'free_on_the_gate', 'descriptions'). Without SCORE_RULINGS_NOTE the score is written
and is not of record ('of_record' in score.json, said at the top of tables.md). The rulings' record (`--part rulings`,
experiments/E171_rulings.json with the same bytes at results/.../rulings.json) holds both notes verbatim, with the lock's
sha256; the score refuses without it.

The score (`--part score`), on the measure in force (strength by odor; E139's `e136`), its stages E136's readable ones,
no simulation:
- every variant (an arm at a dose, M.variant: 'F-N_x4', ...) read on its panels and the eight wirings, registered with
  E136's score functions as E161's `register_arms` registers its arms, against its base: the unrefitted family
  ('family', base F), E161's K0 ('K0', base K), E139's F_inhadd1000 (the fit's start, base S), E136's A1 (base A1);
- E139's classes on the gate (E136's `classify` against the base, every base read against the family's held-out-half
  bars): of record on the eight wirings against all flies (E161 to E164's footing), beside under the all-flies spreads
  and on T against the held-out half (E141's footing); a differing class a near-tie; no class with a failed hold (E161's
  rule: a bound or a rate missed), outside a realism band where the base is inside (E136's rule), or with APL off not
  the base's (`apl_off_check`);
- the co-response by E160's lock (E161's `coresponse`: the criterion of record and matched response rates; E160's raw
  counts beside) at megamat's somata, validation2's baseline six and the APL16 panel with APL on and off; the entry's
  classes ("moves the co-response toward the flies", "reaches the flies", "overshoots", "free on the gate", "the
  price", "specific", the two bases' classes) and the outcome on F-N (`letter_of`), with (e) to (k) beside;
- the held-out panels' soma strength errors, the realism bands, the APL-effect statistics (raw counts, E67's
  `full_row`; through the calibrated readout, E139's `apl_effect_parts`), response rate ρ and the odors per KC.
The score identity (`score_identity_of`, run by every score and by `--part score_identity` alone): the bases' saved
runs through this path return their values of record (the family and K0 against E161's score tables, the fit's start
and A1 against E139's), K0 against the family returns E161's classes, the bars return E139's spreads, and the numbers the
entry quotes round to the values through this path. The score stops if it fails.

Outputs: <shared>/results/E171_oracle_coresponders_stages/ (rulings.json; score_identity.json,
score_identity_values.csv; score.json, tables.md, score_variants.csv, score_megamat.csv, score_panels.csv,
score_panels_all_views.csv, score_apl16.csv, score_apl_effect.csv, score_coresponse.csv, score_coresponse_raw.csv,
score_beside.csv, score_reads.csv, stage_classes.json, provenance_score.json).

Usage (from the repository root, with -m, so that a worktree's own experiments/ package is the one imported):
    ./venv/bin/python -u -m experiments.E171_score --part rulings    # then commit experiments/E171_rulings.json
    ./venv/bin/python -u -m experiments.E171_score --part score_identity
    ./venv/bin/python -u -m experiments.E171_score --part score
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import time
from pathlib import Path
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H
from experiments import E171_oracle_coresponders_stages as M

EXPERIMENT = M.EXPERIMENT
SCRIPT = 'experiments/E171_score.py'
RULINGS_NAME = 'rulings.json'
# paths in place of the defaults (tests): 'rulings_copy', 'note', 'score_note'
PATHS: Dict[str, Path] = {}
# the planner's rulings on OPEN_POINTS (a note in the shared directory, with its sha256 as viki saved it); None while
# they wait: the score is not of record
SCORE_RULINGS_NOTE: Optional[str] = 'notes/E171_score_rulings.md'
SCORE_RULINGS_SHA256: Optional[str] = '5502955976fefcd9c21dc53df529b68eb6c3cd35a070193ebd9564b265104035'

# each base's name among E136's score functions' names (FAMILY, E161's K0, E139's variant at the additive term 1000,
# E136's own A1)
BASE_NAMES: Dict[str, str] = {'F': 'family', 'K': 'K0', 'S': 'F_inhadd1000', 'A1': 'A1'}
LETTER_ARM = 'F-N'
CO_READING = M.CO_READING                      # 'megamat/kc_soma'
APL16_CO: Tuple[str, ...] = ('apl16/on', 'apl16/off')
OVERSHOOT_READINGS: Tuple[str, ...] = (CO_READING, *APL16_CO)
SOFT_READINGS: Tuple[str, ...] = (CO_READING, 'validation2/k')
# "reaches the flies": the absolute co-response error at megamat's somata 1.48 or less (E160's "inside", the most
# atypical megamat soma fly in one-fly units), on six of eight wirings at both criteria
REACH = 1.48
CO_ON = 6
# the price's yardsticks (part O, E160: the rise of the soma strength error with the additive rule and the broad KCs)
YARDSTICKS: Dict[str, float] = {'additive rule': 0.047, 'broad KCs': 0.24}
VALUE_TOL = 1e-9
# F-Nsum's class (the planner's ruling 3: beside, no class, no letter)
NO_CLASS_BESIDE = 'none (beside: ruling 3)'
CRITERIA: Dict[str, Tuple[str, str]] = {'record': ('error', 'flies_max_error'),
                                        'matched': ('matched_error', 'matched_flies_max_error')}
# the APL16 readings without a bar in the entry that "adds beyond the oracle" names as candidates (lower is better
# unless 'higher'); their bar is the family's SD over its eight wirings (OPEN_POINTS 7)
EXTRA_READINGS: Dict[str, str] = {'opk_on_tv': 'lower', 'opk_off_tv': 'lower', 'rate_rho_on': 'higher',
                                  'raw_pattern': 'lower', 'raw_loss': 'lower', 'cal_z8_pattern': 'lower',
                                  'cal_z8_loss': 'lower'}

# the numbers the entry quotes, as the score identity reads them through this path (value, decimals)
QUOTED: Dict[str, Tuple[float, int]] = {
    'family/megamat_stage_error': (0.918, 3), 'family/megamat_stage_error_min': (0.889, 3),
    'family/megamat_stage_error_max': (0.936, 3), 'K0/megamat_stage_error': (0.928, 3),
    'family/co/megamat/kc_soma': (2.85, 2), 'family/co/validation2/k': (3.66, 2), 'family/co/apl16/on': (2.76, 2),
    'K0/co/megamat/kc_soma': (3.52, 2), 'K0/co/validation2/k': (4.73, 2), 'K0/co/apl16/on': (3.90, 2),
    'family/co_error/megamat/kc_soma': (5.46, 2), 'family/co_matched_error/megamat/kc_soma': (7.09, 2),
    'K0/co_error/megamat/kc_soma': (9.43, 2), 'K0/co_matched_error/megamat/kc_soma': (11.38, 2),
    'co_spread/megamat/kc_soma': (0.64, 2), 'co_spread_matched/megamat/kc_soma': (0.74, 2),
    'co_spread/validation2/k': (0.33, 2), 'co_spread_matched/validation2/k': (0.34, 2),
    'flies_max_error/megamat/kc_soma': (1.48, 2),
    'family/panel/validation2/validation2/on': (1.107, 3), 'family/panel/mixtures/cmix/on': (0.748, 3),
    'family/panel/apl16/apl16/on': (1.049, 3), 'family/panel/apl16/apl16/off': (1.161, 3),
    'family/panel/mixtures/kmix/on': (2.517, 3),
    'bar/stage': (0.020, 3), 'bar/pn_dendrite': (0.045, 3), 'bar/pn_bouton': (0.015, 3), 'bar/kc_claw': (0.017, 3),
    'bar/kc_soma': (0.057, 3), 'bar/validation2/validation2/on': (0.038, 3), 'bar/mixtures/cmix/on': (0.027, 3),
    'bar/apl16/apl16/on': (0.051, 3), 'bar/apl16/apl16/off': (0.090, 3),
}

# how this code reads the entry's classes and outcomes (CLASSES, OUTCOMES in the read module; the rulings' record
# holds this text)
APPLIED: Dict[str, str] = {
    'variants': ("a variant is an arm at a dose (the read module's `variant`), read on its arm's panels and the eight "
                 "wirings, against its base (BASE_NAMES); classes wait on every planned read of the variant"),
    'on_the_gate': ("E136's `classify` of the variant against its base (the base's values put in the family's place), "
                    "every base with the family's bars (E136's held-out half, E139's spreads, checked to 1e-9): of "
                    "record on the eight wirings against all flies; beside under the all-flies spreads and on T "
                    "against the held-out half (E141's footing); a class differing from the one of record a "
                    "near-tie; 'no class' with a failed hold (E161's `holds_failed`: a bound, or a response rate more "
                    "than E136's HOLD_TOL from its target), a realism band left where the base is inside (E136's "
                    "rule), or APL off not the base's"),
    'moves_toward_the_flies': ("E161's `coresponse_classes` against the base: |error| at megamat's somata falls by more "
                               "than the base's spread over its eight wirings (SD, ddof 1) on six of eight wirings, a "
                               "wiring with a failed hold not fallen; of record at the criterion of record, matched "
                               "response rates beside (a differing class a near-tie); None with its reason ('moves_why'), "
                               "never False, where the base's co-response wirings differ from the variant's (the score "
                               "rulings' edit 3)"),
    'reaches_the_flies': ("|error| at megamat's somata at most REACH (1.48) on six of eight wirings at the criterion of "
                          "record and, separately, on six of eight at matched response rates; a wiring with a failed "
                          "hold not inside"),
    'overshoots': ("the mean over the eight wirings of the signed error below minus the most atypical fly's distance "
                   "(E160's flies_max_error), at the criterion of record, at megamat's somata or at the APL16 panel "
                   "(APL on or off); on six of eight wirings and at matched response rates beside"),
    'free_on_the_gate': ("the class of record's comparisons (eight wirings, all flies, the held-out-half bars): the "
                         "megamat stage error not worse than its bar, no stage worse than its bar, no held-out panel "
                         "worse than its bar (E136's `panel_worse`, which counts a panel worse on every view as well, "
                         "as E161's class reads it), and no failed hold; E161's own form (also moving the co-response "
                         "toward the flies at megamat's and validation2's baseline somata) beside; its scope beside "
                         "('free_scope': 'every panel' where every held-out panel of the class is read, else the panels "
                         "read, \"megamat's readings\" for an arm read on megamat alone), and a near-tie where it "
                         "differs between the three footings ('free_near_tie'; the score rulings' point 2)"),
    'the_price': ("per arm, the weakest counted dose that reaches the flies: the class of record's megamat change (the "
                  "variant minus its base, mean over the eight wirings) with the soma strength error's change and the "
                  "hold's APL factor beside, against part O's 0.047 and 0.24; an upper bound on the route's least price "
                  "where that dose is the arm's largest and the dose below it does not reach (the ruling's x1000 and "
                  "x32)"),
    'specific': ("a variant whose base has both draws at the same dose (F-R1 and F-R2, K-R1 and K-R2, at x4 and "
                 "x1000): per wiring, its change of |error| at megamat's somata (of record) minus the mean of the two "
                 "draws' there, beyond the base's spread (either way) on six of eight wirings; matched response rates "
                 "and 'toward' (below minus the spread) beside; 'not read' without draws at the dose"),
    'soft_oracle': ("K-X at x4 or x1000: per wiring, | |error of K-X| - |error of the family| | at most the family's "
                    "spread, on six of eight wirings, at megamat's somata and at validation2's baseline six, at the "
                    "criterion of record; matched response rates and the one-sided reading (K-X no worse than the "
                    "family by more than the spread) beside"),
    'redundant_under_the_oracle': ("F-N and K-N at x1000: E136's `compare` of F-N against K-N on the eight wirings (the "
                                   "mean difference) below the bar in absolute value on the megamat stage error, "
                                   "every stage and every held-out panel of the class (validation2, the control "
                                   "mixtures, the APL16 panel with APL on and off), and the mean difference of "
                                   "|error| at megamat's somata (of record) below the family's spread; 'on megamat' "
                                   "(the panels left out) and 'with the APL16 panel' beside"),
    'adds_beyond_the_oracle': ("F-N against K-N at x1000 (x4 beside): every reading on which F-N's mean over the "
                               "eight wirings is better than K-N's by more than its bar (the class's bars; the "
                               "co-response's |error| at each reading against the family's spread; the APL16 "
                               "readings EXTRA_READINGS against the family's SD over its eight wirings)"),
    'letter': ("on F-N's doses: (z) where part I's identity is not exact or every dose is not held (E161's rule: "
               "holds failing on two or more T wirings); a dose counted where it is held with no failed hold and APL "
               "off the base's; (a) a counted dose reaches the flies and is free on the gate; (b) one reaches; (c) one "
               "moves the co-response toward the flies; (d) none; readings beside: matched response rates (moves), "
               "the all-flies spreads (free), T against the held-out half (free), and only the doses inside the "
               "realism bands; a differing letter a near-tie"),
    'ceiling': ("per arm, the co-response at megamat's somata at its largest dose and at its largest dose whose APL16 "
                "reads are all inside the realism bands"),
    'f_nsum': ("F-Nsum (the planner's ruling 3) gets no class and enters no letter and no price: its gate, co-response "
               "and realism are read and described beside, under (i), its class as read kept as 'cls_read'"),
    'rises_with_factor': ("the ruling: a rise of the megamat stage error or a stage beyond its bar is named with the "
                          "hold's APL factor beside (its mean, least and largest over the variant's reads), 'named' where "
                          "the mean factor is below 1; no class changes"),
    'beside': ("(f) N against X per base and dose; (g) F-V at megamat and validation2 against F-N; (h) every x1000 "
               "variant against part O's table bound for its set (part_a_table_bound.csv, the whole set silenced at "
               "the held rate, of record); (i) F-N against F-Ne14 and F-Nsum; (j) S-N against S and F-N; (k) the "
               "hemibrain against the seven re-drawn wirings (E160's `hemibrain_yardstick`), a lead"),
    'base_coresponse': ("a base's co-response on every wiring (the score rulings' edit 3): its read (E136's `load_read`), "
                        "else, on megamat, the run E136's `score_megamat` reads there (`megamat_runs`; for A1 on its S "
                        "wirings, the wirings its fit searched, the fit's best evaluation, which is also the start of "
                        "the arms on A1, `M.start_of`), the wirings so read named in the base's row; the score stops "
                        "(RuntimeError) where a base has fewer co-response rows at a reading than the wirings its "
                        "megamat values are read on; score_identity.json records the rows per base and reading"),
    'cls_as_scored': ("per variant and footing, `classify_against` once more with the realism flags left out "
                      "('cls_as_scored', '_all_flies_spreads', '_T'), a failed hold and APL off not the base's still "
                      "'no class' and a variant not held still 'not held'; 'near_tie_cause' where the three classes "
                      "differ: \"the realism rule's wirings\" where the three classes as scored agree, 'the gate' "
                      "otherwise (None without a near-tie); the classes table prints 'no class (as scored: ...)' (the "
                      "score rulings' point 12)"),
    'descriptions': ("beside, changing no class (the score rulings' edit 6): the least response rate ρ with APL on over "
                     "the wirings, with its wiring, for every base and variant read on the APL16 panel; megamat's "
                     "change on T against the held-out half beside the one of record; (e) at x4 beside x1000, each "
                     "headed with the two arms' flagged wirings, with the readings on which K-N is better by more than "
                     "the bar, and 'redundant' and 'adds' at x4 beside; per arm the least |error| at megamat's somata "
                     "over its doses with its dose and whether that dose is inside the realism bands, flagged or not "
                     "read, a description and not a ceiling (the ladder is not monotonic); 'specific' printed 'not "
                     "read' where no draws exist at the dose"),
}

# where the entry or the rulings leave a choice open, or the code departs: the most literal reading applied, for a
# planner's rulings before the score is of record
OPEN_POINTS: Tuple[str, ...] = (
    "1. Overshoots: the entry gives no aggregate over the wirings and no criterion. Applied: the mean of the signed "
    "error over the eight wirings at the criterion of record below minus the most atypical fly's distance, at "
    "megamat's somata or the APL16 panel (on or off). Beside: six of eight wirings, and matched response rates.",
    "2. Free on the gate: the entry's class names only the rises; E161's class, which it cites, also required moving "
    "the co-response toward the flies at megamat's and validation2's baseline somata. Applied: the entry's words. "
    "E161's form beside. A held-out panel counts as worse where it is worse on every view too (E136's `panel_worse`, as "
    "E161 read it). An arm read on megamat alone is read free on megamat's readings alone (no held-out panel is read); "
    "F-N reads every panel, so the letter does not rest on this.",
    "3. Specific: the entry does not name the change, its direction or the spread. Applied: the change of |error| at "
    "megamat's somata of record, beyond the base's spread either way, against the two draws of the same base at the "
    "same dose. F-N's x2, x8 and x32, S-N and A1-N have no draws: 'not read'.",
    "4. Soft oracle: 'within the family's spread of the family's' applied two-sided per wiring, at the criterion of "
    "record at both readings (spreads 0.64 and 0.33). Beside: one-sided (no worse than the family by more than the "
    "spread), and matched response rates (0.74 and 0.34).",
    "5. Reaches the flies: 'at both criteria' applied as six of eight wirings at each criterion separately, not the "
    "same six; a wiring with a failed hold counts as not inside (E161's rule for 'moves').",
    "6. The letter: '(c) the doses move' applied as any counted dose moving (E163's `outcome_letter` over arms); "
    "'(z) the holds fail' as every F-N dose not held (E161's rule); a dose outside a realism band still counts for "
    "(a) to (d), with the letter over the doses inside the bands beside.",
    "7. Adds beyond the oracle: the odors-per-KC band and the APL-effect statistics have no bar in the entry. Applied: "
    "the family's SD over its eight wirings, as E136 sets a held-out panel's spread; read at x1000 (the dose of "
    "'redundant'), x4 beside.",
    "8. Redundant under the oracle: the mean difference over the eight wirings against each bar, the co-response at "
    "megamat's somata of record against the family's spread 0.64. 'On megamat' (no panels) and 'with the APL16 panel' "
    "beside, for the planner's two chances.",
    "9. The price's upper bound: the ruling names x1000 reaching with x32 not; applied to every arm whose weakest "
    "reaching dose is its largest and the dose below it does not reach.",
    "10. Every base is classed with the family's held-out-half bars (the entry's numbers), and E136's realism rule "
    "(no class where the variant leaves a band on a wiring where its base is inside); the variant's own flags beside.",
    "11. The ceiling inside the bands: a dose is inside where none of its eight APL16 reads is flagged; arms read on "
    "megamat alone have no realism reading and no such ceiling.",
    "12. The near-tie between footings: E136's realism rule reads only the wirings of the footing, so a band left on "
    "an S wiring gives 'no class' on the eight wirings and a class on T. Applied: the entry's words, a differing class "
    "a near-tie, whatever the cause; the reasons are in score.json.",
)

# the planner's ruling on each of OPEN_POINTS (SCORE_RULINGS_NOTE, its table and bullets), one line per point
RULED: Tuple[str, ...] = (
    "1. Overshoots: stands as built. No variant overshoots by the mean, on six of eight wirings or at matched response "
    "rates, at megamat's somata or at the APL16 panel; APL off is the base's by construction.",
    "2. Free on the gate: the entry's words, the rises alone, with E161's form beside. An arm with no held-out panel "
    "read is \"free on megamat's readings\" and is printed so; a \"free\" that differs between the three footings is a "
    "near-tie. A label and a near-tie flag beside ('free_scope', 'free_near_tie').",
    "3. Specific: either way, against the base's own spread, as the entry's \"moves\" names it and as E164's point 8 "
    "read \"beyond\"; quoted with the draws' own change beside. Nothing changes; 'not read' where no draws exist.",
    "4. Soft oracle: stands as built: \"no\" two-sided, one-sided and at matched response rates.",
    "5. Reaches the flies: stands as built. No wiring of any F-N dose is inside at either criterion, so \"the same "
    "six\" cannot matter.",
    "6. The letter: stands, and its readings do not differ: every dose moves, x4 alone inside the bands also gives (c), "
    "and no hold failed. Whether a flagged dose could carry (a) is not ruled, since none reaches.",
    "7. Adds beyond the oracle: the family's SD over its eight wirings is the bar, and a reading that rests on it is a "
    "lead. x4 is tabled beside x1000, with the readings on which K-N is the better.",
    "8. Redundant under the oracle: of record at x1000, as the entry words it: \"no\". x4 is tabled beside, because "
    "F-N x1000 is outside a band on three wirings.",
    "9. The price's upper bound: stands as built. No dose of any arm reaches, so no price and no bound is read.",
    "10. The bars and the realism rule: the family's held-out-half bars at every base, and E136's realism rule; a "
    "base's own SD is no bar. S-N x1000 stays \"does not improve\".",
    "11. The ceiling inside the bands: stands, x4 for F-N, with its margin. The least absolute error over each arm's "
    "doses goes beside, as a description, since the ladder is not monotonic.",
    "12. The near-tie between footings: stands, with its cause named (the realism rule's wirings, 'near_tie_cause'). "
    "The class as scored without the flag goes beside ('cls_as_scored').",
)


def rulings_copy() -> Path:
    return Path(PATHS['rulings_copy']) if 'rulings_copy' in PATHS else H.HERE / 'experiments' / 'E171_rulings.json'


def note_path() -> Path:
    """notes/E171_rulings.md in the shared directory."""
    return Path(PATHS['note']) if 'note' in PATHS else H.shared_dir() / M.RULINGS_NOTE


def score_note_path() -> Path:
    """SCORE_RULINGS_NOTE in the shared directory."""
    return Path(PATHS['score_note']) if 'score_note' in PATHS else H.shared_dir() / str(SCORE_RULINGS_NOTE)


def results_dir() -> Path:
    return M.out_dir()


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def _sd(x) -> float:
    x = np.asarray([v for v in x if v is not None], dtype=float)
    return float(np.std(x, ddof=1)) if len(x) > 1 else np.nan


def _mean(x) -> float:
    x = [float(v) for v in x if v is not None and np.isfinite(v)]
    return float(np.mean(x)) if x else np.nan


def _f(x, sp: str = '.3f') -> str:
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return ''
    if isinstance(x, (bool, np.bool_)):
        return 'yes' if x else 'no'
    return format(float(x), sp)


def _yn(x) -> str:
    return '' if x is None else ('yes' if x else 'no')


# ---------------------------------------------------------------------------
# the rulings' record

def score_rulings_contents() -> dict:
    """The score's rulings note (SCORE_RULINGS_NOTE) verbatim: path, sha256, text and status 'ruled'; ValueError unless
    the saved note has SCORE_RULINGS_SHA256. Path and sha256 None, status 'waiting', while the open points wait."""
    if SCORE_RULINGS_NOTE is None:
        return dict(path=None, sha256=None, text=None,
                    status="waiting: the open points go to a planner; the score is not of record")
    text = score_note_path().read_text()
    sha = sha256_text(text)
    if sha != SCORE_RULINGS_SHA256:
        raise ValueError(f'{SCORE_RULINGS_NOTE} has sha256 {sha[:16]}, not the one ruled '
                         f'({str(SCORE_RULINGS_SHA256)[:16]})')
    return dict(path=SCORE_RULINGS_NOTE, sha256=sha, text=text, status='ruled')


def rulings_contents(lock_sha256: Optional[str] = None) -> dict:
    """The rulings' record (E164's and E167's form): the planner's ruling of record (notes/E171_rulings.md) verbatim
    with its sha256, which must be the lock's (the read module's RULINGS_NOTE_SHA256); the score's rulings note
    verbatim (`score_rulings_contents`); how this code reads the entry (APPLIED), the open points (OPEN_POINTS) and
    their rulings (RULED); the lock's sha256."""
    text = note_path().read_text()
    sha = sha256_text(text)
    if sha != M.RULINGS_NOTE_SHA256:
        raise ValueError(f'{M.RULINGS_NOTE} has sha256 {sha[:16]}, not the ruling of record '
                         f'({M.RULINGS_NOTE_SHA256[:16]})')
    lock_sha256 = M._sha256_file(M.LOCK_COPY) if lock_sha256 is None else lock_sha256
    rulings = dict(note=dict(path=M.RULINGS_NOTE, sha256=sha, text=text, recorded="in the lock (RULINGS['rescale'])"),
                   score_rulings=score_rulings_contents(),
                   applied=APPLIED, open_points=list(OPEN_POINTS), ruled=list(RULED))
    return json.loads(json.dumps(dict(experiment=EXPERIMENT, script=SCRIPT, rulings=rulings, lock_sha256=lock_sha256,
                                      host=M._host(), time=M._now(), commits=M._commits()),
                                 default=M._json_default))


def write_rulings(lock_sha256: Optional[str] = None) -> dict:
    """The rulings' record (`rulings_contents`), written to experiments/E171_rulings.json and results/.../rulings.json
    with the same bytes (never the lock); commit the first before the first score."""
    rec = rulings_contents(lock_sha256)
    txt = json.dumps(rec, indent=1, default=M._json_default) + '\n'
    rulings_copy().write_text(txt)
    tmp = (results_dir() / RULINGS_NAME).with_name(f'.{RULINGS_NAME}.{M._host()}.{os.getpid()}.tmp')
    tmp.write_text(txt)
    os.replace(tmp, results_dir() / RULINGS_NAME)
    return rec


def require_rulings(check_git: bool = True, lock: Optional[Mapping] = None) -> dict:
    """The committed rulings' record: experiments/E171_rulings.json committed with no uncommitted change (unless not
    `check_git`), the same bytes as results/.../rulings.json, its two notes hashing to the ruling of record and to
    SCORE_RULINGS_SHA256 and unchanged in the shared directory since, its APPLIED, OPEN_POINTS, RULED and score rulings
    (path and sha256) the code's, its lock the committed one; PermissionError otherwise (ValueError for another
    reading). Its sha256 (of the file) in 'sha256'. The score refuses without it."""
    from kcq import stage_readings as R
    copy = rulings_copy()
    if not copy.exists():
        raise PermissionError(f'{copy.name}: no rulings record yet (--part rulings, then commit it)')
    if check_git and not R._committed(copy):
        raise PermissionError(f'{copy.name} is not committed (or has uncommitted changes)')
    shared = results_dir() / RULINGS_NAME
    if not shared.exists() or shared.read_bytes() != copy.read_bytes():
        raise PermissionError(f'{shared} differs from {copy.name}')
    rec = json.loads(copy.read_text())
    ru = rec.get('rulings') or {}
    note = ru.get('note') or {}
    if sha256_text(note.get('text', '')) != note.get('sha256') or note.get('sha256') != M.RULINGS_NOTE_SHA256:
        raise PermissionError("the record's note is not the ruling of record")
    if note_path().exists() and sha256_text(note_path().read_text()) != M.RULINGS_NOTE_SHA256:
        raise PermissionError(f'{M.RULINGS_NOTE} has changed since the record was written')
    if ru.get('applied') != json.loads(json.dumps(APPLIED)) or ru.get('open_points') != list(OPEN_POINTS) \
            or ru.get('ruled') != list(RULED):
        raise ValueError("the code's APPLIED, OPEN_POINTS or RULED differ from the committed record")
    sr = ru.get('score_rulings') or {}
    if sr.get('path') != SCORE_RULINGS_NOTE or sr.get('sha256') != SCORE_RULINGS_SHA256:
        raise ValueError("the code's score rulings differ from the committed record")
    if SCORE_RULINGS_NOTE is not None:
        if sha256_text(sr.get('text') or '') != SCORE_RULINGS_SHA256:
            raise PermissionError("the record's score-rulings note is not the one ruled")
        if score_note_path().exists() and sha256_text(score_note_path().read_text()) != SCORE_RULINGS_SHA256:
            raise PermissionError(f'{SCORE_RULINGS_NOTE} has changed since the record was written')
    lock = M.require_lock(check_git) if lock is None else lock
    if rec.get('lock_sha256') != lock.get('sha256'):
        raise PermissionError('the rulings are of another lock')
    rec['sha256'] = M._sha256_file(copy)
    return rec


# ---------------------------------------------------------------------------
# the variants, their loader and their reads

def variants(arms: Optional[Sequence[str]] = None) -> List[str]:
    """Every variant ('<arm>_x<dose>') of `arms` (default every arm), in ARMS' order and the doses' order."""
    arms = list(M.ARMS) if arms is None else list(arms)
    return [M.variant(a, d) for a in arms for d in M.ARMS[a].doses]


def parse_variant(name: str) -> Tuple[str, float]:
    """(arm, dose) of a variant name; ValueError for a name that is not one."""
    arm, sep, dose = str(name).rpartition('_x')
    if not sep or arm not in M.ARMS:
        raise ValueError(f'{name!r} is not a variant')
    try:
        d = float(dose)
    except ValueError:
        raise ValueError(f'{name!r} is not a variant') from None
    if d not in tuple(map(float, M.ARMS[arm].doses)) or M.variant(arm, d) != name:
        raise ValueError(f'{name!r} is not a variant')
    return arm, d


def base_name(v: str) -> str:
    """A variant's base among E136's score names (BASE_NAMES)."""
    return BASE_NAMES[M.ARMS[parse_variant(v)[0]].base]


def panels_of(name: str) -> Tuple[str, ...]:
    """The panels a name is read on: a variant its arm's; a base the panels of the arms on it."""
    if name in BASE_NAMES.values():
        b = [k for k, v in BASE_NAMES.items() if v == name][0]
        return tuple(p for p in M.PANELS if any(p in a.panels for a in M.ARMS.values() if a.base == b))
    return tuple(M.ARMS[parse_variant(name)[0]].panels)


_LOCK: Dict[str, str] = {}          # 'sha256': the committed lock's, set once by the score (the loader checks runs)
_CACHE: Dict[str, object] = {}      # one name's runs while it is read (`read_values`), by tag
_CACHING: Dict[str, bool] = {'on': False}


def lock_sha256() -> str:
    if 'sha256' not in _LOCK:
        _LOCK['sha256'] = M.require_lock()['sha256']
    return _LOCK['sha256']


def load_variant_run(pt, claw_after: bool = False):
    """The run of a variant's read for E136's score functions (E136's `ReadPoint` with the variant as its arm), None if
    absent, on a panel the arm does not read, or read under another lock than the committed one."""
    from kcq import stage_readings as R
    arm, dose = parse_variant(pt.arm)
    try:
        tag = M.read_tag(arm, dose, pt.panel, pt.wiring)
    except ValueError:
        return None
    if _CACHING['on'] and tag in _CACHE:
        return _CACHE[tag]
    try:
        run = R.load_step3_run(tag, dirs=M.read_dirs())
    except FileNotFoundError:
        run = None
    if run is not None and (run.info or {}).get('lock_sha256') != lock_sha256():
        run = None
    if _CACHING['on']:
        _CACHE[tag] = run
    return run


def register(F, names: Sequence[str]) -> None:
    """Registers the bases that are not E136's own (E161's K0 through E161's `register_arms`, E139's F_inhadd1000
    through E139's `register_variants`) and every variant in `names` (`load_variant_run`) with E136's score functions."""
    from experiments import E139_normalization_ladder as E139
    M._e161().register_arms(F, [BASE_NAMES['K']])
    E139.register_variants(F, [BASE_NAMES['S']])
    for v in names:
        if v not in BASE_NAMES.values():
            F.register_variant(v, load_variant_run)


def lock_reads(lock: Mapping) -> pd.DataFrame:
    """The reads table (every lane's rows, the last per tag) kept to the rows read under the committed lock."""
    rt = M.reads_table()
    if not len(rt) or 'lock_sha256' not in rt.columns:
        return rt.iloc[:0]
    return rt[rt.lock_sha256.astype(str) == str(lock['sha256'])].reset_index(drop=True)


def planned_tags(v: str) -> List[str]:
    """A variant's planned reads (its arm's panels on the eight wirings), as tags."""
    from experiments import E136_stage_population_fit as F
    arm, d = parse_variant(v)
    return [M.read_tag(arm, d, p, w) for w in F.WIRINGS for p in M.ARMS[arm].panels]


def _run_dir(tag: str) -> Optional[Path]:
    return next((Path(d) for d in M.read_dirs() if (Path(d) / f'{tag}_run.json').exists()), None)


def read_status(v: str, reads: pd.DataFrame) -> dict:
    """A variant's planned reads with a row under the lock and a saved run ('done'), and those missing."""
    tags = set(reads['tag']) if len(reads) else set()
    done, missing = [], []
    for t in planned_tags(v):
        (done if t in tags and _run_dir(t) is not None else missing).append(t)
    return dict(n_done=len(done), n_planned=len(done) + len(missing), missing=missing)


def variant_rows(v: str, reads: pd.DataFrame) -> pd.DataFrame:
    arm, d = parse_variant(v)
    if not len(reads):
        return reads
    return reads[(reads.arm.astype(str) == arm) & (reads.dose.astype(float) == d)]


def holds_failed(rows: pd.DataFrame, tol: float) -> List[str]:
    """E161's `holds_failed` on a variant's rows: the reads whose hold ended at a bracket's bound or whose response
    rate is more than `tol` (relative) from its target, as tags."""
    bad = []
    for r in rows.itertuples():
        miss = [abs(float(getattr(r, f'rate_{c}')) - float(getattr(r, f'frac_{c}_target')))
                / float(getattr(r, f'frac_{c}_target')) for c in ('on', 'off')]
        if str(r.at_bound_thr).lower() in ('true', '1', '1.0') or str(r.at_bound_apl).lower() in ('true', '1', '1.0') \
                or not max(miss) <= tol:
            bad.append(str(r.tag))
    return bad


READ_COLUMNS: Tuple[str, ...] = (
    'tag', 'arm', 'dose', 'base', 'set', 'role', 'fill', 'rescale', 'panel', 'wiring', 'apl_factor', 'thr_factor',
    'at_bound_thr', 'at_bound_apl', 'hold_n_sims', 'rate_on', 'frac_on_target', 'rate_off', 'frac_off_target', 'n_set',
    'set_rate_on', 'rest_rate_on', 'set_weight_share', 'set_weight_share_base', 'wAPLKC_sum_ratio', 'host', 'lane')


def reads_rows(reads: pd.DataFrame, names: Sequence[str]) -> pd.DataFrame:
    """Every read of `names` (the ruling: each read's hold's APL factor and the set's and the rest's response rates
    with APL on), READ_COLUMNS, in the planned order."""
    tags = [t for v in names for t in planned_tags(v)]
    if not len(reads):
        return pd.DataFrame(columns=list(READ_COLUMNS))
    x = reads.set_index('tag').reindex(tags).reset_index()
    return x[[c for c in READ_COLUMNS if c in x.columns]]


def failed_wirings(tags: Sequence[str]) -> set:
    """The wirings of read tags ('<arm>_x<dose>_<panel>_<wiring>')."""
    return {str(t).rsplit('_', 1)[1] for t in tags}


_BASE_OFF: Dict[Tuple[str, str, str], Dict[str, pd.DataFrame]] = {}


def base_off(base: str, panel: str, wiring: str) -> Dict[str, pd.DataFrame]:
    """The base's start run's APL-off spike counts and responses (the read module's `start_of`), cached."""
    k = (base, panel, wiring)
    if k not in _BASE_OFF:
        _, run = M.start_of(base, wiring, panel)
        _BASE_OFF[k] = {x: run.conditions['off'][x] for x in ('spike_counts', 'responses')}
    return _BASE_OFF[k]


def apl_off_check(v: str, rows: pd.DataFrame) -> dict:
    """APL off, the base's (the entry: the arms change APL's weights only; E161's and E164's check): every read of the
    variant has a threshold factor of exactly 1, and its saved APL-off spike counts and responses differ in 0 entries
    from its base's start run on that panel and wiring."""
    from kcq import stage_readings as R
    E161 = M._e161()
    arm, d = parse_variant(v)
    base = M.ARMS[arm].base
    fails, n = [], 0
    for r in rows.itertuples():
        tag = str(r.tag)
        try:
            run = R.load_step3_run(tag, dirs=M.read_dirs())
        except FileNotFoundError:
            fails.append(dict(tag=tag, why='run missing'))
            continue
        n += 1
        if float(r.thr_factor) != 1.0:
            fails.append(dict(tag=tag, why=f'threshold factor {float(r.thr_factor)!r}'))
        ref = base_off(base, str(r.panel), str(r.wiring))
        diff = {x: E161._differ(run.conditions['off'][x], ref[x]) for x in ('spike_counts', 'responses')}
        if any(v_ != 0 for v_ in diff.values()):
            fails.append(dict(tag=tag, why=f"APL off differs from the base's: {diff}"))
    return dict(apl_off_is_base=not fails and n > 0, n_reads=n, failures=fails)


def hold_summary(rows: pd.DataFrame) -> dict:
    """The hold's APL factor over a variant's reads (mean, least, largest), and on megamat the set's and the rest's
    APL-on response rates (means over the wirings) and the set's share of APL->KC's weight."""
    m = rows[rows.panel.astype(str) == 'megamat'] if len(rows) else rows
    out = dict(apl_factor_mean=float(rows.apl_factor.mean()) if len(rows) else np.nan,
               apl_factor_min=float(rows.apl_factor.min()) if len(rows) else np.nan,
               apl_factor_max=float(rows.apl_factor.max()) if len(rows) else np.nan,
               n_set_mean=float(m.n_set.mean()) if len(m) else np.nan,
               set_rate_on=float(m.set_rate_on.mean()) if len(m) else np.nan,
               rest_rate_on=float(m.rest_rate_on.mean()) if len(m) else np.nan,
               set_weight_share=float(m.set_weight_share.mean()) if len(m) else np.nan,
               set_weight_share_base=float(m.set_weight_share_base.mean()) if len(m) else np.nan,
               apl_factor_megamat=float(m.apl_factor.mean()) if len(m) else np.nan)
    return out


# ---------------------------------------------------------------------------
# reading the values (no simulation)

def raw_coresponse(run, reading: str, wiring: str) -> dict:
    """E160's second reading of a run at a soma reading (two or more spikes, no curve, no noise; E160's `model_stats`
    under SECOND_READING): the co-response, its error against the flies of record and the response rate."""
    from experiments import E160_coresponders as E160
    try:
        row, _ = E160.model_stats(E160.model_values(run, reading, wiring, second=True), reading, E160.SECOND_READING)
    except (KeyError, ValueError) as e:
        return dict(value=np.nan, error=np.nan, rate=np.nan, why=f'{type(e).__name__}: {e}')
    return dict(value=float(row['co_response']), error=float(row['error']), rate=float(row['rate']))


def co_run(F, name: str, panel: str, wiring: str) -> Tuple[Optional[object], str]:
    """The run a name's co-response is read from on a panel and wiring, with where it came from (APPLIED
    'base_coresponse'): its read (E136's `load_read`, 'read'); else, for a base on megamat, the run E136's
    `score_megamat` reads there (`megamat_runs`; 'megamat_runs: <its tag>'), which for A1 on its S wirings is its fit's
    best evaluation, the start of the arms on A1 (`M.start_of`); (None, '') without either."""
    run = F.load_read(F.ReadPoint(name, panel, wiring, None))
    if run is not None:
        return run, 'read'
    if name in BASE_NAMES.values() and panel == F.PANEL:
        runs = F.megamat_runs(name, [wiring], None)
        if runs:
            r = runs[wiring]
            return r, f"megamat_runs: {(getattr(r, 'info', None) or {}).get('tag', '')}"
    return None, ''


def base_co_rows(co: pd.DataFrame, bases: Sequence[str]) -> Dict[str, Dict[str, int]]:
    """Per base, its number of co-response rows at each reading of E161's CO_READINGS on its panels (`panels_of`)."""
    out = {}
    for b in bases:
        pans = panels_of(b)
        out[b] = {r: int(((co.name == b) & (co.reading == r)).sum()) if len(co) else 0
                  for r, p in M._e161().CO_READINGS.items() if p in pans}
    return out


def require_base_co(rows: Mapping[str, Mapping[str, int]], vals: Mapping) -> None:
    """The guard (APPLIED 'base_coresponse'): RuntimeError where a base has fewer co-response rows at a reading
    (`base_co_rows`) than the wirings its megamat values are read on."""
    short = {f'{b}/{r}': f"{n} of {len(vals['mega'].get(b) or {})}" for b, x in rows.items() for r, n in x.items()
             if n < len(vals['mega'].get(b) or {})}
    if short:
        raise RuntimeError(f"a base's co-response is read on fewer wirings than its megamat values: {short}")


def read_values(F, names: Sequence[str], stages: Sequence[str], log: Callable = print) -> Tuple[dict, dict]:
    """Every name's values through E136's score functions (registered first, `register`), name by name with its runs
    cached while it is read: the megamat stages per wiring on the eight wirings against all flies ('mega', and on every
    view 'guard') and on T against the held-out half ('mega_T', 'guard_T'); the held-out panels' KC somata on the
    measure and on every view ('pv', 'g_pv'; E136's `score_panels`); the APL16 rows (E136's `apl16_rows`: E67's
    statistics on raw counts, the realism bands) with their flags ('flags') and E139's `apl_effect_parts` ('parts');
    the co-response at E161's readings (E161's `coresponse`, of record and at matched response rates) and on raw counts
    (`raw_coresponse`), each from `co_run`'s run, the runs not read named per name, reading and wiring
    ('co_sources'). Returns (values, rows)."""
    from experiments import E139_normalization_ladder as E139
    from kcq import stage_readings as R
    E161 = M._e161()
    fc = R.FlyCache()
    vals = dict(mega={}, guard={}, mega_T={}, guard_T={}, pv={}, g_pv={}, flags={}, parts={}, co_sources={})
    rows = dict(megamat=[], panels=[], panels_all_views=[], apl16=[], apl_effect=[], co=[], co_raw=[])
    try:
        for v in names:
            t0 = time.time()
            _CACHE.clear()
            _CACHING['on'] = True
            pans = panels_of(v)
            for half, ws, mk, gk in ((None, F.WIRINGS, 'mega', 'guard'), ('held', F.T_WIRINGS, 'mega_T', 'guard_T')):
                sc = F.score_megamat(v, stages, half, ws)
                if sc is None:
                    continue
                vals[mk][v] = F.megamat_values(sc, stages, ws)
                base = dict(name=v, half=half or 'all', n_wirings=len(ws))
                rows['megamat'] += [dict(base, wiring=w, **x) for w, x in vals[mk][v].items()]
                if half is None:
                    for lab, ws_ in (('mean_S', F.S_WIRINGS), ('mean_T', F.T_WIRINGS), ('mean', F.WIRINGS)):
                        rows['megamat'].append(dict(base, wiring=lab, **pd.DataFrame(
                            [vals[mk][v][w] for w in ws_]).mean().to_dict()))
                else:
                    rows['megamat'].append(dict(base, wiring='mean', **pd.DataFrame(
                        [vals[mk][v][w] for w in ws]).mean().to_dict()))
                rows['megamat'].append(dict(base, wiring='common', stage=sc['stage_error'],
                                            downstream=sc.get('stage_error_downstream', np.nan),
                                            **{s: sc[f'{s}_error'] for s in stages}))
                gs = F.score_megamat(v, stages, half, ws, views=None)
                if gs is not None:
                    vals[gk][v] = F.megamat_values(gs, stages, ws)
            if any(p != 'megamat' for p in pans):
                p = F.score_panels(v, flies=fc, wirings=F.WIRINGS)
                g = F.score_panels(v, flies=fc, views=None, wirings=F.WIRINGS)
            else:
                p = g = pd.DataFrame()
            for tab, key, store in ((p, 'panels', 'pv'), (g, 'panels_all_views', 'g_pv')):
                if len(tab):
                    rows[key].append(tab.rename(columns={'arm': 'name'}))
                vals[store][v] = F.panel_values(tab, v) if len(tab) else {k: {} for k in F.SCORED_PANELS}
            vals['flags'][v], vals['parts'][v] = {}, {}
            if 'apl16' in pans:
                a = F.apl16_rows(v)
                if len(a):
                    rows['apl16'].append(a.rename(columns={'arm': 'name'}))
                    vals['flags'][v] = F.realism_of(a)
                for w in F.WIRINGS:
                    run = F.load_read(F.ReadPoint(v, 'apl16', w, None))
                    if run is not None:
                        vals['parts'][v][w] = E139.apl_effect_parts(E139.run_outputs(run))
                        rows['apl_effect'].append(dict(name=v, wiring=w, **vals['parts'][v][w]))
            for reading, panel in E161.CO_READINGS.items():
                if panel not in pans:
                    continue
                for w in F.WIRINGS:
                    run, src = co_run(F, v, panel, w)
                    if run is None:
                        continue
                    if src != 'read':
                        vals['co_sources'].setdefault(v, {}).setdefault(reading, {})[w] = src
                    rows['co'].append(dict(E161.coresponse(run, reading, w), name=v, reading=reading, wiring=w))
                    rows['co_raw'].append(dict(raw_coresponse(run, reading, w), name=v, reading=reading, wiring=w))
            log(f'E171 score {v}: megamat on {len(vals["mega"].get(v, {}))} wirings, {time.time() - t0:.0f} s')
    finally:
        _CACHING['on'] = False
        _CACHE.clear()
    cat = lambda xs: pd.concat(xs, ignore_index=True, sort=False) if xs else pd.DataFrame()
    out_rows = dict(megamat=pd.DataFrame(rows['megamat']), panels=cat(rows['panels']),
                    panels_all_views=cat(rows['panels_all_views']), apl16=cat(rows['apl16']),
                    apl_effect=pd.DataFrame(rows['apl_effect']), co=pd.DataFrame(rows['co']),
                    co_raw=pd.DataFrame(rows['co_raw']))
    return vals, out_rows


def spreads_of(F, stages: Sequence[str], vals: Mapping) -> dict:
    """The bars: the family's SD over its eight wirings of the megamat values against E136's held-out half (on the
    measure, and on every view for the guard) and of each scored panel's KC error, as E161 and E164 set them, checked
    against E139's classes.json to 1e-9 (RuntimeError otherwise); the all-flies spreads beside."""
    held = F.megamat_values(F.score_megamat(F.FAMILY, stages, 'held', F.WIRINGS), stages, F.WIRINGS)
    g_held = F.megamat_values(F.score_megamat(F.FAMILY, stages, 'held', F.WIRINGS, views=None), stages, F.WIRINGS)

    def mega_spreads(v):
        return dict(stage=_sd(x['stage'] for x in v.values()), downstream=_sd(x['downstream'] for x in v.values()),
                    **{s: _sd(x[s] for x in v.values()) for s in stages})
    sp, g_sp = mega_spreads(held), mega_spreads(g_held)
    sp_all, g_sp_all = mega_spreads(vals['mega'][F.FAMILY]), mega_spreads(vals['guard'][F.FAMILY])
    for key in F.SCORED_PANELS:
        k = '/'.join(key)
        sp[k] = sp_all[k] = _sd(vals['pv'][F.FAMILY].get(key, {}).values())
        g_sp[k] = g_sp_all[k] = _sd(vals['g_pv'][F.FAMILY].get(key, {}).values())
    e139 = M._read_json(H.results_dir('E139_normalization_ladder') / 'classes.json')
    check = {}
    for mine, theirs, lab in ((sp, e139.get('spreads') or {}, 'measure'),
                              (g_sp, (e139.get('beside') or {}).get('spreads_all_views') or {}, 'guard')):
        for k, x in theirs.items():
            if k in mine:
                check[f'{lab}/{k}'] = abs(float(mine[k]) - float(x))
    bad = {k: d for k, d in check.items() if not d <= 1e-9}
    if bad or not check:
        raise RuntimeError(f"the bar's spreads differ from E139's classes.json by more than 1e-9: {bad or 'none read'}")
    return dict(spreads=sp, spreads_all_views=g_sp, spreads_all_flies=sp_all, spreads_all_flies_all_views=g_sp_all,
                bar_check_e139=check)


# ---------------------------------------------------------------------------
# the classes (pure where they can be; planted values in the tests)

def classify_against(F, v: str, base: str, stages: Sequence[str], vals: Mapping, spreads: Mapping[str, float],
                     g_spreads: Mapping[str, float], footing: str = 'all', realism: bool = True) -> dict:
    """E136's `classify` of `v` against `base` (the base's values in the family's place): on the eight wirings against
    all flies (`footing` 'all') or on T against the held-out half ('T'); without `realism`, with the realism flags left
    out (the class as scored, APPLIED 'cls_as_scored')."""
    mk, gk, ws = ('mega', 'guard', F.WIRINGS) if footing == 'all' else ('mega_T', 'guard_T', F.T_WIRINGS)

    def alias(d):
        return {v: d.get(v, {}), F.FAMILY: d.get(base, {})}
    guard = dict(mega=alias(vals[gk]), panels=alias(vals['g_pv']), spreads=g_spreads)
    flags = alias(vals['flags']) if realism else {v: {}, F.FAMILY: {}}
    rec = F.classify(v, stages, alias(vals[mk]), alias(vals['pv']), spreads, flags, {}, None, guard, wirings=ws)
    rec.update(base=base, footing=footing)
    return rec


FOOTINGS: Tuple[str, ...] = ('all', 'all_flies_spreads', 'T')


def footing_classes(F, v: str, base: str, stages: Sequence[str], vals: Mapping, sp: Mapping,
                    failed: Sequence[str] = (), apl_off_is_base: Optional[bool] = True, held: bool = True,
                    n_t: int = 0, realism: bool = True) -> Dict[str, dict]:
    """`classify_against` on the three footings (FOOTINGS: the eight wirings against all flies with the held-out-half
    bars, the same with the all-flies spreads, T against the held-out half), each 'no class' with a failed hold or APL
    off not the base's and 'not held' where the variant is not held (`n_t` of the T wirings failed); `sp` as
    `spreads_of` gives it; without `realism`, the classes as scored."""
    gates = {}
    for key, fo, s, g in (('all', 'all', sp['spreads'], sp['spreads_all_views']),
                          ('all_flies_spreads', 'all', sp['spreads_all_flies'], sp['spreads_all_flies_all_views']),
                          ('T', 'T', sp['spreads'], sp['spreads_all_views'])):
        c = classify_against(F, v, base, stages, vals, s, g, fo, realism=realism)
        if failed:
            c['reasons'].append('a hold fails: ' + ', '.join(failed))
            c['cls'] = 'no class'
        if apl_off_is_base is False:
            c['reasons'].append("APL off is not the base's")
            c['cls'] = 'no class'
        gates[key] = c
    if not held:
        for c in gates.values():
            c['reasons'].append(f'not held: holds fail on {n_t} of the T wirings')
            c['cls'] = 'not held'
    return gates


def near_tie_cause_of(classes: Sequence[str], as_scored: Sequence[str]) -> Optional[str]:
    """The cause of a near-tie between the footings (the score rulings' point 12): "the realism rule's wirings" where
    the three classes differ and the three classes as scored agree, 'the gate' where those differ too; None where the
    three classes agree."""
    if len(set(classes)) <= 1:
        return None
    return "the realism rule's wirings" if len(set(as_scored)) == 1 else 'the gate'


def free_scope_of(panels: Sequence[str], class_inputs: Sequence[str]) -> str:
    """"Free on the gate"'s scope (the score rulings' point 2): 'every panel' where every held-out panel of the class
    (`class_inputs`, the inputs of E136's HOLDS_PANELS) is read among `panels`, else the panels read ("megamat's
    readings" for an arm read on megamat alone)."""
    if set(class_inputs) <= set(panels):
        return 'every panel'
    return ' and '.join(f"{p}'s" for p in panels) + ' readings'


def free_near_tie_of(rec: Mapping) -> bool:
    """Whether "free on the gate" differs between the three footings (the score rulings' point 2)."""
    return bool(len({bool(rec.get(f'free_on_the_gate{k}')) for k in ('', '_all_flies_spreads', '_T')}) > 1)


def moves_of(co: pd.DataFrame, v: str, base: str, cc: Mapping, cm: Mapping) -> dict:
    """"Moves the co-response toward the flies" at megamat's somata from E161's `coresponse_classes` of record (`cc`)
    and at matched response rates (`cm`): None with its reason ('moves_why'), never False, where the base's wirings
    there differ from the variant's (the score rulings' edit 3); None where it is not read."""
    wv, wb = set(co_values(co, v, CO_READING, 'error')), set(co_values(co, base, CO_READING, 'error'))
    if wv != wb:
        return dict(moves_toward=None, moves_toward_matched=None,
                    moves_why=(f"the base's co-response wirings ({', '.join(sorted(wb)) or 'none'}) differ from the "
                               f"variant's ({', '.join(sorted(wv)) or 'none'})"))
    return dict(moves_toward=bool(cc[CO_READING].get('moves_toward')) if cc.get(CO_READING) else None,
                moves_toward_matched=bool(cm[CO_READING].get('moves_toward')) if cm.get(CO_READING) else None,
                moves_why='')


def free_on_the_gate(gate: Mapping, failed: Sequence[str]) -> Tuple[bool, List[str]]:
    """The entry's "free on the gate" on a class record (E136's `classify`): neither the megamat stage error nor a
    stage nor a held-out panel worse than its bar (APPLIED); never with a failed hold or an incomplete megamat reading.
    Returns (whether, what it failed on)."""
    why = []
    if failed:
        why.append('a failed hold: ' + ', '.join(failed))
    m = gate.get('megamat') or {}
    if not m.get('complete'):
        why.append('the megamat stage error is not read on every wiring')
    if m.get('worse_than_spread'):
        why.append('the megamat stage error rises by more than its bar')
    if gate.get('stage_worse'):
        why.append('a stage rises by more than its bar: ' + ', '.join(gate['stage_worse']))
    if gate.get('panel_worse'):
        why.append('a held-out panel is worse by more than its bar: ' + ', '.join(gate['panel_worse']))
    return not why, why


def co_values(co: pd.DataFrame, name: str, reading: str, col: str) -> Dict[str, float]:
    """A name's per-wiring values of one column of the co-response table at a reading."""
    if not len(co) or col not in co.columns:
        return {}
    a = co[(co.name == name) & (co.reading == reading)]
    return {str(r.wiring): float(getattr(r, col)) for r in a.itertuples()}


def reaches_of(co: pd.DataFrame, v: str, failed: Sequence[str] = (), n_wirings: int = 8, reach: float = REACH,
               on: int = CO_ON) -> dict:
    """"Reaches the flies" (APPLIED): per criterion, the wirings where |error| at megamat's somata is `reach` or less (a
    wiring in `failed` not inside), and whether they number `on` or more of `n_wirings` read; 'reaches' at both
    criteria; the flies' most atypical distance as read beside."""
    out = {}
    for crit, (col, fcol) in CRITERIA.items():
        e = co_values(co, v, CO_READING, col)
        inside = sorted(w for w, x in e.items() if abs(x) <= reach and w not in set(failed))
        fm = co_values(co, v, CO_READING, fcol)
        out[crit] = dict(n_inside=len(inside), n_wirings=len(e), wirings_inside=inside,
                         reaches=bool(len(e) == n_wirings and len(inside) >= on),
                         mean_abs_error=_mean(abs(x) for x in e.values()),
                         flies_max_error=float(max(fm.values())) if fm else np.nan)
    out['reaches'] = bool(out['record']['reaches'] and out['matched']['reaches'])
    out['same_wirings'] = bool(len(set(out['record']['wirings_inside']) & set(out['matched']['wirings_inside'])) >= on)
    return out


def overshoots_of(co: pd.DataFrame, v: str, n_wirings: int = 8, on: int = CO_ON) -> dict:
    """"Overshoots" (APPLIED): per reading of OVERSHOOT_READINGS and criterion, the mean signed error over the wirings
    against minus the most atypical fly's distance, and the wirings below it; 'overshoots' of record the mean at the
    criterion of record at any of the readings; beside six of eight wirings and matched response rates."""
    by = {}
    for reading in OVERSHOOT_READINGS:
        for crit, (col, fcol) in CRITERIA.items():
            e = co_values(co, v, reading, col)
            if not e:
                continue
            fm = co_values(co, v, reading, fcol)
            lim = float(max(fm.values())) if fm else np.nan
            below = sorted(w for w, x in e.items() if x < -lim)
            by[f'{reading}/{crit}'] = dict(mean_error=_mean(e.values()), flies_max_error=lim,
                                           mean_below=bool(_mean(e.values()) < -lim), n_below=len(below),
                                           n_wirings=len(e), six_of_eight=bool(len(e) == n_wirings
                                                                               and len(below) >= on))
    pick = lambda crit, key: [r for r, x in by.items() if r.endswith('/' + crit) and x[key]]
    return dict(by_reading=by, overshoots=bool(pick('record', 'mean_below')), at=pick('record', 'mean_below'),
                overshoots_six_of_eight=bool(pick('record', 'six_of_eight')),
                overshoots_matched=bool(pick('matched', 'mean_below')))


def specific_of(arm: Mapping[str, float], draws: Mapping[str, Mapping[str, float]], spread: float,
                n_wirings: int = 8, on: int = CO_ON) -> dict:
    """"Specific" (APPLIED): per wiring the arm's change minus the mean of the draws' changes there, on the wirings the
    arm and every draw are read on; 'specific' where it lies beyond `spread` either way on `on` or more of
    `n_wirings`; 'toward' where it lies below minus the spread on as many. `arm` and `draws`' values: per-wiring
    changes (failed holds left out)."""
    if not draws:
        return dict(specific=None, why='no draws at this dose on this base')
    ws = sorted(set(arm).intersection(*[set(d) for d in draws.values()]))
    diff = {w: float(arm[w] - np.mean([d[w] for d in draws.values()])) for w in ws}
    beyond = sorted(w for w, x in diff.items() if abs(x) > spread)
    toward = sorted(w for w, x in diff.items() if x < -spread)
    ok = len(ws) == n_wirings and np.isfinite(spread)
    return dict(diff=diff, spread=spread, n_wirings=len(ws), n_beyond=len(beyond), n_toward=len(toward),
                mean_diff=_mean(diff.values()), specific=bool(ok and len(beyond) >= on),
                specific_toward=bool(ok and len(toward) >= on))


def within_of(a: Mapping[str, float], f: Mapping[str, float], spread: float, n_wirings: int = 8,
              on: int = CO_ON) -> dict:
    """Per wiring, whether |a| lies within `spread` of |f| (two-sided) and whether it is no worse than |f| by more
    than `spread` (one-sided); each on `on` or more of `n_wirings`."""
    ws = sorted(set(a) & set(f))
    d = {w: abs(a[w]) - abs(f[w]) for w in ws}
    two = sorted(w for w, x in d.items() if abs(x) <= spread)
    one = sorted(w for w, x in d.items() if x <= spread)
    ok = len(ws) == n_wirings and np.isfinite(spread)
    return dict(n_wirings=len(ws), spread=spread, mean_diff=_mean(d.values()), n_within=len(two),
                n_not_worse=len(one), within=bool(ok and len(two) >= on), not_worse=bool(ok and len(one) >= on))


def soft_oracle_of(co: pd.DataFrame, kx: Sequence[str], family: str, spreads: Mapping[str, float]) -> dict:
    """"A soft oracle" (APPLIED): for each K-X variant in `kx`, at SOFT_READINGS and both criteria, `within_of` its
    |error| against the family's with the family's spread there (`spreads`: '<reading>/<criterion>'); of record where
    a variant is within at the criterion of record at both readings; the one-sided reading and matched response rates
    beside."""
    by = {}
    for v in kx:
        rec = {}
        for reading in SOFT_READINGS:
            for crit, (col, _) in CRITERIA.items():
                rec[f'{reading}/{crit}'] = within_of(co_values(co, v, reading, col), co_values(co, family, reading, col),
                                                     spreads.get(f'{reading}/{crit}', np.nan))
        both = lambda crit, key: all(rec[f'{r}/{crit}'][key] for r in SOFT_READINGS)
        rec.update(of_record=both('record', 'within'), one_sided=both('record', 'not_worse'),
                   matched=both('matched', 'within'), matched_one_sided=both('matched', 'not_worse'))
        by[v] = rec
    pick = lambda key: bool(by) and any(x[key] for x in by.values())
    return dict(by_variant=by, soft_oracle=pick('of_record'), one_sided=pick('one_sided'), matched=pick('matched'),
                matched_one_sided=pick('matched_one_sided'),
                near_tie=bool(len({pick(k) for k in ('of_record', 'one_sided', 'matched', 'matched_one_sided')}) > 1))


def co_spreads(co: pd.DataFrame, name: str) -> Dict[str, float]:
    """A name's spread of |error| over its wirings (SD, ddof 1) at each reading and criterion ('<reading>/<crit>')."""
    out = {}
    if not len(co):
        return out
    for reading in co.reading.unique():
        for crit, (col, _) in CRITERIA.items():
            e = co_values(co, name, str(reading), col)
            if e:
                out[f'{reading}/{crit}'] = _sd(abs(x) for x in e.values())
    return out


def versus(F, a: Mapping[str, float], b: Mapping[str, float], bar: float) -> dict:
    """E136's `compare` of `a` against `b` (per wiring) on the eight wirings against a bar: the mean difference, whether
    it is within the bar in absolute value, and whether `a` is lower than `b` by more than the bar."""
    c = F.compare(a, b, bar, F.WIRINGS)
    if not c.get('complete'):
        return dict(complete=False, n=c.get('n'))
    return dict(complete=True, change=c['change'], bar=bar, within=bool(abs(c['change']) < bar),
                lower_beyond=bool(c['change'] < -bar), higher_beyond=bool(c['change'] > bar))


def pair_readings(F, a: str, b: str, stages: Sequence[str], vals: Mapping, co: pd.DataFrame, apl: pd.DataFrame,
                  spreads: Mapping[str, float], co_sp: Mapping[str, float], extra_bars: Mapping[str, float]) -> dict:
    """`a` against `b` on every reading with a bar (`versus`): the megamat stage error and each stage (the class's
    bars), each scored panel, the co-response's |error| at each reading of record (the family's spread), and
    EXTRA_READINGS on the APL16 reads (`extra_bars`)."""
    out = {}
    ma, mb = vals['mega'].get(a, {}), vals['mega'].get(b, {})
    for k in ('stage', *stages):
        out[f'megamat/{k}'] = versus(F, {w: x[k] for w, x in ma.items()}, {w: x[k] for w, x in mb.items()}, spreads[k])
    for key in F.SCORED_PANELS:
        k = '/'.join(key)
        out[f'panel/{k}'] = versus(F, vals['pv'].get(a, {}).get(key, {}), vals['pv'].get(b, {}).get(key, {}),
                                   spreads.get(k, np.nan))
    for reading in M._e161().CO_READINGS:
        ea = {w: abs(x) for w, x in co_values(co, a, reading, 'error').items()}
        eb = {w: abs(x) for w, x in co_values(co, b, reading, 'error').items()}
        out[f'co/{reading}'] = versus(F, ea, eb, co_sp.get(f'{reading}/record', np.nan))
    for k, way in EXTRA_READINGS.items():
        xa, xb = _apl_values(apl, vals, a, k), _apl_values(apl, vals, b, k)
        if way == 'higher':
            xa, xb = {w: -x for w, x in xa.items()}, {w: -x for w, x in xb.items()}
        rec = dict(versus(F, xa, xb, extra_bars.get(k, np.nan)), better='higher' if way == 'higher' else 'lower')
        # the change in the reading's own direction (a minus b), beside the one compared (sign turned where higher is
        # better, so that 'lower_beyond' is always 'a is better')
        rec['change_a_minus_b'] = (-rec['change'] if way == 'higher' else rec['change']) if rec.get('complete') \
            else None
        out[f'apl16/{k}'] = rec
    return out


def _apl_values(apl: pd.DataFrame, vals: Mapping, name: str, key: str) -> Dict[str, float]:
    """Per wiring an APL16 reading: a column of E136's `apl16_rows` or ('cal_<target>_<stat>') E139's calibrated
    parts."""
    if key.startswith('cal_'):
        k = key[4:]
        return {w: float(p[k]) for w, p in (vals['parts'].get(name) or {}).items() if k in p}
    if not len(apl) or key not in apl.columns:
        return {}
    a = apl[apl.name == name]
    return {str(r.wiring): float(getattr(r, key)) for r in a.itertuples()}


def extra_bars_of(apl: pd.DataFrame, vals: Mapping, family: str) -> Dict[str, float]:
    """EXTRA_READINGS' bars: the family's SD over its eight wirings (OPEN_POINTS 7)."""
    return {k: _sd(_apl_values(apl, vals, family, k).values()) for k in EXTRA_READINGS}


def redundant_of(readings: Mapping[str, Mapping], stages: Sequence[str], holds_panels: Sequence[str]) -> dict:
    """"Redundant under the oracle" (APPLIED) from F-N against K-N at x1000 (`pair_readings`): within the bar on the
    megamat stage error, every stage, every held-out panel of the class and the co-response at megamat's somata; 'on
    megamat' without the panels and 'with the APL16 panel' (the APL16 panels alone added) beside."""
    meg = ['megamat/stage', *(f'megamat/{s}' for s in stages), f'co/{CO_READING}']
    pans = [f'panel/{k}' for k in holds_panels]
    ok = lambda keys: all(readings.get(k, {}).get('within') for k in keys)
    miss = [k for k in meg + pans if not readings.get(k, {}).get('complete')]
    return dict(redundant=bool(ok(meg + pans)) if not miss else None, on_megamat=bool(ok(meg)),
                with_apl16=bool(ok(meg + [p for p in pans if p.startswith('panel/apl16')])),
                differ_on=[k for k in meg + pans if readings.get(k, {}).get('complete')
                           and not readings[k].get('within')], missing=miss)


def adds_beyond_of(readings: Mapping[str, Mapping]) -> dict:
    """"Adds beyond the oracle" (APPLIED): the readings on which F-N is better than K-N by more than the bar (its
    `pair_readings`' 'lower_beyond', which is 'higher' for the readings where higher is better)."""
    by = [k for k, x in readings.items() if x.get('complete') and x.get('lower_beyond')]
    return dict(adds_beyond=bool(by), readings=by)


def letter_of(doses: Mapping[float, Mapping], identity_exact: bool, reading: str = 'record') -> dict:
    """The outcome on F-N (APPLIED), from its doses' records: 'held', 'holds_failed', 'apl_off_is_base', 'reaches',
    and per reading ('record', 'matched', 'all_flies_spreads', 'T', 'inside_bands') its 'free' and 'moves' keys
    ('free_on_the_gate<suffix>', 'moves_toward<suffix>'); 'inside_bands' counts only the doses inside the realism
    bands. Returns dict(letter, why, counted, carrying)."""
    fk, mk = {'record': ('free_on_the_gate', 'moves_toward'),
              'matched': ('free_on_the_gate', 'moves_toward_matched'),
              'all_flies_spreads': ('free_on_the_gate_all_flies_spreads', 'moves_toward'),
              'T': ('free_on_the_gate_T', 'moves_toward'),
              'inside_bands': ('free_on_the_gate', 'moves_toward')}[reading]
    have = sorted(doses)
    held = [d for d in have if doses[d].get('held')]
    counted = [d for d in held if not doses[d].get('holds_failed') and doses[d].get('apl_off_is_base') is not False]
    if reading == 'inside_bands':
        counted = [d for d in counted if doses[d].get('inside_bands')]
    rec = dict(reading=reading, doses=have, held=held, counted=counted, carrying=[])
    if any(doses[d].get('cls') == 'reads missing' for d in have):
        return dict(rec, letter=None, why='reads missing')
    if not identity_exact:
        return dict(rec, letter='z', why="part I's identity is not exact")
    if have and not held:
        return dict(rec, letter='z', why='every dose is not held (its holds fail on two or more T wirings)')
    if not counted:
        return dict(rec, letter=None, why='no dose is counted: no letter, a planner is asked')
    reach = [d for d in counted if doses[d].get('reaches')]
    free = [d for d in reach if doses[d].get(fk)]
    moves = [d for d in counted if doses[d].get(mk)]
    if free:
        return dict(rec, letter='a', why='', carrying=free)
    if reach:
        return dict(rec, letter='b', why='', carrying=reach)
    if moves:
        return dict(rec, letter='c', why='', carrying=moves)
    return dict(rec, letter='d', why='')


def price_of(doses: Mapping[float, Mapping]) -> dict:
    """"The price" (APPLIED) of one arm from its doses' records ('counted', 'reaches', 'megamat_change',
    'soma_change', 'apl_factor_mean', 'stage_base', 'stage'): at the weakest counted dose that reaches the flies;
    an upper bound where that dose is the arm's largest and the dose below it does not reach."""
    ds = sorted(doses)
    reach = [d for d in ds if doses[d].get('counted') and doses[d].get('reaches')]
    if not reach:
        return dict(dose=None, price=None, why='no counted dose reaches the flies', yardsticks=YARDSTICKS)
    d = reach[0]
    r = doses[d]
    i = ds.index(d)
    upper = bool(d == ds[-1] and i > 0 and not doses[ds[i - 1]].get('reaches'))
    return dict(dose=d, price=r.get('megamat_change'), soma_change=r.get('soma_change'),
                apl_factor_mean=r.get('apl_factor_mean'), stage=r.get('stage'), stage_base=r.get('stage_base'),
                upper_bound=upper, yardsticks=YARDSTICKS,
                why=('an upper bound on the least price on this route: the dose below does not reach' if upper else ''))


def ceiling_of(doses: Mapping[float, Mapping]) -> dict:
    """"The ceiling" (APPLIED) of one arm: the co-response at megamat's somata at its largest dose, and at its largest
    dose inside the realism bands (None where its APL16 reads are not read); beside, 'least' (APPLIED 'descriptions':
    a description, not a ceiling): the dose with the least |error| of record over the arm's doses read, with its bands
    ('inside', 'flagged' or 'not read')."""
    ds = sorted(doses)
    pick = lambda d: None if d is None else dict(dose=d, **{k: doses[d].get(k) for k in (
        'co_value', 'co_abs_error', 'co_abs_error_matched', 'n_inside', 'n_inside_matched', 'reaches')})
    inside = [d for d in ds if doses[d].get('inside_bands')]
    read = any(doses[d].get('inside_bands') is not None for d in ds)
    fin = [d for d in ds if doses[d].get('co_abs_error') is not None and np.isfinite(doses[d]['co_abs_error'])]
    least = None
    if fin:
        d = min(fin, key=lambda x: doses[x]['co_abs_error'])
        ib = doses[d].get('inside_bands')
        least = dict(pick(d), bands='not read' if ib is None else ('inside' if ib else 'flagged'))
    return dict(largest=pick(ds[-1]) if ds else None, largest_inside_bands=pick(inside[-1]) if inside else None,
                realism_read=read, least=least)


# ---------------------------------------------------------------------------
# the score identity

def _num(x) -> float:
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def value_rows(vals: Mapping, co: pd.DataFrame) -> pd.DataFrame:
    """The bases' per-wiring values through this path against their tables of record: the family and K0 against
    E161's score_megamat.csv (half 'all'), score_panels.csv and score_coresponse.csv; the fit's start (F_inhadd1000) and
    A1 against E139's score_megamat.csv (half 'all'). The difference should be 0."""
    rows = []

    def add(name, what, w, got, want, table):
        rows.append(dict(name=name, statistic=what, wiring=w, score_path=got, table_value=want,
                         diff=(got - want) if np.isfinite(got) and np.isfinite(want) else np.nan, table=table))
    d161, d139 = H.results_dir('E161_kc_specific_gains'), H.results_dir('E139_normalization_ladder')
    m161, p161 = pd.read_csv(d161 / 'score_megamat.csv'), pd.read_csv(d161 / 'score_panels.csv')
    c161, m139 = pd.read_csv(d161 / 'score_coresponse.csv'), pd.read_csv(d139 / 'score_megamat.csv')
    for name, mt, col, table in (('family', m161, 'arm', 'E161 score_megamat.csv'),
                                 ('K0', m161, 'arm', 'E161 score_megamat.csv'),
                                 ('F_inhadd1000', m139, 'variant', 'E139 score_megamat.csv'),
                                 ('A1', m139, 'variant', 'E139 score_megamat.csv')):
        for w, x in (vals['mega'].get(name) or {}).items():
            m = mt[(mt[col] == name) & (mt.half == 'all') & (mt.wiring.astype(str) == w)]
            for k, got in x.items():
                if k == 'downstream' or '_split_' in k:
                    continue
                add(name, f'megamat/{k}', w, float(got), _num(m.iloc[-1][k]) if len(m) and k in m.columns else np.nan,
                    table)
    for name in ('family', 'K0'):
        for key, per in (vals['pv'].get(name) or {}).items():
            inp, pan, cond = key
            for w, got in per.items():
                p = p161[(p161.arm == name) & (p161.input == inp) & (p161.panel == pan) & (p161.condition == cond)
                         & (p161.wiring.astype(str) == w)]
                add(name, 'panel/' + '/'.join(key), w, float(got), _num(p.iloc[-1]['error']) if len(p) else np.nan,
                    'E161 score_panels.csv')
        a = co[co.name == name] if len(co) else co
        for r in a.itertuples():
            c = c161[(c161.name == name) & (c161.reading == r.reading) & (c161.wiring.astype(str) == str(r.wiring))]
            for k in ('value', 'error', 'matched_value', 'matched_error'):
                add(name, f'co/{r.reading}/{k}', str(r.wiring), float(getattr(r, k)),
                    _num(c.iloc[-1][k]) if len(c) else np.nan, 'E161 score_coresponse.csv')
    return pd.DataFrame(rows)


def quoted_values(vals: Mapping, co: pd.DataFrame, spreads: Mapping[str, float]) -> Dict[str, float]:
    """The values through this path that the entry's quoted numbers (QUOTED) round: means over the eight wirings (the
    co-response's errors as means of |error|), the family's range of the megamat stage error, the family's co-response
    spreads (`co_spreads`), the flies' most atypical distance at megamat's somata, the bars."""
    out = {}
    for name in ('family', 'K0'):
        st = [x['stage'] for x in (vals['mega'].get(name) or {}).values()]
        out[f'{name}/megamat_stage_error'] = _mean(st)
        if name == 'family':
            out['family/megamat_stage_error_min'] = float(min(st)) if st else np.nan
            out['family/megamat_stage_error_max'] = float(max(st)) if st else np.nan
        for reading in ('megamat/kc_soma', 'validation2/k', 'apl16/on'):
            out[f'{name}/co/{reading}'] = _mean(co_values(co, name, reading, 'value').values())
        out[f'{name}/co_error/megamat/kc_soma'] = _mean(abs(x) for x in co_values(co, name, CO_READING, 'error').values())
        out[f'{name}/co_matched_error/megamat/kc_soma'] = _mean(
            abs(x) for x in co_values(co, name, CO_READING, 'matched_error').values())
    sp = co_spreads(co, 'family')
    for reading in SOFT_READINGS:
        out[f'co_spread/{reading}'] = sp.get(f'{reading}/record', np.nan)
        out[f'co_spread_matched/{reading}'] = sp.get(f'{reading}/matched', np.nan)
    fm = co_values(co, 'family', CO_READING, 'flies_max_error')
    out['flies_max_error/megamat/kc_soma'] = float(max(fm.values())) if fm else np.nan
    for key, per in (vals['pv'].get('family') or {}).items():
        out['family/panel/' + '/'.join(key)] = _mean(per.values())
    for k in ('stage', 'pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma', 'validation2/validation2/on',
              'mixtures/cmix/on', 'apl16/apl16/on', 'apl16/apl16/off'):
        out[f'bar/{k}'] = float(spreads.get(k, np.nan))
    return out


def quoted_checks(got: Mapping[str, float], quoted: Mapping[str, Tuple[float, int]] = QUOTED) -> List[dict]:
    """Each quoted number against the value through this path: 'agrees' where the value rounds to it at its decimals."""
    out = []
    for k, (q, dp) in quoted.items():
        x = got.get(k, np.nan)
        ok = bool(np.isfinite(x) and abs(x - q) <= 0.5 * 10 ** -dp + 1e-12)
        out.append(dict(statistic=k, quoted=q, decimals=dp, score_path=x, agrees=ok))
    return out


def k0_classes(F, stages: Sequence[str], vals: Mapping, co: pd.DataFrame, spreads: Mapping[str, float],
               g_spreads: Mapping[str, float], spreads_all: Mapping[str, float],
               g_spreads_all: Mapping[str, float]) -> dict:
    """K0 against the family through this path's classes (`classify_against`, E161's `coresponse_classes`) beside its
    classes of record in E161's classes.json."""
    E161 = M._e161()
    c8 = classify_against(F, 'K0', 'family', stages, vals, spreads, g_spreads)
    b8 = classify_against(F, 'K0', 'family', stages, vals, spreads_all, g_spreads_all)
    cc = E161.coresponse_classes(co, 'K0', 'family', (), wirings=F.WIRINGS)
    cm = E161.coresponse_classes(co, 'K0', 'family', (), value='matched_error', flies='matched_flies_max_error',
                                 wirings=F.WIRINGS)
    got = dict(cls=c8['cls'], cls_all_flies_spreads=b8['cls'],
               moves_toward=bool((cc.get(CO_READING) or {}).get('moves_toward')),
               moves_toward_matched=bool((cm.get(CO_READING) or {}).get('moves_toward')))
    rec = ((M._read_json(H.results_dir('E161_kc_specific_gains') / 'classes.json').get('classes') or {}).get('K0') or {})
    want = {k: rec.get(k) for k in got}
    return dict(score_path=got, record=want, agree=bool(got == want), megamat_change=(c8.get('megamat') or {}).get(
        'change'))


def score_identity_of(F, stages: Sequence[str], vals: Mapping, co: pd.DataFrame, sp: Mapping) -> dict:
    """The score identity: the bases' values against their tables (`value_rows`, every difference within VALUE_TOL),
    K0's classes against E161's (`k0_classes`), the bars against E139's (`spreads_of`, already checked to 1e-9) and the
    entry's quoted numbers (`quoted_checks`). 'passes' where all agree."""
    vr = value_rows(vals, co)
    d = vr['diff'].abs() if len(vr) else pd.Series(dtype=float)
    missing = vr[vr['diff'].isna()] if len(vr) else vr
    k0 = k0_classes(F, stages, vals, co, sp['spreads'], sp['spreads_all_views'], sp['spreads_all_flies'],
                    sp['spreads_all_flies_all_views'])
    q = quoted_checks(quoted_values(vals, co, sp['spreads']))
    values_ok = bool(len(vr) and d.notna().all() and (d <= VALUE_TOL).all())
    rec = dict(values=dict(n=int(len(vr)), n_compared=int(d.notna().sum()), n_missing=int(len(missing)),
                           max_abs_diff=float(d.max()) if d.notna().any() else None, tol=VALUE_TOL,
                           within_tol=values_ok,
                           by_name={n: int((vr.name == n).sum()) for n in vr.name.unique()} if len(vr) else {}),
               k0=k0, bars=dict(max_abs_diff_e139=float(max(sp['bar_check_e139'].values())),
                                n=len(sp['bar_check_e139'])),
               quoted=q, quoted_agree=bool(all(x['agrees'] for x in q)))
    rec['passes'] = bool(values_ok and k0['agree'] and rec['quoted_agree'])
    return dict(rec, value_rows=vr)


# ---------------------------------------------------------------------------
# the score

def stages_read(F) -> Tuple[str, ...]:
    """The stages the score reads (E136's `stage_classes_on_measure` on the measure in force, written to
    stage_classes.json); RuntimeError if a stage is not readable."""
    cl = F.stage_classes_on_measure(F.MEASURES[F.MEASURE])
    M._write_json(results_dir() / 'stage_classes.json', dict(measure=F.MEASURE, classes=cl, time=M._now(),
                                                             host=M._host(), **M._commits()))
    bad = [s for s in F.LOSS_STAGES if cl[s]['cls'] in ('not readable', 'not scored')]
    if bad:
        raise RuntimeError(f'on the measure {F.MEASURE!r} the stages {bad} are not readable: {cl}')
    return tuple(F.LOSS_STAGES)


def least_rate_rho_on(a: pd.DataFrame) -> dict:
    """The least response rate ρ with APL on over a name's APL16 rows (E136's `apl16_rows`), with its wiring (APPLIED
    'descriptions'); {} without the column or rows."""
    if not len(a) or 'rate_rho_on' not in a:
        return {}
    x = a['rate_rho_on'].astype(float)
    if not x.notna().any():
        return {}
    i = x.idxmin()
    return dict(rate_rho_on_min=float(x[i]), rate_rho_on_min_wiring=str(a.loc[i, 'wiring']))


def per_wiring_change(vals: Mapping, v: str, base: str, key: str) -> Dict[str, float]:
    a, b = vals['mega'].get(v, {}), vals['mega'].get(base, {})
    return {w: float(a[w][key] - b[w][key]) for w in a if w in b}


def variant_record(F, v: str, stages: Sequence[str], vals: Mapping, co: pd.DataFrame, co_raw: pd.DataFrame,
                   apl: pd.DataFrame, reads: pd.DataFrame, sp: Mapping) -> dict:
    """One variant's classes against its base (APPLIED): the gate (three footings), the holds, APL off, the
    co-response classes, "reaches", "overshoots", "free on the gate" (and E161's form beside), the hold's summary, the
    realism and the APL effect."""
    E161 = M._e161()
    arm, dose = parse_variant(v)
    spec = M.ARMS[arm]
    base = base_name(v)
    rows = variant_rows(v, reads)
    st = read_status(v, reads)
    rec = dict(variant=v, arm=arm, dose=dose, base=base, base_code=spec.base, set=spec.set, role=spec.role,
               panels=list(spec.panels), fill=spec.fill, rescale=spec.rescale, **{k: st[k] for k in (
                   'n_done', 'n_planned')}, **hold_summary(rows))
    if st['missing'] or len(vals['mega'].get(v, {})) < len(F.WIRINGS) or len(vals['mega'].get(base, {})) < len(
            F.WIRINGS):
        rec.update(cls='reads missing', missing=st['missing'], counted=False)
        return rec
    failed = holds_failed(rows, F.HOLD_TOL)
    fw = failed_wirings(failed)
    n_t = len(fw & set(F.T_WIRINGS))
    rec.update(holds_failed=failed, failed_wirings=sorted(fw), held=bool(n_t < len(F.T_WIRINGS) / 2))
    off = apl_off_check(v, rows)
    rec.update(apl_off=off, apl_off_is_base=off['apl_off_is_base'])
    kw = dict(failed=failed, apl_off_is_base=off['apl_off_is_base'], held=rec['held'], n_t=n_t)
    gates = footing_classes(F, v, base, stages, vals, sp, **kw)
    scored = footing_classes(F, v, base, stages, vals, sp, realism=False, **kw)
    rec.update(gate=gates['all'], cls=gates['all']['cls'], cls_all_flies_spreads=gates['all_flies_spreads']['cls'],
               cls_T=gates['T']['cls'], gate_all_flies_spreads=gates['all_flies_spreads'], gate_T=gates['T'],
               cls_as_scored=scored['all']['cls'], cls_as_scored_all_flies_spreads=scored['all_flies_spreads']['cls'],
               cls_as_scored_T=scored['T']['cls'])
    if spec.rescale != M.RESCALE:
        # the planner's ruling 3: F-Nsum is described beside, with no class and no letter
        rec.update(cls_read=rec['cls'], cls=NO_CLASS_BESIDE, cls_all_flies_spreads=NO_CLASS_BESIDE,
                   cls_T=NO_CLASS_BESIDE, cls_as_scored=NO_CLASS_BESIDE,
                   cls_as_scored_all_flies_spreads=NO_CLASS_BESIDE, cls_as_scored_T=NO_CLASS_BESIDE)
    rec['near_tie'] = bool(len({rec['cls'], rec['cls_all_flies_spreads'], rec['cls_T']}) > 1)
    rec['near_tie_cause'] = near_tie_cause_of(
        [rec[f'cls{k}'] for k in ('', '_all_flies_spreads', '_T')],
        [rec[f'cls_as_scored{k}'] for k in ('', '_all_flies_spreads', '_T')])
    worse = (['megamat stage error'] if (gates['all']['megamat'] or {}).get('worse_than_spread') else []) \
        + list(gates['all'].get('stage_worse') or [])
    # the ruling: a stage's rise that follows the hold's factor is named with the factor beside (no class changes)
    rec['rises_with_factor'] = dict(rises=worse, apl_factor_mean=rec['apl_factor_mean'],
                                    apl_factor_min=rec['apl_factor_min'], apl_factor_max=rec['apl_factor_max'],
                                    named=bool(worse and rec['apl_factor_mean'] < 1.0)) if worse else {}
    m = gates['all']['megamat']
    rec.update(megamat_change=m.get('change'), stage=m.get('arm'), stage_base=m.get('ref'),
               megamat_change_T=(gates['T']['megamat'] or {}).get('change'),
               soma_change=(gates['all']['stages'].get('kc_soma') or {}).get('change'),
               claw_change=(gates['all']['stages'].get('kc_claw') or {}).get('change'))
    cc = E161.coresponse_classes(co, v, base, fw, wirings=F.WIRINGS)
    cm = E161.coresponse_classes(co, v, base, fw, value='matched_error', flies='matched_flies_max_error',
                                 wirings=F.WIRINGS)
    rec.update(coresponse=cc, coresponse_matched=cm, **moves_of(co, v, base, cc, cm))
    rec['moves_near_tie'] = bool(rec['moves_toward'] != rec['moves_toward_matched'])
    rec['reach'] = reaches_of(co, v, sorted(fw))
    rec['reaches'] = rec['reach']['reaches']
    rec['overshoot'] = overshoots_of(co, v)
    rec['overshoots'] = rec['overshoot']['overshoots']
    for key, g in (('', gates['all']), ('_all_flies_spreads', gates['all_flies_spreads']), ('_T', gates['T'])):
        ok, why = free_on_the_gate(g, failed)
        rec[f'free_on_the_gate{key}'], rec[f'free_on_the_gate{key}_failed_on'] = bool(ok), why
    ok, why = E161.free_on_the_gate(cc, gates['all'], failed)
    rec['free_on_the_gate_e161'], rec['free_on_the_gate_e161_failed_on'] = bool(ok), why
    rec['free_scope'] = free_scope_of(spec.panels, [k[0] for k in F.HOLDS_PANELS])
    rec['free_near_tie'] = free_near_tie_of(rec)
    e = co_values(co, v, CO_READING, 'error')
    em = co_values(co, v, CO_READING, 'matched_error')
    rec.update(co_value=_mean(co_values(co, v, CO_READING, 'value').values()),
               co_value_matched=_mean(co_values(co, v, CO_READING, 'matched_value').values()),
               co_value_raw=_mean(co_values(co_raw, v, CO_READING, 'value').values()),
               co_abs_error=_mean(abs(x) for x in e.values()), co_abs_error_matched=_mean(abs(x) for x in em.values()),
               n_inside=rec['reach']['record']['n_inside'], n_inside_matched=rec['reach']['matched']['n_inside'])
    rec['co_by_reading'] = {}
    for reading in E161.CO_READINGS:
        er = co_values(co, v, reading, 'error')
        if er:
            rec['co_by_reading'][reading] = dict(
                value=_mean(co_values(co, v, reading, 'value').values()), abs_error=_mean(abs(x) for x in er.values()),
                abs_error_matched=_mean(abs(x) for x in co_values(co, v, reading, 'matched_error').values()),
                value_raw=_mean(co_values(co_raw, v, reading, 'value').values()))
    flags = vals['flags'].get(v, {})
    rec['realism_flags'] = {w: f for w, f in flags.items() if f}
    rec['inside_bands'] = (not rec['realism_flags']) if 'apl16' in spec.panels and len(flags) == len(F.WIRINGS) \
        else None
    if 'apl16' in spec.panels and len(apl):
        a = apl[apl.name == v]
        rec['realism'] = dict({k: float(a[k].mean()) for k in ('rate_on', 'rate_off', 'rate_ratio', 'rate_rho_on',
                                                               'rate_rho_off', 'opk_on_tv', 'opk_off_tv') if k in a},
                              **least_rate_rho_on(a))
        rec['apl_effect_raw'] = {k: float(a[k].mean()) for k in ('raw_loss', 'raw_mean', 'raw_pattern', 'raw_rho',
                                                                 'cal_loss', 'cal_pattern', 'cal_rho') if k in a}
        pts = vals['parts'].get(v, {})
        if pts:
            keys = sorted({k for p in pts.values() for k in p})
            rec['apl_effect_cal'] = {k: _mean(p.get(k) for p in pts.values()) for k in keys}
    # OPEN_POINTS 10: the entry's "no class outside a realism band" read on the variant's own flags, beside
    rec['cls_own_flags'] = ('no class' if rec['realism_flags'] and rec['cls'] not in (NO_CLASS_BESIDE, 'not held')
                            else rec['cls'])
    rec['counted'] = bool(rec['held'] and not failed and rec['apl_off_is_base'] is not False
                          and spec.rescale == M.RESCALE)
    return rec


def base_record(F, name: str, vals: Mapping, co: pd.DataFrame, co_raw: pd.DataFrame, apl: pd.DataFrame) -> dict:
    """A base's own values (no class): megamat stage error and stages, panels, co-response (with the wirings whose run
    is not a read, 'co_sources', and its fit's searched wirings where it is one of E136's fitted arms), realism."""
    mv = vals['mega'].get(name, {})
    rec = dict(name=name, stage=_mean(x['stage'] for x in mv.values()),
               **{s: _mean(x[s] for x in mv.values()) for s in F.LOSS_STAGES},
               panels={'/'.join(k): _mean(p.values()) for k, p in (vals['pv'].get(name) or {}).items() if p})
    src = (vals.get('co_sources') or {}).get(name) or {}
    if src:
        rec['co_sources'] = src
        rec['co_note'] = (f"on {', '.join(sorted({w for x in src.values() for w in x}, key=list(F.WIRINGS).index))} "
                          "the run its megamat values are read from (E136's `megamat_runs`"
                          + (": its fit's best evaluation, on the wirings its fit searched)" if F.fitted_arm(name)
                             else ")"))
    for reading in M._e161().CO_READINGS:
        e = co_values(co, name, reading, 'error')
        if e:
            rec[f'co/{reading}'] = dict(
                value=_mean(co_values(co, name, reading, 'value').values()), abs_error=_mean(abs(x) for x in e.values()),
                value_matched=_mean(co_values(co, name, reading, 'matched_value').values()),
                abs_error_matched=_mean(abs(x) for x in co_values(co, name, reading, 'matched_error').values()),
                value_raw=_mean(co_values(co_raw, name, reading, 'value').values()))
    if len(apl):
        a = apl[apl.name == name]
        if len(a):
            rec['realism'] = dict({k: float(a[k].mean()) for k in ('rate_on', 'rate_off', 'rate_ratio', 'rate_rho_on',
                                                                   'rate_rho_off', 'opk_on_tv', 'opk_off_tv') if k in a},
                                  **least_rate_rho_on(a))
            rec['realism_flags'] = {str(r.wiring): r.realism_flag for r in a.itertuples()
                                    if isinstance(r.realism_flag, str) and r.realism_flag}
    return rec


def draws_specific(classes: Mapping[str, dict]) -> Dict[str, dict]:
    """"Specific" for every variant whose base has both draws at its dose (`specific_of`), of record and at matched
    response rates."""
    out = {}
    for v, rec in classes.items():
        if rec.get('cls') == 'reads missing' or rec.get('role') == 'control':
            continue
        arm, d = parse_variant(v)
        b = M.ARMS[arm].base
        draws = [M.variant(a, d) for a, s in M.ARMS.items() if s.base == b and s.role == 'control'
                 and float(d) in tuple(map(float, s.doses))]
        x = {}
        for key, lab in (('coresponse', 'record'), ('coresponse_matched', 'matched')):
            def ch(name):
                c = ((classes.get(name) or {}).get(key) or {}).get(CO_READING) or {}
                bad = set((classes.get(name) or {}).get('failed_wirings') or ())
                return {w: float(z) for w, z in (c.get('changes') or {}).items() if w not in bad}, \
                    float(c.get('spread', np.nan))
            arm_ch, spread = ch(v)
            dr = {dv: ch(dv)[0] for dv in draws if (classes.get(dv) or {}).get('cls') != 'reads missing'
                  and dv in classes}
            x[lab] = specific_of(arm_ch, dr, spread) if len(dr) == 2 else dict(
                specific=None, why='no draws at this dose on this base' if not draws else 'a draw is not read')
        x['draws'] = draws
        out[v] = x
    return out


def arm_doses(classes: Mapping[str, dict], arm: str) -> Dict[float, dict]:
    return {parse_variant(v)[1]: r for v, r in classes.items() if parse_variant(v)[0] == arm}


def beside_tables(F, classes: Mapping[str, dict], vals: Mapping, co: pd.DataFrame, stages: Sequence[str],
                  spreads: Mapping[str, float], co_sp: Mapping[str, float]) -> dict:
    """(f) to (k) (APPLIED 'beside'): rows for score_beside.csv and their records."""
    from experiments import E160_coresponders as E160
    rows = []

    def row(section, **kw):
        rows.append(dict(section=section, **kw))

    def co_change(v):
        return _mean(((classes.get(v) or {}).get('coresponse') or {}).get(CO_READING, {}).get('changes', {}).values())

    # (f) N against X
    for b in ('F', 'K'):
        for d in (4.0, 1000.0):
            for s in ('N', 'X'):
                v = M.variant(f'{b}-{s}', d)
                r = classes.get(v) or {}
                row('f', variant=v, base=r.get('base'), set=s, dose=d, cls=r.get('cls'),
                    co_change=co_change(v), co_abs_error=r.get('co_abs_error'), moves_toward=r.get('moves_toward'),
                    megamat_change=r.get('megamat_change'), soma_change=r.get('soma_change'),
                    set_rate_on=r.get('set_rate_on'), rest_rate_on=r.get('rest_rate_on'))
    # (g) the KC's or the panel's
    for d in (4.0, 1000.0):
        for v in (M.variant('F-V', d), M.variant('F-N', d)):
            r = classes.get(v) or {}
            for reading in (CO_READING, 'validation2/k'):
                c = (r.get('coresponse') or {}).get(reading) or {}
                row('g', variant=v, dose=d, reading=reading, co_change=_mean((c.get('changes') or {}).values()),
                    moves_toward=c.get('moves_toward'), base_abs_error=c.get('base_mean_abs_error'),
                    arm_abs_error=c.get('arm_mean_abs_error'))
    # (h) the network against the table (x1000)
    tb_path = M.out_dir() / 'part_a_table_bound.csv'
    tb = pd.read_csv(tb_path) if tb_path.exists() else pd.DataFrame()
    h = {}
    for v, r in classes.items():
        arm, d = parse_variant(v)
        if d != 1000.0 or r.get('cls') == 'reads missing':
            continue
        spec = M.ARMS[arm]
        t = tb[(tb.base == spec.base) & (tb.set == spec.set) & (tb.form == 'whole set') & (tb.reading == 'held')
               & tb.of_record.astype(bool)] if len(tb) else tb
        net_co = co_values(co, v, CO_READING, 'value')
        net_rise = per_wiring_change(vals, v, r['base'], 'kc_soma')
        tco = {str(x.wiring): float(x.co_response) for x in t.itertuples()} if len(t) else {}
        trise = {str(x.wiring): float(x.strength_rise) for x in t.itertuples()} if len(t) else {}
        ws = sorted(set(net_co) & set(tco))
        h[v] = dict(table_co=_mean(tco.values()), network_co=_mean(net_co.values()),
                    network_minus_table_co=_mean(net_co[w] - tco[w] for w in ws),
                    table_rise=_mean(trise.values()), network_rise=_mean(net_rise.values()),
                    network_minus_table_rise=_mean(net_rise[w] - trise[w] for w in ws if w in net_rise and w in trise),
                    n_wirings=len(ws), base_co=_mean(co_values(co, r['base'], CO_READING, 'value').values()))
        row('h', variant=v, **h[v])
    # (i) the form: F-N against F-Ne14 (x4, x1000) and F-Nsum (x1000)
    i_rec = {}
    for d, other in ((4.0, 'F-Ne14'), (1000.0, 'F-Ne14'), (1000.0, 'F-Nsum')):
        a, b = M.variant('F-N', d), M.variant(other, d)
        if a not in classes or b not in classes:
            continue
        rr = {}
        for k in ('stage', *stages):
            rr[k] = versus(F, {w: x[k] for w, x in vals['mega'].get(a, {}).items()},
                           {w: x[k] for w, x in vals['mega'].get(b, {}).items()}, spreads[k])
        ea = {w: abs(x) for w, x in co_values(co, a, CO_READING, 'error').items()}
        eb = {w: abs(x) for w, x in co_values(co, b, CO_READING, 'error').items()}
        rr['co'] = versus(F, ea, eb, co_sp.get(f'{CO_READING}/record', np.nan))
        i_rec[f'{a} vs {b}'] = rr
        for k, x in rr.items():
            row('i', variant=a, against=b, dose=d, reading=k, change=x.get('change'), bar=x.get('bar'),
                within=x.get('within'))
        for v in (a, b):
            r = classes[v]
            row('i', variant=v, dose=d, reading='own', cls=r.get('cls'), co_abs_error=r.get('co_abs_error'),
                claw_change=r.get('claw_change'), megamat_change=r.get('megamat_change'),
                apl_factor_mean=r.get('apl_factor_mean'), set_rate_on=r.get('set_rate_on'),
                rest_rate_on=r.get('rest_rate_on'))
    # (j) at the fit's start
    for d in (4.0, 1000.0):
        for v in (M.variant('S-N', d), M.variant('F-N', d), M.variant('A1-N', d)):
            r = classes.get(v) or {}
            row('j', variant=v, base=r.get('base'), dose=d, cls=r.get('cls'), co_abs_error=r.get('co_abs_error'),
                co_change=co_change(v), moves_toward=r.get('moves_toward'), reaches=r.get('reaches'),
                megamat_change=r.get('megamat_change'), soma_change=r.get('soma_change'))
    # (k) the hemibrain against the seven re-drawn wirings (a lead)
    k_rec = {}
    for v, r in classes.items():
        if r.get('cls') == 'reads missing':
            continue
        for what, ch in (('co_abs_error_change', ((r.get('coresponse') or {}).get(CO_READING) or {}).get('changes')),
                         ('megamat_change', per_wiring_change(vals, v, r['base'], 'stage'))):
            if ch and set(F.WIRINGS) <= set(ch):
                y = E160.hemibrain_yardstick({w: float(ch[w]) for w in F.WIRINGS})
                k_rec.setdefault(v, {})[what] = y
                row('k', variant=v, reading=what, **y)
    return dict(rows=pd.DataFrame(rows), h=h, i=i_rec, k=k_rec)


def part_score(arms: Optional[Sequence[str]] = None, identity_only: bool = False, log: Callable = print) -> dict:
    """The score (no simulation; APPLIED): refused without the committed lock and rulings' record; the bases and every
    variant of `arms` (default every arm) read (`read_values`), the score identity checked (RuntimeError, after
    score_identity.json, if it fails), every variant classed against its base (`variant_record`), the entry's
    classes across variants ("specific", the price, the ceiling, the two bases' classes), the letter on F-N
    (`letter_of`) and (f) to (k) beside; score.json, tables.md and the CSVs. With `identity_only`, the bases alone and
    score_identity.json."""
    from experiments import E139_normalization_ladder as E139
    from kcq import stage_readings as R
    t0 = time.time()
    lock = M.require_lock()
    _LOCK['sha256'] = lock['sha256']
    rul = require_rulings(lock=lock)
    reads = lock_reads(lock)
    names = [] if identity_only else variants(arms)
    bases = list(dict.fromkeys(BASE_NAMES.values()))
    with E139.e136() as F:
        gate = F.require_gate()
        stages = stages_read(F)
        register(F, names)
        vals, rows = read_values(F, bases + names, stages, log)
        sp = spreads_of(F, stages, vals)
        co, co_raw, apl = rows['co'], rows['co_raw'], rows['apl16']
        ident = score_identity_of(F, stages, vals, co, sp)
        vr = ident.pop('value_rows')
        vr.to_csv(results_dir() / 'score_identity_values.csv', index=False)
        co_rows = base_co_rows(co, bases)
        ident.update(co_rows=co_rows, co_megamat_wirings={b: len(vals['mega'].get(b) or {}) for b in bases},
                     co_sources=vals['co_sources'])
        ident.update(lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'], host=M._host(), time=M._now(),
                     script=SCRIPT, commits=M._commits(), seconds=round(time.time() - t0, 1),
                     rule=("the bases' saved runs through this path return their values of record (the family and K0 "
                           "E161's score tables, the fit's start and A1 E139's), K0 against the family returns "
                           "E161's classes, the bars E139's spreads, and the entry's quoted numbers round to the "
                           "values through this path"))
        M._write_json(results_dir() / 'score_identity.json', ident)
        if not ident['passes']:
            raise RuntimeError(f"the score identity fails: values {ident['values']}, K0 {ident['k0']}, quoted "
                               f"{[x for x in ident['quoted'] if not x['agrees']]}")
        require_base_co(co_rows, vals)
        if identity_only:
            return dict(identity=ident['passes'], values=ident['values'], k0=ident['k0']['agree'],
                        quoted=ident['quoted_agree'])
        spreads = sp['spreads']
        co_sp = co_spreads(co, 'family')
        classes = {v: variant_record(F, v, stages, vals, co, co_raw, apl, reads, sp) for v in names}
        base_recs = {b: base_record(F, b, vals, co, co_raw, apl) for b in bases}
        spec = draws_specific(classes)
        for v, x in spec.items():
            classes[v]['specific'] = x['record'].get('specific')
            classes[v]['specific_matched'] = x['matched'].get('specific')
            classes[v]['specific_record'] = x
        ident_exact = M.identity_state(M.IDENTITY_WIRINGS[0]) == 'exact'
        prices, ceilings = {}, {}
        for a in (arms or M.ARMS):
            ds = arm_doses(classes, a)
            prices[a], ceilings[a] = price_of(ds), ceiling_of(ds)
        fn = arm_doses(classes, LETTER_ARM)
        letters = {k: letter_of(fn, ident_exact, k) for k in ('record', 'matched', 'all_flies_spreads', 'T',
                                                              'inside_bands')}
        alt = {}
        # the open points' alternatives, beside the letter of record (OPEN_POINTS 2 and 5)
        fn_e161 = {d: dict(r, free_on_the_gate=r.get('free_on_the_gate_e161')) for d, r in fn.items()}
        alt['free_on_the_gate_e161'] = letter_of(fn_e161, ident_exact)['letter']
        fn_same = {d: dict(r, reaches=(r.get('reach') or {}).get('same_wirings') and r.get('reaches'))
                   for d, r in fn.items()}
        alt['reaches_same_wirings'] = letter_of(fn_same, ident_exact)['letter']
        letter = dict(letters['record'], readings={k: x['letter'] for k, x in letters.items()},
                      near_tie=bool(len({x['letter'] for x in letters.values()}) > 1), detail=letters,
                      alternatives=alt, rule_2=("E160 read the co-response not usable by rule 2 (its (e)): named "
                                                "beside every letter; no choice rests on the co-response"))
        e = {}
        kx = [v for v in classes if parse_variant(v)[0] == 'K-X' and classes[v].get('cls') != 'reads missing']
        e['soft_oracle'] = soft_oracle_of(co, kx, 'family', co_sp)
        apl_all = apl
        xb = extra_bars_of(apl_all, vals, 'family')
        for d in (1000.0, 4.0):
            a, b = M.variant('F-N', d), M.variant('K-N', d)
            if a in classes and b in classes:
                pr = pair_readings(F, a, b, stages, vals, co, apl_all, spreads, co_sp, xb)
                e[f'x{d:g}'] = dict(readings=pr, adds_beyond=adds_beyond_of(pr),
                                    redundant=redundant_of(pr, stages, ['/'.join(k) for k in F.HOLDS_PANELS]))
        e['redundant_under_the_oracle'] = (e.get('x1000') or {}).get('redundant')
        e['adds_beyond_the_oracle'] = (e.get('x1000') or {}).get('adds_beyond')
        e['extra_bars'] = xb
        e['oracle_beyond_the_weighting'] = {v: dict(cls=classes[v].get('cls'), moves_toward=classes[v].get(
            'moves_toward'), reaches=classes[v].get('reaches'), megamat_change=classes[v].get('megamat_change'))
            for v in classes if parse_variant(v)[0] in ('F-N', 'F-X')}
        bes = beside_tables(F, classes, vals, co, stages, spreads, co_sp)
        flagged = {v: r['realism_flags'] for v, r in classes.items() if r.get('realism_flags')}
        of_record = SCORE_RULINGS_NOTE is not None
        status = {v: dict(done=r.get('n_done'), planned=r.get('n_planned')) for v, r in classes.items()}
        n_done = sum(x['done'] or 0 for x in status.values())
        n_planned = sum(x['planned'] or 0 for x in status.values())
        out = dict(
            experiment=EXPERIMENT, script=SCRIPT, of_record=of_record,
            of_record_why=('' if of_record else "the score's open points (OPEN_POINTS) wait on a planner's rulings"),
            stages=list(stages), measure=F.MEASURE, lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'],
            points=dict(done=n_done, planned=n_planned, complete=n_done == n_planned == len(M.planned_reads())),
            identity=dict(part_i=ident_exact, score=ident['passes']), bases=base_recs,
            spreads=spreads, spreads_all_views=sp['spreads_all_views'], spreads_all_flies=sp['spreads_all_flies'],
            co_spreads_family=co_sp, letter=letter, prices=prices, ceilings=ceilings, entry_e=e,
            beside=dict(h=bes['h'], i=bes['i'], k=bes['k']), realism_flags=flagged,
            classes=classes, applied=APPLIED, open_points=list(OPEN_POINTS), ruled=list(RULED),
            score_rulings=dict(note=SCORE_RULINGS_NOTE, sha256=SCORE_RULINGS_SHA256), host=M._host(), time=M._now(),
            seconds=round(time.time() - t0, 1))
        d = results_dir()
        M._write_json(d / 'score.json', out)
        rows['megamat'].to_csv(d / 'score_megamat.csv', index=False)
        rows['panels'].to_csv(d / 'score_panels.csv', index=False)
        rows['panels_all_views'].to_csv(d / 'score_panels_all_views.csv', index=False)
        apl.to_csv(d / 'score_apl16.csv', index=False)
        rows['apl_effect'].to_csv(d / 'score_apl_effect.csv', index=False)
        co.to_csv(d / 'score_coresponse.csv', index=False)
        co_raw.to_csv(d / 'score_coresponse_raw.csv', index=False)
        bes['rows'].to_csv(d / 'score_beside.csv', index=False)
        reads_rows(reads, names).to_csv(d / 'score_reads.csv', index=False)
        variants_table(out).to_csv(d / 'score_variants.csv', index=False)
        write_tables(out)
        M._write_json(d / 'provenance_score.json', dict(
            part='score', script=SCRIPT, lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'],
            stage_lock=R.require_lock().get('sha256'), gate_measure=(gate.get('gate') or {}).get('measure'),
            seconds=round(time.time() - t0, 1), host=M._host(), time=M._now(), points=out['points'],
            variants=names, **H.code_commits()))
    return dict(letter=letter['letter'], readings=letter['readings'], of_record=of_record,
                classes={v: r.get('cls') for v, r in classes.items()}, identity=ident['passes'])


# ---------------------------------------------------------------------------
# the tables

VARIANT_COLUMNS: Tuple[str, ...] = (
    'variant', 'arm', 'dose', 'base', 'set', 'role', 'n_done', 'n_planned', 'apl_factor_mean', 'apl_factor_min',
    'apl_factor_max', 'n_set_mean', 'set_rate_on', 'rest_rate_on', 'set_weight_share', 'set_weight_share_base',
    'held', 'apl_off_is_base', 'cls', 'cls_all_flies_spreads', 'cls_T', 'near_tie', 'cls_as_scored',
    'cls_as_scored_all_flies_spreads', 'cls_as_scored_T', 'near_tie_cause', 'stage', 'stage_base', 'megamat_change',
    'megamat_change_T', 'claw_change', 'soma_change', 'co_value', 'co_value_matched', 'co_value_raw', 'co_abs_error',
    'co_abs_error_matched', 'n_inside', 'n_inside_matched', 'moves_toward', 'moves_toward_matched', 'moves_why',
    'reaches', 'overshoots', 'free_on_the_gate', 'free_on_the_gate_all_flies_spreads', 'free_on_the_gate_T',
    'free_on_the_gate_e161', 'free_scope', 'free_near_tie', 'specific', 'specific_matched', 'inside_bands', 'counted')


def variants_table(out: Mapping) -> pd.DataFrame:
    """One row per variant: VARIANT_COLUMNS, the held-out panels' changes, the realism and the APL effect."""
    rows = []
    for v, r in out['classes'].items():
        row = {k: r.get(k) for k in VARIANT_COLUMNS}
        for k, x in ((r.get('gate') or {}).get('panels') or {}).items():
            row[f'change_{k}'] = x.get('change') if x.get('complete') else None
        row.update({f'realism_{k}': x for k, x in (r.get('realism') or {}).items()})
        row.update({f'apl_{k}': x for k, x in (r.get('apl_effect_raw') or {}).items()})
        row['realism_flags'] = '; '.join(f'{w}: {f}' for w, f in (r.get('realism_flags') or {}).items())
        rows.append(row)
    return pd.DataFrame(rows)


def write_tables(out: Mapping) -> Path:
    """tables.md from a score's record (score.json's contents)."""
    cl, bases = out['classes'], out['bases']
    L: List[str] = ['# E171 score: the oracle co-responder suppression under the stage target', '']
    if not out['of_record']:
        L += ['**Not of record:** ' + out['of_record_why'] + ' (OPEN_POINTS below).', '']
    else:
        sr = out.get('score_rulings') or {}
        L += [f"Of record: the score's open points as ruled in {sr.get('note')} (sha256 {str(sr.get('sha256'))[:12]}...; "
              "the last section). The first score, before the rulings, is in score_before_rulings/.", '']
    pts = out['points']
    L += [f"Scored {out['time']} on {out['host']}; lock sha256 {out['lock_sha256'][:12]}..., rulings' record sha256 "
          f"{out['rulings_sha256'][:12]}...; reads {pts['done']} of {pts['planned']}.", '',
          "Strength by odor in one-fly units, lower is better. Each variant against its base on the eight wirings "
          "against all flies, with E136's held-out-half bars (megamat 0.020). 'Change' is the mean over the wirings "
          "of the variant minus its base on the same wiring.", '']
    ident = out['identity']
    L += [f"Part I's identity exact: {_yn(ident['part_i'])}; the score identity passes: {_yn(ident['score'])} "
          "(score_identity.json).", '']
    lt = out['letter']
    L += ['## The outcome on F-N', '',
          f"Letter of record: **({lt['letter']})**" + (f" ({lt['why']})" if lt.get('why') else '')
          + f"; carried by doses {', '.join(f'x{d:g}' for d in lt.get('carrying') or [])}.", '',
          '| reading | letter |', '|---|---|']
    L += [f'| {k} | {x} |' for k, x in lt['readings'].items()]
    L += [f"| alternative: {k} | {x} |" for k, x in (lt.get('alternatives') or {}).items()]
    L += ['', "F-N's doses (co-response at megamat's somata; the flies' 1.93, |error| 1.48 or less is 'inside'):", '',
          "| dose | APL factor | set / rest response rate, APL on | co-response | |error| record / matched | inside "
          "(of 8) record / matched | moves (record / matched) | reaches | megamat change | megamat change, T against "
          "the held-out half (beside) | soma change | free on the gate | class |",
          '|---|---:|---|---:|---|---|---|---|---:|---:|---:|---|---|']
    for d, r in sorted(arm_doses(cl, LETTER_ARM).items()):
        L.append(f"| x{d:g} | {_f(r.get('apl_factor_mean'))} | {_f(r.get('set_rate_on'))} / "
                 f"{_f(r.get('rest_rate_on'))} | {_f(r.get('co_value'), '.2f')} | {_f(r.get('co_abs_error'), '.2f')} / "
                 f"{_f(r.get('co_abs_error_matched'), '.2f')} | {r.get('n_inside')} / {r.get('n_inside_matched')} | "
                 f"{_moves(r, '')} / {_moves(r, '_matched')} | {_yn(r.get('reaches'))} | "
                 f"{_f(r.get('megamat_change'))} | {_f(r.get('megamat_change_T'))} | {_f(r.get('soma_change'))} | "
                 f"{_yn(r.get('free_on_the_gate'))} | {_cls(r, '')} |")
    fb = bases.get('family') or {}
    L += ['', '## The stage table (megamat, mean over the eight wirings)', '',
          '| name | stage error | PN dendrites | PN boutons | KC claws | KC somata |', '|---|---:|---:|---:|---:|---:|']
    for b, r in bases.items():
        if np.isfinite(r.get('stage', np.nan)):
            L.append(f"| {b} (base) | {_f(r['stage'])} | " + ' | '.join(_f(r.get(s)) for s in out['stages']) + ' |')
    for v, r in cl.items():
        g = (r.get('gate') or {}).get('stages') or {}
        L.append(f"| {v} | {_f(r.get('stage'))} | " + ' | '.join(_f((g.get(s) or {}).get('arm'))
                                                                    for s in out['stages']) + ' |')
    sp = out['spreads']
    L += ['', f"Bars (the family's SD over its eight wirings against E136's held-out half): stage "
              f"{_f(sp['stage'])}, " + ', '.join(f"{s} {_f(sp[s])}" for s in out['stages']) + '.', '']
    L += ['## Classes against the base', '',
          "A class with \"(as scored: ...)\" is the class with the realism flags left out (the score rulings' point "
          "12); a near-tie between the footings is named with its cause. \"Free on\" names the panels read where a "
          "held-out panel of the class is not; \"free, near-tie\" gives free on the three footings (record / all-flies "
          "spreads / T) where they differ.", '',
          '| variant | base | class | all-flies spreads | T, held-out half | near-tie cause | megamat change | '
          'megamat change, T against the held-out half | validation2 | control mixtures | APL16 on | APL16 off | '
          'moves (rec / matched) | reaches | overshoots | free | free on | free, near-tie | free (E161) | specific |',
          '|---|---|---|---|---|---|---:|---:|---:|---:|---:|---:|---|---|---|---|---|---|---|---|']
    pk = ['validation2/validation2/on', 'mixtures/cmix/on', 'apl16/apl16/on', 'apl16/apl16/off']
    for v, r in cl.items():
        pn = (r.get('gate') or {}).get('panels') or {}
        cells = [_f((pn.get(k) or {}).get('change')) if (pn.get(k) or {}).get('complete') else '' for k in pk]
        ft = ' / '.join(_yn(r.get(f'free_on_the_gate{k}')) for k in ('', '_all_flies_spreads', '_T'))
        L.append(f"| {v} | {r.get('base')} | {_cls(r, '')} | {_cls(r, '_all_flies_spreads')} | {_cls(r, '_T')} | "
                 f"{r.get('near_tie_cause') or ''} | {_f(r.get('megamat_change'))} | {_f(r.get('megamat_change_T'))} | "
                 + ' | '.join(cells)
                 + f" | {_moves(r, '')} / {_moves(r, '_matched')} | {_yn(r.get('reaches'))} "
                 f"| {_yn(r.get('overshoots'))} | {_yn(r.get('free_on_the_gate'))} | {r.get('free_scope') or ''} | "
                 f"{('yes: ' + ft) if r.get('free_near_tie') else 'no'} | {_yn(r.get('free_on_the_gate_e161'))} | "
                 f"{_specific(r)} |")
    L += ['', '## The co-response (megamat somata; means over the eight wirings)', '',
          '| name | co-response, record | matched | raw counts | |error| record | |error| matched | inside (of 8) '
          'record / matched | hold APL factor |', '|---|---:|---:|---:|---:|---:|---|---:|']
    for b, r in bases.items():
        c = r.get(f'co/{CO_READING}') or {}
        L.append(f"| {b} (base{'; ' + r['co_note'] if r.get('co_note') else ''}) | {_f(c.get('value'), '.2f')} | "
                 f"{_f(c.get('value_matched'), '.2f')} | "
                 f"{_f(c.get('value_raw'), '.2f')} | "
                 f"{_f(c.get('abs_error'), '.2f')} | {_f(c.get('abs_error_matched'), '.2f')} | | |")
    for v, r in cl.items():
        L.append(f"| {v} | {_f(r.get('co_value'), '.2f')} | {_f(r.get('co_value_matched'), '.2f')} | "
                 f"{_f(r.get('co_value_raw'), '.2f')} | {_f(r.get('co_abs_error'), '.2f')} | "
                 f"{_f(r.get('co_abs_error_matched'), '.2f')} | {r.get('n_inside')} / {r.get('n_inside_matched')} | "
                 f"{_f(r.get('apl_factor_mean'))} |")
    others = ('validation2/k', 'apl16/on', 'apl16/off')
    L += ['', 'At the other readings (co-response and |error|, means over the eight wirings, of record):', '',
          '| name | validation2 baseline six | APL16, APL on | APL16, APL off |', '|---|---|---|---|']
    named = [*((f'{b} (base)', {x: r.get(f'co/{x}') for x in others}) for b, r in bases.items()),
             *((v, r.get('co_by_reading') or {}) for v, r in cl.items())]
    for name, c in named:
        if any(c.get(x) for x in others):
            L.append(f"| {name} | " + ' | '.join(
                f"{_f((c.get(x) or {}).get('value'), '.2f')} / {_f((c.get(x) or {}).get('abs_error'), '.2f')}"
                if c.get(x) else '' for x in others) + ' |')
    L += ['', '## The price and the ceiling', '',
          f"Yardsticks: part O's {YARDSTICKS['additive rule']} (the additive rule) and {YARDSTICKS['broad KCs']} (the "
          "broad KCs) on the soma strength error.", '',
          '| arm | weakest dose that reaches | price (megamat change) | soma change | APL factor | upper bound | '
          'ceiling: largest dose |error| | largest dose inside the bands | its |error| |',
          '|---|---|---:|---:|---:|---|---:|---|---:|']
    for a, p in out['prices'].items():
        c = out['ceilings'].get(a) or {}
        lg, li = c.get('largest') or {}, c.get('largest_inside_bands') or {}
        L.append(f"| {a} | {'' if p.get('dose') is None else 'x%g' % p['dose']} | {_f(p.get('price'))} | "
                 f"{_f(p.get('soma_change'))} | {_f(p.get('apl_factor_mean'))} | {_yn(p.get('upper_bound'))} | "
                 f"{_f(lg.get('co_abs_error'), '.2f')} | "
                 f"{('x%g' % li['dose']) if li else ('not read' if not c.get('realism_read') else 'none')} | "
                 f"{_f(li.get('co_abs_error'), '.2f')} |")
    L += ['', "The least |error| at megamat's somata over each arm's doses (a description, not a ceiling: the ladder "
              "is not monotonic):", '',
          '| arm | dose | |error| record | |error| matched | its realism bands |', '|---|---|---:|---:|---|']
    for a, c in out['ceilings'].items():
        x = c.get('least') or {}
        if x:
            L.append(f"| {a} | x{x['dose']:g} | {_f(x.get('co_abs_error'), '.2f')} | "
                     f"{_f(x.get('co_abs_error_matched'), '.2f')} | {x.get('bands')} |")
    e = out['entry_e']
    so = e.get('soft_oracle') or {}
    r4 = e.get('x4') or {}
    rd4, ad4 = r4.get('redundant') or {}, r4.get('adds_beyond') or {}
    L += ['', "## (e) The two bases (Tom's question)", '',
          f"- A soft oracle (of record): {_yn(so.get('soft_oracle'))}; one-sided {_yn(so.get('one_sided'))}; "
          f"matched {_yn(so.get('matched'))}.",
          f"- Redundant under the oracle (x1000): {_yn((e.get('redundant_under_the_oracle') or {}).get('redundant'))}; "
          f"on megamat {_yn((e.get('redundant_under_the_oracle') or {}).get('on_megamat'))}; with the APL16 panel "
          f"{_yn((e.get('redundant_under_the_oracle') or {}).get('with_apl16'))}; differ on: "
          f"{', '.join((e.get('redundant_under_the_oracle') or {}).get('differ_on') or []) or 'none'}.",
          f"  - beside, at x4: redundant {_yn(rd4.get('redundant'))}; on megamat {_yn(rd4.get('on_megamat'))}; with "
          f"the APL16 panel {_yn(rd4.get('with_apl16'))}; differ on: {', '.join(rd4.get('differ_on') or []) or 'none'}.",
          f"- Adds beyond the oracle (x1000): {_yn((e.get('adds_beyond_the_oracle') or {}).get('adds_beyond'))}; on: "
          f"{', '.join((e.get('adds_beyond_the_oracle') or {}).get('readings') or []) or 'none'}.",
          f"  - beside, at x4: {_yn(ad4.get('adds_beyond'))}; on: {', '.join(ad4.get('readings') or []) or 'none'}.",
          '']
    for v, x in (so.get('by_variant') or {}).items():
        L.append(f"  - {v}: " + '; '.join(f"{k} within {y['n_within']}/{y['n_wirings']} (not worse {y['n_not_worse']})"
                                         for k, y in x.items() if isinstance(y, dict)))
    for d in (1000.0, 4.0):
        pr = (e.get(f'x{d:g}') or {}).get('readings') or {}
        if not pr:
            continue
        fl = {a: ', '.join(sorted(((cl.get(M.variant(a, d)) or {}).get('realism_flags') or {}).keys())) or 'none'
              for a in ('F-N', 'K-N')}
        L += ['', f"F-N minus K-N at x{d:g} ({'of record' if d == 1000.0 else 'beside'}; F-N flagged on {fl['F-N']}, "
                  f"K-N flagged on {fl['K-N']}; mean over the eight wirings; bar; lower is better except for response "
                  "rate ρ):", '',
              '| reading | change | bar | within | F-N better beyond | K-N better beyond |', '|---|---:|---:|---|---|---|']
        for k, x in pr.items():
            ch = x.get('change_a_minus_b', x.get('change'))
            L.append(f"| {k} | {_f(ch)} | {_f(x.get('bar'))} | {_yn(x.get('within'))} | "
                     f"{_yn(x.get('lower_beyond'))} | {_yn(x.get('higher_beyond'))} |")
    L += ['', '## Realism (APL16 reads; means over the eight wirings)', '',
          "Bands: APL-on response rate 0.045 to 0.085 (the control flies' 0.068); APL-off / APL-on 1.6 to 2.9 (2.28); "
          "response rate ρ with APL on at least 0.37; odors per KC within 0.155 (APL on) and 0.223 (APL off).", '',
          '| name | rate on | rate off | ratio | response rate ρ on | least over the wirings (its wiring) | ρ off | '
          'odors per KC TV on | TV off | flagged wirings |', '|---|---:|---:|---:|---:|---|---:|---:|---:|---|']
    for name, r in [*((f'{b} (base)', x) for b, x in bases.items()), *cl.items()]:
        rz = r.get('realism')
        if not rz:
            continue
        least = (f"{_f(rz.get('rate_rho_on_min'), '.2f')} ({rz.get('rate_rho_on_min_wiring')})"
                 if rz.get('rate_rho_on_min_wiring') else '')
        L.append(f"| {name} | {_f(rz.get('rate_on'))} | {_f(rz.get('rate_off'))} | {_f(rz.get('rate_ratio'), '.2f')} | "
                 f"{_f(rz.get('rate_rho_on'), '.2f')} | {least} | {_f(rz.get('rate_rho_off'), '.2f')} | "
                 f"{_f(rz.get('opk_on_tv'))} | {_f(rz.get('opk_off_tv'))} | "
                 f"{', '.join(sorted((r.get('realism_flags') or {}).keys()))} |")
    L += ['', '## APL-effect statistics (APL16, means over the eight wirings; a held-out test)', '',
          '| variant | raw loss | raw mean | raw pattern | raw ρ | calibrated pattern (z8) | amplitude | shape | spread '
          'ratio | ρ | Pearson r |', '|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
    for v, r in cl.items():
        a, c = r.get('apl_effect_raw') or {}, r.get('apl_effect_cal') or {}
        if not a:
            continue
        L.append(f"| {v} | {_f(a.get('raw_loss'))} | {_f(a.get('raw_mean'))} | {_f(a.get('raw_pattern'))} | "
                 f"{_f(a.get('raw_rho'), '.2f')} | {_f(c.get('z8_pattern'))} | {_f(c.get('z8_amplitude'))} | "
                 f"{_f(c.get('z8_shape'))} | {_f(c.get('z8_sd_ratio'), '.2f')} | {_f(c.get('z8_rho'), '.2f')} | "
                 f"{_f(c.get('z8_pearson'), '.2f')} |")
    h = (out.get('beside') or {}).get('h') or {}
    L += ['', "## (h) The network against part O's table bound (x1000)", '',
          '| variant | table co-response | network co-response | network minus table | table soma rise | network '
          'soma rise |', '|---|---:|---:|---:|---:|---:|']
    for v, x in h.items():
        L.append(f"| {v} | {_f(x.get('table_co'), '.2f')} | {_f(x.get('network_co'), '.2f')} | "
                 f"{_f(x.get('network_minus_table_co'), '.2f')} | {_f(x.get('table_rise'))} | "
                 f"{_f(x.get('network_rise'))} |")
    rf = {v: r['rises_with_factor'] for v, r in cl.items() if r.get('rises_with_factor')}
    L += ['', "## Rises beyond the bar, with the hold's APL factor beside (the ruling; no class changes)", '',
          "| variant | rises | the hold's APL factor, mean (least to largest) |", '|---|---|---|']
    L += [f"| {v} | {', '.join(x['rises'])} | {_f(x['apl_factor_mean'])} ({_f(x['apl_factor_min'])} to "
          f"{_f(x['apl_factor_max'])}) |" for v, x in rf.items()] or ['| none | | |']
    L += ['', "Every read's hold (its APL factor, the set's and the rest's response rates with APL on) is in "
              "score_reads.csv.", '']
    L += ['', '(f), (g), (i), (j) and (k) are in score_beside.csv.', '',
          '## Realism flags', '']
    L += [f"- {v}: " + '; '.join(f'{w}: {f}' for w, f in fl.items()) for v, fl in out['realism_flags'].items()] \
        or ['- none']
    ruled = list(out.get('ruled') or [])
    if ruled:
        L += ['', "## The score's points, as ruled", '']
        for i, p in enumerate(out['open_points']):
            L += [f'- {p}'] + ([f'  - **Ruled:** {ruled[i]}'] if i < len(ruled) else [])
    else:
        L += ['', "## The score's open points (for a planner's rulings)", '']
        L += [f'- {p}' for p in out['open_points']]
    path = results_dir() / 'tables.md'
    path.write_text('\n'.join(L) + '\n')
    return path


def _cls(r: Mapping, suffix: str) -> str:
    """A class cell: the class on a footing, with its class as scored beside where that differs."""
    c, s = r.get(f'cls{suffix}'), r.get(f'cls_as_scored{suffix}')
    return str(c) if s is None or s == c else f'{c} (as scored: {s})'


def _moves(r: Mapping, suffix: str) -> str:
    """A "moves" cell: yes / no, 'not read' where it is None with a reason."""
    x = r.get(f'moves_toward{suffix}')
    return 'not read' if x is None and r.get('moves_why') else _yn(x)


def _specific(r: Mapping) -> str:
    """A "specific" cell: yes / no, 'not read' where no draws exist at the dose (a control's own row empty)."""
    x = r.get('specific')
    if x is None:
        return '' if r.get('role') == 'control' or r.get('cls') == 'reads missing' else 'not read'
    return _yn(x)


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=('rulings', 'score_identity', 'score'))
    ap.add_argument('--arms', nargs='*', default=None, help='--part score: default every arm')
    a = ap.parse_args(argv)
    if a.part == 'rulings':
        rec = write_rulings()
        print(f"{rulings_copy().name}: lock {rec['lock_sha256'][:12]}..., note {rec['rulings']['note']['sha256'][:12]}"
              "... (commit it before the first score)")
    elif a.part == 'score_identity':
        print(json.dumps(part_score(identity_only=True), indent=1, default=M._json_default))
    else:
        res = part_score(a.arms or None)
        print(json.dumps(res, indent=1, default=M._json_default))


if __name__ == '__main__':
    main()
