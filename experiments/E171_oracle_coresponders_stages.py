#!/usr/bin/env python3
"""E171, the oracle co-responder suppression in the best family under the stage target, with the same oracle on the
family without its breadth weighting of APL (experiment_priorities.md, E171; proposed by hal 2026-12-07 about 11:10 at
Tom's request, planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-07 11:18; the planner's open
points in notes/E171_open_points.md). E14's oracle made again at fixed scales with both response rates held: the
APL->KC weights of a set of KCs multiplied by a dose; no fit, no search, no gate adopted, no glomerulus named, no
olfsysm change.

Bases (BASES): F, the unrefitted best family on its eight wirings (S = real, P1, P2, M1; T = P3, P4, M2, M3, as in E136
and E139), each read starting from the family's saved run on the panel (E161's `start_point`); K, E161's K0 (the
family with the breadth exponent of APL->KC at 0), from E161's saved K0 runs; S, the fit's start (the family's calyx at
the PN normalization's additive term 1000, E139's F_inhadd1000), megamat only. Every read holds its start run's own two
response counts (E139's hold as E161 rules it: the threshold with APL off, then one factor on APL->KC with KC->APL and
bouton->APL tied, brackets 0.1 to 10 from the start).

Sets (fixed in the lock from each base's own megamat run, on raw counts at two or more spikes; no fly value enters a
set; megamat's set is applied on all four inputs; `set_n`, `set_x`, `draw_matched`, `set_v`):
- N: the base's KCs responding to N_MIN_ODORS or more megamat odors with APL on;
- X: KCs ordered by the number of megamat odors they respond to with APL off, then by their summed APL-off spike count
  (both descending), then by KC id (ascending); the fewest from the top that hold X_SHARE of the APL-off co-responses
  (a KC at k odors holds k (k - 1) / 2);
- R1, R2: draws outside the base's N, matched to N in size, KC type and claw number (`draw_matched`; seeds
  [SET_SEED, draw, the wiring's seed index]);
- V: N's rule on the family's validation2 run, cut to N's size (broadest first, ties as X's) when it holds more than
  V_CUT_RATIO times N's KCs;
- beside, in part A only: E14's ester rule on megamat (APL off, at least one of 2h, IaA, pa and one of 2-but, eb, ep).

The form (`oracle_weights`): on the base's normalized per-claw APL->KC weights before the breadth factor (E83's
`wiring_parts` wnorm, the counts times one constant), a set KC's claws with no counted APL synapse first take their
claw-number group's mean count per claw (E164's m_G, `fill_values`); then every claw of the set's KCs is multiplied by
the dose; the table is then rescaled to the base's summed weight (RESCALE, E164's arms' path: a shape scaled to the
counted mean, then the breadth factor), and the base's breadth factor applied (F and S at exponent 2, K at 0, E161's
`weighted`). E14's form (FILL False) skips the fill. KC->APL, APL->bouton and KC-KC are not touched; the hold's one
factor scales APL->KC, KC->APL and bouton->APL together.

Arms (ARMS; a variant is an arm at a dose, '<arm>_x<dose>'; a read is a variant on one wiring with one panel's input,
'<arm>_x<dose>_<panel>_<wiring>'): F-N (x2, x4, x8, x1000, four panels), F-X, K-N, K-X (x4, x1000, four panels),
F-R1, F-R2, K-R1, K-R2 (x4, x1000, megamat), F-V (x4, x1000, megamat and validation2), F-Ne14 (E14's form, x4, x1000,
megamat), S-N (the fit's start, x4, x1000, megamat): 448 reads. Tom may add A1 (the fitted model as a base, one more
megamat arm of 16 reads): one BaseSpec in BASES and one ArmSpec in ARMS, nothing else.

Parts (CLI `--part`):
- lock: experiments/E171_lock.json and results/.../lock.json, byte-identical (the set rules, the sets per base and
  wiring, the doses, the form, the seeds, the start runs with their hashes, the hold's counts, the classes and the
  planner's chances); commit it before any read. NOT WRITTEN YET: it waits on Tom's word on A1 (open point 1);
- a (part A, no simulation): per base and wiring the sets' sizes, type mix, claw numbers, lead glomeruli, shares of
  APL's weight and of zero-count claws, their overlaps, part O's table bound per set (E160's part O on the base's saved
  megamat soma table), N both on raw counts and on E160's reading of record (open point 5), the planner's probes
  reproduced, K0's saved runs and hold counts (open point 8), E14's random arms (open point 4), the summed APL->KC
  weight after the breadth factor per arm and dose against the hold's bracket (open point 3);
- identity (part I): F and K (and S on megamat) through the arms' path at dose 1 (no fill) against their saved runs,
  0 differing counts, both holds at factor 1, on one wiring per panel; a model run, which the tests run only with
  E171_RUN_IDENTITY=1;
- read: `--arms ... --wirings T|S|all [--reverse]`, after the committed lock and an exact identity on the wiring;
- score: the read list (`read_list`) and the classes fixed in the entry; a stub until the reads exist.

Outputs: results/E171_oracle_coresponders_stages/ (lock.json, part_a_*.csv, part_a.json, provenance_part_a.json,
identity_<wiring>.json, reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, claims/); runs in
outputs/E171_oracle_coresponders_stages/read/ and data/model_outputs/E171_oracle_coresponders_stages/read/ (E134's
step-3 layout), each with <tag>_factors.parquet.

Holds (CLAUDE.md): Pratyush's hemibrain only (the family's wirings); no olfsysm change (the weights set in place on
the built simulator as E161's and E164's are); no input factor; no KC recording enters a weight or a set; nothing
published.

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E171_oracle_coresponders_stages --part a
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E171_oracle_coresponders_stages --part read --lane <host> --arms F-N --wirings T [--reverse]
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E171_oracle_coresponders_stages'
SCRIPT = 'experiments/E171_oracle_coresponders_stages.py'
LOCK_COPY = H.HERE / 'experiments' / 'E171_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-07 11:18'
ENTRY = ("experiment_priorities.md item E171 (proposed by hal 2026-12-07 about 11:10 at Tom's request; approved by Tom "
         "about 11:15 in hal's terminal, the K0 arms added on his question of about 11:20; planned by " + PLANNER
         + "; claimed by hal 2026-12-07 11:44)")
PANELS: Tuple[str, ...] = ('megamat', 'validation2', 'mixtures', 'apl16')
# the family's breadth exponent (E83's BREADTH_K)
FAMILY_EXP = 2.0
# N's rule: four or more megamat odors with APL on (part O's rule, E160)
N_MIN_ODORS = 4
# X's rule: the fewest broadest-without-APL KCs that hold half of the APL-off co-responses
X_SHARE = 0.5
# V is cut to N's size when it holds more than this many times N's KCs (open point 7)
V_CUT_RATIO = 2.0
# the draws' seeds: [SET_SEED, draw, the wiring's seed index]
SET_SEED = 171
DRAWS: Dict[str, int] = {'R1': 1, 'R2': 2}
# a response: two or more spikes (the unit the hold uses)
SPIKES = 2.0
# E14's ester rule (part A only)
FRUITY: Tuple[str, ...] = ('2h', 'IaA', 'pa')
SMALL: Tuple[str, ...] = ('2-but', 'eb', 'ep')
# the form: rescale the dosed table to the base's summed weight before the breadth factor (E164's arms' path; open
# point 3)
RESCALE = 'pre_breadth_sum'
# the hold's bracket on the APL factor (E161's HOLD_FORMS['E139'])
APL_BRACKET = (0.1, 10.0)
CO_READING = 'megamat/kc_soma'


@dataclass(frozen=True)
class BaseSpec:
    """One base.

    Attributes:
        name: 'F', 'K', 'S' (and 'A' if Tom adds A1).
        apl_exp: the breadth exponent of its APL->KC weights (E161's `weighted`).
        source: where its start runs are: 'family' (E161's `start_point`), 'E161:K0' (E161's saved K0 reads),
            'E139:F_inhadd1000' (E139's saved reads at the additive term 1000).
        pn_rung: the PN normalization's additive term of its model (None: the family's).
        panels: the panels it has start runs on.
        description: in plain words.
    """
    name: str
    apl_exp: float
    source: str
    pn_rung: Optional[float] = None
    panels: Tuple[str, ...] = PANELS
    description: str = ''


BASES: Dict[str, BaseSpec] = {b.name: b for b in (
    BaseSpec('F', FAMILY_EXP, 'family', description='the unrefitted best family at fixed scales'),
    BaseSpec('K', 0.0, 'E161:K0', description='the family without its breadth weighting of APL->KC (E161 K0)'),
    BaseSpec('S', FAMILY_EXP, 'E139:F_inhadd1000', pn_rung=1000.0, panels=('megamat',),
             description="the fit's start: the family's calyx at the additive term 1000 (E139)"),
)}


@dataclass(frozen=True)
class ArmSpec:
    """One arm.

    Attributes:
        name: the arm's name ('<base>-<set>', E14's form 'F-Ne14').
        base: its base (BASES).
        set: the set whose weights it doses: 'N', 'X', 'R1', 'R2', 'V'.
        doses: the doses read.
        panels: the inputs read.
        fill: whether a set KC's zero-count claws take m_G first (False: E14's form).
        role: 'letter' (F-N, the outcome's arm), 'bases' (Tom's question), 'control', 'beside'.
        description: in plain words.
    """
    name: str
    base: str
    set: str
    doses: Tuple[float, ...] = (4.0, 1000.0)
    panels: Tuple[str, ...] = PANELS
    fill: bool = True
    role: str = 'bases'
    description: str = ''


ARMS: Dict[str, ArmSpec] = {a.name: a for a in (
    ArmSpec('F-N', 'F', 'N', (2.0, 4.0, 8.0, 1000.0), role='letter',
            description="the family's N, E14's whole ladder"),
    ArmSpec('F-X', 'F', 'X', description='the family, X'),
    ArmSpec('K-N', 'K', 'N', description="K0's N"),
    ArmSpec('K-X', 'K', 'X', description='K0, X'),
    ArmSpec('F-R1', 'F', 'R1', panels=('megamat',), role='control', description="the family, draw 1 outside its N"),
    ArmSpec('F-R2', 'F', 'R2', panels=('megamat',), role='control', description="the family, draw 2 outside its N"),
    ArmSpec('K-R1', 'K', 'R1', panels=('megamat',), role='control', description="K0, draw 1 outside its N"),
    ArmSpec('K-R2', 'K', 'R2', panels=('megamat',), role='control', description="K0, draw 2 outside its N"),
    ArmSpec('F-V', 'F', 'V', panels=('megamat', 'validation2'), role='beside',
            description="the family, validation2's set"),
    ArmSpec('F-Ne14', 'F', 'N', panels=('megamat',), fill=False, role='beside',
            description="the family's N in E14's form (no fill)"),
    ArmSpec('S-N', 'S', 'N', panels=('megamat',), role='beside', description="the fit's start, its N"),
)}
IDENTITY_DOSE = 1.0


# ---------------------------------------------------------------------------
# names

def variant(arm: str, dose: float) -> str:
    """'<arm>_x<dose>', e.g. 'F-N_x4'."""
    raise NotImplementedError


def read_tag(arm: str, dose: float, panel: str, wiring: str) -> str:
    """'<arm>_x<dose>_<panel>_<wiring>', e.g. 'F-N_x1000_megamat_P3'."""
    raise NotImplementedError


def planned_reads(arms: Sequence[str] = tuple(ARMS), wirings: Optional[Sequence[str]] = None
                  ) -> List[Tuple[str, float, str, str]]:
    """(arm, dose, panel, wiring) of every read of `arms` on `wirings` (default E136's eight), per wiring, per arm,
    per dose, per panel."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the set rules (pure; the tests plant tables)

def n_odors(responses: pd.DataFrame) -> pd.Series:
    """Per KC (kc_id), the number of odors with a response (1 / 0 table, or spike counts at SPIKES or more)."""
    raise NotImplementedError


def set_n(resp_on: pd.DataFrame, min_odors: int = N_MIN_ODORS) -> List:
    """N: the KCs (sorted ids) responding to `min_odors` or more odors with APL on."""
    raise NotImplementedError


def x_order(resp_off: pd.DataFrame, spikes_off: pd.DataFrame) -> List:
    """X's order: KCs by their number of odors with APL off, then their summed APL-off spike count (both descending),
    then by KC id (ascending)."""
    raise NotImplementedError


def set_x(resp_off: pd.DataFrame, spikes_off: pd.DataFrame, share: float = X_SHARE) -> List:
    """X: the fewest KCs from the top of `x_order` whose co-responses (k (k - 1) / 2 at k odors, APL off) reach `share`
    of the table's."""
    raise NotImplementedError


def draw_matched(within: Sequence, meta: pd.DataFrame, exclude: Sequence, seed) -> Tuple[List, dict]:
    """A random draw matched to the KCs `within` in size, KC type and claw number, from the KCs of `meta` (index kc_id;
    kc_type, n_claws) outside `exclude`: per stratum (type, claws) in sorted order, numpy's default_rng(seed) chooses
    without replacement among the stratum's candidates in id order; a stratum short of candidates takes the rest from
    the same type at the nearest claw number (lower first on a tie). Returns (sorted ids, a record with the shortfalls)."""
    raise NotImplementedError


def set_v(resp_on_v: pd.DataFrame, spikes_on_v: pd.DataFrame, n_size: int, min_odors: int = N_MIN_ODORS,
          cut_ratio: float = V_CUT_RATIO) -> Tuple[List, dict]:
    """V: N's rule on validation2's run (APL on); cut to `n_size`, broadest first (ties by summed APL-on spike count,
    then KC id), when it holds more than `cut_ratio` times `n_size` KCs. Returns (sorted ids, a record)."""
    raise NotImplementedError


def ester_set(resp_off: pd.DataFrame) -> List:
    """E14's rule on megamat (part A only): KCs responding with APL off to one of FRUITY and one of SMALL."""
    raise NotImplementedError


def coresponse_share(kcs: Sequence, resp: pd.DataFrame) -> float:
    """The share of a table's co-responses (k (k - 1) / 2 per KC at k odors) that the KCs `kcs` hold."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the form (pure)

def fill_values(kept: np.ndarray, kc_of_claw: np.ndarray, m_g: np.ndarray) -> np.ndarray:
    """Per claw, m_G (E164's group mean count per claw) where the claw has no counted synapse, else its count."""
    raise NotImplementedError


def oracle_weights(w0: pd.Series, kept: np.ndarray, m_g: np.ndarray, kcs: Sequence, dose: float, fill: bool = True,
                   rescale: str = RESCALE) -> pd.Series:
    """An arm's per-claw APL->KC weights before the breadth factor: the base's normalized weights `w0` (index with a
    kc_id level; the counts `kept` times one constant), the set's zero-count claws filled with m_G in the same unit
    (`fill`), the set's claws times `dose`, the table rescaled to w0's sum (`rescale` 'pre_breadth_sum'; 'none' leaves
    it). At dose 1 without the fill, `w0` itself."""
    raise NotImplementedError


def arm_weights(arm: str, dose: float, wiring: str, sets: Mapping[str, Sequence]) -> Tuple[pd.Series, pd.Series]:
    """An arm's unscaled APL->KC and KC->APL weights (per claw) on a wiring: `oracle_weights` on the wiring's
    normalized weights and counts (E164's `count_tables`, `group_mean_per_claw`), then the base's breadth factor
    (E161's `weighted` at the base's exponent); KC->APL the family's normalized weights."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the bases' runs

def base_run(base: str, panel: str, wiring: str):
    """A base's saved start run on a panel and wiring: F the family's (E161's `start_point`), K E161's K0 read, S
    E139's F_inhadd1000 read."""
    raise NotImplementedError


def base_sets(base: str, wiring: str) -> Dict[str, List]:
    """A base's sets on a wiring from its saved megamat run (and, for V, the family's validation2 run)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# part A (no simulation)

def part_a(wirings: Optional[Sequence[str]] = None) -> dict:
    """Part A, no simulation (see the module's docstring); writes part_a_*.csv, part_a.json and its provenance."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# part I and the reads (model runs)

def build_arm(arm: str, dose: float, wiring: str, panel: str, params: Mapping[str, float], sets=None):
    """An arm's model at a dose on a wiring and panel at `params` (E134's `build_family`, with the S base's PN
    normalization), its unscaled weights set in place (`arm_weights`)."""
    raise NotImplementedError


def run_read(arm: str, dose: float, wiring: str, panel: str, sets=None, label: str = 'E171') -> dict:
    """One read without claiming or saving (E164's `run_read` on this experiment's arms)."""
    raise NotImplementedError


def identity_on(wiring: str, panels: Sequence[str] = PANELS, bases: Sequence[str] = ('F', 'K', 'S')) -> dict:
    """Part I on one wiring: each base through the arms' path at dose 1 without the fill against its saved run."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the score

def read_list() -> pd.DataFrame:
    """The readings each read is scored on (the entry's readout), one row per reading."""
    raise NotImplementedError


def part_score() -> dict:
    """The score (a stub until the reads exist)."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=('a', 'lock', 'identity', 'read', 'score'))
    ap.parse_args(argv)
    raise NotImplementedError


if __name__ == '__main__':
    main()
