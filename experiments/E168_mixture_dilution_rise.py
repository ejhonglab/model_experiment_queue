#!/usr/bin/env python3
"""E168, the mixtures' rise over their dilutions at the saved settings: whether the weaker antennal-lobe
normalization's cost at weak stimuli shows on measured dilutions, on both mixture panels (experiment_priorities.md,
E168; proposed by atlas's Fable planner, claude-fable-5-2, 2026-12-07 09:30; moved by atlas on Tom's word of 2026-12-07
about 09:40, planned by a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-07 09:38; claimed by atlas
2026-12-07 09:58).

No simulation, no fit, no search: the flies' recordings (E137's committed lock and reduced per-trial files) and saved
model runs only (E134's step-3 runs, E150's 27 saved settings, E158's grid, E144's male calyces, E134's five other
models; E160's loaders). The mixtures stay held out; the read is a description that gates nothing, chooses no setting
and changes no class of record.

Definitions (the entry's; fixed in experiments/E168_lock.json before any setting's rise is read):
- the dilutions: each mixture ('kmix', 'cmix') at -2, -1 and 0 (log10 of its dilution), the panel's stimuli
  '<panel>-2', '<panel>-1', '<panel>0'; the model's input at each the lab's measured ORN response (E134's mixture input);
- the rise: for a panel, the response rate at 0 over that at -2 (APL on); beside, -1 over -2 and the same two ratios of
  the mean response (`rise_row`, E137's `_rise` with the responders at -2 counted);
- the flies' reading (`FLY_READINGS`): E137's, under its committed lock: the uploaded table's trials (each stimulus's
  first block) in baseline-noise units on megamat's footing, at megamat's soma criterion; one rise per fly; beside, the
  first presentations and session z;
- the model's reading of record (`MODEL_READINGS`): E137's re-score of a run (the reading's quantile curve set per
  wiring on the flies' pooled trial means, the flies' trial noise, the flies' criterion); beside, raw counts (two or
  more spikes) and the curve set on the components' second block;
- the measured range: from the lowest fly's rise to the highest;
- the allowance: each fly's rise over its own fall of the components from their first block to their second (E137's
  position table: the median over the components of the second block's response rate over the first's, in
  baseline-noise units); a construction, not a measurement;
- the settings (`settings`): the family as fitted and E150's 27 saved settings on all eight wirings, E158's 16 new grid
  cells (its 8 saved cells are saved settings); beside, the male calyces' saved runs and E134's five other models;
- the ladder (`LADDER`): the family's calyx at the additive term 31.4 (the family held), 100, 314, 1000 and 3141;
- a change (`paired_change`): the log of a setting's rise minus the log of the family held's, wiring by wiring, with
  its mean and standard error over the eight wirings;
- silent at -2: a wiring on which fewer than MIN_RESPONDERS KCs respond at -2 has no rise by that reading; it is listed
  with its counts and counted as above every fly.

The names of the readings (`reading_name`, `move_name`; descriptions, no class of record made or changed):
"flatter than the flies", "steeper than measured", "steeper than the flies", "inside"; "steepens the rise",
"flattens it", "does not move it"; a near-tie (rule 5) where the name differs between the reading of record and raw
counts. Outcomes (`outcome`): the first of (z), (d), (a), (b), (c) that applies, by the reading of record; (e) to (i)
beside.

Parts (CLI `--part`):
- lock (part L): experiments/E168_lock.json and results/E168_mixture_dilution_rise/lock.json, byte-identical, with
  the sha256 of its contents inside ('sha256', E161's rule); refuses if any part's statistic exists; commit it first;
- identities (part L): (1) every fly's rise returns E137's rise.csv under every reading and units; (2) the family as
  fitted and held, and E134's five other models, return E137's rise on every wiring by each reading through this path;
  (3) three settings' strength errors at the control mixtures (the family held, E139:F_inhadd1000, E136:A1, on T)
  return E150's views/errors.parquet through this path; identity.csv and identity.json;
- rulings: the planner's rulings on the lock's OPEN_POINTS (RULINGS, None until ruled), experiments/E168_rulings.json and
  results/.../rulings.json, byte-identical; parts F, M, N, G and the score refuse without it;
- f (part F): the flies, each fly's rise and allowance at each panel, the first presentations and session z beside;
- m (part M): every setting's rise on every wiring at each panel by every model reading, its response rates at the
  three dilutions, its responders at -2, its overall response rate (the operating point) and its realism flag;
- n (part N): the ladder's changes from the family held; on the grid the change with the rung at each of the eight
  calyx cells and the changes with the KC-KC dose and with APL->bouton at each rung;
- g (part G): for the ladder's settings the rise of the summed response in the measured ORN input, at the model's PN
  dendrites (beside), PN boutons, claws and somata;
- score (part S): the names, the outcome and (e) to (i), with the price on the APL effect and the realism marks;
  classes.json, score_*.csv, tables.md.

Outputs: <shared>/results/E168_mixture_dilution_rise/ (lock.json, identity.csv, identity.json, rulings.json,
part_*.csv, score_*.csv, classes.json, tables.md, provenance_<part>.json); outputs/E168_mixture_dilution_rise/ (the
E143 reference cache of identity 3).

Holds (CLAUDE.md, the entry): no model is run; no olfsysm change; no input factor changed or searched; no connectome
table; Yang's processed products not read; Remy's processed data without the bouton fly 2022-10-21 fly02 and without
her older megamat soma flies; the mixtures enter no loss; no measure, gate, yardstick or class of record changes; the
megamat stage error is not scored again; no setting is chosen, removed or made a base.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E168_mixture_dilution_rise --part lock      # then commit the lock
    nice -n 10 ./venv/bin/python -u -m experiments.E168_mixture_dilution_rise --part identities
    ./venv/bin/python -u -m experiments.E168_mixture_dilution_rise --part rulings   # once ruled; then commit
    nice -n 10 ./venv/bin/python -u -m experiments.E168_mixture_dilution_rise --part f|m|n|g|score
"""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E168_mixture_dilution_rise'
SCRIPT = 'experiments/E168_mixture_dilution_rise.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E168_lock.json'
RULINGS_NAME = 'rulings.json'
RULINGS_COPY = H.HERE / 'experiments' / 'E168_rulings.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-07 09:38'
ENTRY = ("experiment_priorities.md item E168 (proposed by atlas's Fable planner, claude-fable-5-2, 2026-12-07 09:30; "
         "moved by atlas on Tom's word of 2026-12-07 about 09:40; claimed by atlas 2026-12-07 09:58)")

PANELS: Tuple[str, ...] = ('kmix', 'cmix')
DILUTIONS: Tuple[int, ...] = (-2, -1, 0)
S_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1')
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
WIRINGS: Tuple[str, ...] = S_WIRINGS + T_WIRINGS

# the flies' readings: name -> (E137 reading, units); 'record' first
FLY_READINGS: Dict[str, Tuple[str, str]] = {
    'record': ('components_first_block', 'noise'),
    'first_presentations': ('first_presentations', 'noise'),
    'session_z': ('as_uploaded', 'z'),
}
# the model's readings: name -> (E137 reading the curve and noise are set on, units); 'raw' has no curve or noise
MODEL_READINGS: Dict[str, Optional[Tuple[str, str]]] = {
    'record': ('components_first_block', 'noise'),
    'raw': None,
    'second_block': ('components_second_block', 'noise'),
}
MIN_RESPONDERS = 10              # "silent at -2": fewer KCs than this respond at -2
NAME_SHARE = 6 / 8               # the names: on six of the eight wirings
MOVE_SHARE = 7 / 8               # "steepens" / "flattens": the sign on seven of the eight
MOVE_SE = 2.0                    # ... and the mean change beyond twice its standard error
IDENTITY_TOL = 1e-9

# the ladder of the additive term at the family's calyx (E150's LADDERS['additive_term'])
LADDER: Tuple[Tuple[str, float], ...] = (('family', 31.4088), ('E139:F_inhadd100', 100.0),
                                         ('E139:F_inhadd314', 314.0), ('E139:F_inhadd1000', 1000.0),
                                         ('E139:F_inhadd3141', 3141.0))
FAMILY_HELD: Tuple[str, str] = ('saved', 'family')
FAMILY_FITTED: Tuple[str, str] = ('family_fitted', 'family_fitted')
RUNG_1000: Tuple[str, str] = ('saved', 'E139:F_inhadd1000')
A1: Tuple[str, str] = ('saved', 'E136:A1')
# identity 3: E150's strength errors at the control mixtures (on T) of these settings
IDENTITY_E150_SETTINGS: Tuple[str, ...] = ('family', 'E139:F_inhadd1000', 'E136:A1')
# part G's stages, in order ('pn_dendrite' beside)
G_STAGES: Tuple[str, ...] = ('orn', 'pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')

OPEN_POINTS: Tuple[dict, ...] = ()
RULINGS: Optional[Dict[str, object]] = None


# ---------------------------------------------------------------------------
# folders and files

def results_dir() -> Path:
    """<shared>/results/E168_mixture_dilution_rise/ (created)."""
    raise NotImplementedError


def local_dir(part: str = '') -> Path:
    """outputs/E168_mixture_dilution_rise/[<part>/] (created)."""
    raise NotImplementedError


def lock_path() -> Path:
    """The lock's shared copy, results/.../lock.json."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the rise

def stim_name(panel: str, dilution: int) -> str:
    """The panel's stimulus at a dilution: 'kmix-2', 'kmix-1', 'kmix0' (data_prep's KMIX_ODORS / CMIX_ODORS)."""
    raise NotImplementedError


def rise_row(values: pd.DataFrame, responds: pd.DataFrame, panel: str) -> dict:
    """One units x stimuli table's rise (E137's `_rise`, the mixture over its components included) with, beside, the
    response rate and mean response at each dilution, the responders at -2 ('n_resp_m2'), the units ('n_units') and
    'silent' (n_resp_m2 < MIN_RESPONDERS). The ratios are kept as computed for a silent table; the names and changes
    treat it as having no rise."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the flies (part F)

def e137_lock() -> dict:
    """E137's committed lock (E137's `load_lock`), cached."""
    raise NotImplementedError


def fly_side(panel: str, reading: str, units: str):
    """E137's flies of a panel under one of its readings (data_prep's Population and E137's TrialNoise), cached."""
    raise NotImplementedError


def fly_rises(readings: Optional[Mapping[str, Tuple[str, str]]] = None) -> pd.DataFrame:
    """Each fly's rise at each panel under each of `readings` (default FLY_READINGS): one row per panel, reading,
    fly (E137's `fly_reference` populations, as its part `rise` reads them)."""
    raise NotImplementedError


def component_fall() -> pd.DataFrame:
    """Each fly's fall of the components from their first block to their second (E137's position_summary.csv, noise
    units: the median over the components of rate_block1_over_block0, and of mean_block1_over_block0 beside); NaN for
    a fly with one block of components."""
    raise NotImplementedError


def flies_range(flies: pd.DataFrame, panel: str, column: str = 'rate_0_over_m2') -> dict:
    """The flies' measured range and allowance at a panel by the record: lowest and highest rise, highest allowance,
    the flies and the flies with an allowance."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the settings and the model's readings (part M)

def settings() -> List[dict]:
    """The settings read on the mixture input: group, name, wirings, role ('model' or 'beside'), calyx (male) and
    source; E160's `part_m_settings` without E147's model flies (no mixture runs), in its order."""
    raise NotImplementedError


def seed_index(group: str, name: str, wiring: str) -> int:
    """A wiring's seed index for the curve and the noise: E160's (E136's position in WIRINGS; E144's for a male
    calyx's wiring; 0 for one run of another model, as E134's score and E137 read it)."""
    raise NotImplementedError


def load_runs(group: str, name: str, wirings: Optional[Sequence[str]] = None) -> Dict[str, object]:
    """A setting's saved mixture runs per wiring (E160's `group_runs`; missing wirings left out)."""
    raise NotImplementedError


def read_model(run, panel: str, reading: str, si: int) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """A run's KC somata at a mixture panel under a model reading (MODEL_READINGS): (values, responds), units x the
    panel's stimuli. 'record' and 'second_block' E137's `read_model_panel` (E160's `e137_model_values`: the curve set on
    the reading's flies, their trial noise at NOISE_SEED + si, responds strictly above the flies' criterion); 'raw' the
    APL-on spike counts, responds at two or more spikes."""
    raise NotImplementedError


def overall_rate(run) -> float:
    """The run's APL-on response rate on raw counts over all the mixture input's stimuli (the operating point)."""
    raise NotImplementedError


def model_rises(group: str, name: str, runs: Mapping[str, object],
                readings: Sequence[str] = tuple(MODEL_READINGS)) -> pd.DataFrame:
    """A setting's rise on each wiring at each panel by each reading: one row per wiring, panel and reading."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the names and the changes

def need_of(n_wirings: int, share: float = NAME_SHARE) -> int:
    """How many of `n_wirings` a name needs: the share rounded up (six of eight, three of four)."""
    raise NotImplementedError


def reading_name(rises: pd.Series, silent: pd.Series, rng: Mapping[str, float]) -> dict:
    """The name of one setting's reading at one panel (one rise per wiring): counts below the lowest fly, above the
    highest fly and above the highest allowance (a silent wiring counts above both), and the name: "steeper than the
    flies", else "steeper than measured", else "flatter than the flies", else "inside"; no name below four wirings."""
    raise NotImplementedError


def paired_change(rises: pd.Series, base: pd.Series, silent: Optional[pd.Series] = None,
                  base_silent: Optional[pd.Series] = None) -> dict:
    """A change: log(rise) minus log(base rise), wiring by wiring on the wirings both have; its mean, standard error
    (sd over wirings / sqrt(n)), n, positive and negative counts, the per-wiring changes; silent wirings are counted
    and left out of the mean."""
    raise NotImplementedError


def move_name(change: Mapping[str, object]) -> str:
    """"steepens the rise" where the mean change is positive beyond MOVE_SE standard errors with its sign on seven of
    the eight wirings; "flattens it" likewise; otherwise "does not move it"."""
    raise NotImplementedError


def outcome(moves: Mapping[str, str], steeper_than_flies: Mapping[str, bool], identities_passed: bool = True) -> dict:
    """The first of (z), (d), (a), (b), (c) that applies by the reading of record: `moves` the move of the family's
    calyx at 1000 per panel, `steeper_than_flies` whether F_inhadd1000 or A1 is "steeper than the flies" per panel."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the lock, the identities and the rulings (part L)

def lock_contents() -> dict:
    """The lock: every definition of the entry tied to the code, the settings and their inventory, the names, the
    outcomes, the identities, OPEN_POINTS, the holds and the input files' sha256."""
    raise NotImplementedError


def make_lock() -> dict:
    """Writes the lock (both copies, the same bytes, with 'sha256' of its contents); refuses a different existing lock
    or any part's statistic written before it."""
    raise NotImplementedError


def require_lock(check: bool = True) -> dict:
    """The committed lock (PermissionError before; ValueError for a changed file, constant or sha256)."""
    raise NotImplementedError


def identities() -> dict:
    """Part L's three identities (module docstring), written to identity.csv and identity.json."""
    raise NotImplementedError


def make_rulings_record() -> dict:
    """Writes the planner's rulings on OPEN_POINTS (RULINGS) to both copies, after the committed lock and passed
    identities."""
    raise NotImplementedError


def require_rulings(check: bool = True) -> dict:
    """The committed rulings record (PermissionError before)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the parts

def part_f() -> pd.DataFrame:
    """Part F: the flies (part_f_flies.csv, part_f_range.csv)."""
    raise NotImplementedError


def part_m() -> pd.DataFrame:
    """Part M: every setting's rises (part_m_rises.csv) and realism flags (part_m_realism.csv)."""
    raise NotImplementedError


def part_n() -> pd.DataFrame:
    """Part N: the ladder's and the grid's changes (part_n_changes.csv)."""
    raise NotImplementedError


def stage_sums(run, panel: str) -> pd.DataFrame:
    """Part G for one run: per stage of G_STAGES, the summed response (APL on) at each dilution and its rises."""
    raise NotImplementedError


def part_g() -> pd.DataFrame:
    """Part G: the ladder's settings' rise at each stage (part_g_stages.csv)."""
    raise NotImplementedError


def part_score() -> dict:
    """Part S: names, outcome, (e) to (i), price and realism marks; classes.json, score_*.csv, tables.md."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('lock', 'identities', 'rulings', 'f', 'm', 'n', 'g', 'score'))
    ap.parse_args(argv)
    raise NotImplementedError


if __name__ == '__main__':
    main()
