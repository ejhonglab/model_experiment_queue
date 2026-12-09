#!/usr/bin/env python3
"""E172, whether the clones of the calyx carry the model's co-responders: the hemibrain's KC lineages read in the
wiring and among the model's co-responders, by the rules of the co-responders read like for like (E160)
(experiment_priorities.md, E172; proposed by atlas's Fable planner, claude-fable-5-2, 2026-12-09 14:10; approved by Tom
2026-12-09 about 13:57, in atlas's terminal: "go ahead with the lineage read"; moved and claimed by atlas 2026-12-09
14:09; code by atlas's Opus code subagent, claude-opus-5-5). Connectome tables and saved runs only: no simulation of a
model's responses, no fit, no search, no gate adopted, no setting chosen.

What it reads:
- Pratyush's lineage table of the hemibrain's KCs (the shared directory's data/KC_Lineages-VH.csv; kcq.kc_lineages),
  with the file's sha256 in the lock. A model KC takes its kc_id's lineage on every wiring, as it takes its zones; a
  KC without a row has no class.
- E160's results (results/E160_coresponders/): the hemibrain's zone table (zones_hemibrain.parquet), part_w_variance.csv
  and part_zone_variance.csv (part L's identities), part_c_n_odors.parquet (part W's three other readings, part C not
  read again) and part_o_summary.csv (part O's random control and spread).
- The family's saved megamat runs on the eight wirings and A1's on its four, as E160's zone read loaded them (E160's
  `setting_runs`, `values_at`, `read_reading`, `zone_frame`, `kc_classes`, `apl_weights`).
- The wirings' units metadata (E90's `unit_meta`: each claw's KC and glomerulus, the saved runs' own) and, for the
  boutons beside and the APL weight of record, E83's `wiring_parts` (one fixed-parameter run of the bouton base per
  wiring, as E160's part W and zone identity did; only its wiring and normalized APL weights are read).
- The clone proxy's hemibrain rows (results/kc_clone_proxy/kc_clone_proxy.parquet).
- The hemibrain's counted KC x KC matrix as E167's step 0 read it (E167's `counted_matrix('H')`).
No file of E160 or E167 is changed: their functions are imported.

Parts (CLI `--part`), in order:
- identities, then lock (part L): the table's counts (1,928 KCs; 483, 429, 543 and 473; 1,786 of the zone table's
  1,866; atlas's cross-tab with the sectors and thirds), part W's five classes of record through this path against
  part_w_variance.csv, and the zone read's hemibrain thirds and sectors through this path against
  part_zone_variance.csv; then experiments/E172_lock.json and results/E172_kc_lineages/lock.json (the same bytes;
  'sha256' the content's, E168's rule: the JSON without 'sha256', 'time' and 'host', sorted keys). Commit the lock.
- rulings: the planner's rulings on the lock's OPEN_POINTS (RULINGS, filled by the session from the planner's text),
  recorded in experiments/E172_rulings.json and results/E172_kc_lineages/rulings.json. Parts T to K refuse without it.
- t (part T): the table against the calyx: coverage of the model's KCs by type, the lineages by KC type, by each kind
  of zone and along each axis of the calyx's frame, against permutations; the lineages against part W's classes of
  record; the clone proxy's match.
- g (part G): the lineages in the wiring: Cramer's V between a claw's glomerulus and its KC's lineage on the eight
  wirings, against the lineages permuted among KCs 1,000 times (seed 0) among all, within KC type and within KC type
  and sector; beside, each glomerulus's share of each lineage's claws, the lead glomerulus by lineage and the boutons
  of a glomerulus by lineage.
- w (part W): lineage as a class of the model's co-responders, by E160's part W and zone read (200 permutations, seed
  0; within KC type, within KC type and sector, and within the table's fine type beside), with raw counts, the
  responding KCs, A1, part C's three readings, the real wiring against the re-drawn ones and each lineage's shares.
- o (part O): the bound, E160's zone rule with a lineage in the zone's place.
- k (part K): the share of the hemibrain's counted matrix's weight that joins KCs of one lineage, against the share
  of pairs and the lineages permuted within KC type and within KC type and sector (a table; no form built or read).
- score (part S): the outcome letters from the parts' records, by the lock's order.

Outputs: <shared>/results/E172_kc_lineages/ (identity_*.csv, identity.json, lock.json, rulings.json, part_<x>_*.csv,
part_<x>_record.json, provenance_part_<x>.json, score.json).

Usage (from the repository root, with -m; atlas: nice -n 10, OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4, one process):
    ./venv/bin/python -u -m experiments.E172_kc_lineages --part identities
    ./venv/bin/python -u -m experiments.E172_kc_lineages --part lock        # then commit experiments/E172_lock.json
    ./venv/bin/python -u -m experiments.E172_kc_lineages --part rulings     # after the planner's ruling; commit it
    ./venv/bin/python -u -m experiments.E172_kc_lineages --part t|g|w|o|k|score
"""
from __future__ import annotations

import argparse
import hashlib
import json
import socket
import time
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E160_coresponders as E
from kcq import harness as H
from kcq import kc_lineages as KL

EXPERIMENT = 'E172_kc_lineages'
SCRIPT = 'experiments/E172_kc_lineages.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E172_lock.json'
RULINGS_NAME = 'rulings.json'
RULINGS_COPY = H.HERE / 'experiments' / 'E172_rulings.json'
RULINGS_NOTE = 'notes/E172_rulings.md'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-09 13:56'
ENTRY = ("experiment_priorities.md item E172 (proposed by atlas's Fable planner, claude-fable-5-2, 2026-12-09 14:10; "
         "approved by Tom 2026-12-09 about 13:57, in atlas's terminal; moved and claimed by atlas 2026-12-09 14:09)")
CANONICAL_NAME = "the hemibrain's KC lineages read in the wiring and among the model's co-responders"

LINEAGES: Tuple[str, ...] = KL.LINEAGES
CALYX = 'hemibrain'
WIRINGS: Tuple[str, ...] = E.WIRINGS
REAL = E.REAL
REDRAWN: Tuple[str, ...] = tuple(w for w in WIRINGS if w != REAL)
FAMILY_HELD = E.FAMILY_HELD
A1 = E.A1
W_MODELS: Tuple[Tuple[str, str], ...] = (FAMILY_HELD, A1)
W_READING = E.W_READING                       # 'megamat/kc_soma'
OTHER_READINGS: Tuple[str, ...] = E.PART_C_OF_RECORD   # validation2/i, validation2/j, cmix/first (part C's saved)
W_CLASSES: Tuple[str, ...] = E.W_CLASSES
CLASS = 'lineage'
N_PERMUTATIONS = E.N_PERMUTATIONS             # 200: parts W and O, E160's
N_PERM_TABLE = 1000                           # parts T, G and K
SEED = E.SEED
PERCENTILE = E.PERM_PERCENTILE
CARRIES_SHARE = E.CARRIES_SHARE
SECTOR = 'zone_sector'
ZONE_FAMILIES: Tuple[str, ...] = ('zone_radial', 'zone_half1', 'zone_half2', 'zone_half3', 'zone_sector')
CELL = 'cell'                                 # radial third x sector (E167's zone cell)
AXES: Tuple[str, ...] = ('c1', 'c2', 'c3', 'r')
ZONE_IDENTITY_FAMILIES: Tuple[str, ...] = ('zone_radial', 'zone_sector')
# the strata of the permutations: name -> the frame's column ('all': none). E160's column names for the KC type.
STRATA: Dict[str, Optional[str]] = {'all': None, 'within': 'kc_type', 'place': 'kc_type_sector', 'fine': 'fine_type'}
W_STRATA: Tuple[str, ...] = ('within', 'place', 'fine')
G_STRATA: Tuple[str, ...] = ('all', 'within', 'place')
T_STRATA: Tuple[str, ...] = ('all', 'within')
PROXY_MATCH = 0.9
PROXY_NO_MATCH = 0.7
PROXY_UNITS: Tuple[str, ...] = ('u1', 'u2', 'u3', 'u4')
PROXY_CLASSES: Tuple[str, ...] = ('ab_cm', 'ab_s', 'apbp', 'g_m')
IDENTITY_TOL = 1e-12
DIRS: Dict[str, Path] = {}                    # 'results' in tests
_C: Dict[object, object] = {}

# the entry's counts (part L's first identity) and its other numbers (returned beside; no identity rests on them)
ENTRY_COUNTS: Dict[str, object] = dict(
    n_kcs=1928, per_lineage={'MBp1': 483, 'MBp2': 429, 'MBp3': 543, 'MBp4': 473}, zone_table_kcs=1866,
    zone_table_with_lineage=1786, table_not_in_zone_table=142)
ENTRY_CROSSTAB: Dict[str, dict] = {
    'MBp1': dict(n=453, largest_sector='a2_neg', largest_share=0.39, thirds=(65, 207, 181)),
    'MBp2': dict(n=404, largest_sector='a3_neg', largest_share=0.47, thirds=(242, 126, 36)),
    'MBp3': dict(n=485, largest_sector='a3_pos', largest_share=0.43, thirds=(128, 178, 179)),
    'MBp4': dict(n=444, largest_sector='a2_pos', largest_share=0.60, thirds=(180, 92, 172))}
ENTRY_BESIDE: Dict[str, object] = dict(
    sector_largest_lineage_share=(0.44, 0.54), cramers_v_sector=0.33, cramers_v_thirds=0.28,
    by_type={'KCab-c': (69, 59, 65, 59), 'KCg-m': (150, 109, 192, 139)}, late_ab=(155, 143, 159, 149),
    model_kcs=1732)

DEFINITIONS: Dict[str, str] = {
    'lineage': ("A KC's lineage: VH_Lineage of its bodyId in the shared directory's data/KC_Lineages-VH.csv (sha256 "
                "in 'files'). A model KC takes its kc_id's lineage on every wiring, as it takes its zones. A KC without "
                "a row has no class: it is left out of every share, permutation and table by lineage."),
    'n_odors_and_share': ("The number of odors, the share of the variance, the permutations and the classes: E160's "
                          "lock's and rulings', unchanged (E160's `variance_explained`, `variance_explained_within`, "
                          "`class_verdict`): 200 permutations per wiring at seed 0; 'carries' at 0.10 or more on six "
                          "of eight wirings (three of four), each above its permutations' 95th percentile; 'a handle' "
                          "above that percentile on as many; 'none' below; 'not classed' on fewer than four."),
    'strata': ("The strata of the permutations beside: within the run's KC type (ruling 9 of E160; 'within'); within "
               "KC type and sector (E160's zone_sector; 'place'), for whether a lineage says more than place; the "
               "table's finer type beside ('fine')."),
    'wiring': ("The lineages in the wiring: over the claws of the model KCs with a lineage (each claw once; its KC and "
               "glomerulus from the wiring's units metadata, E90's `unit_meta`, the saved runs' own): Cramer's V "
               "between a claw's glomerulus and its KC's lineage, on each of the eight wirings, against the lineages "
               "permuted among KCs 1,000 times at seed 0: among all, within KC type, and within KC type and sector. A "
               "bouton is the connectome's, as the wiring names it (the column of the claw's largest weight in the "
               "wiring's claw x bouton matrix, kcq.stage_readings' `claw_boutons`)."),
    'proxy': ("The clone proxy's match: on the hemibrain's rows of results/kc_clone_proxy/kc_clone_proxy.parquet, the "
              "proxy's four groups (clone_proxy, u1 to u4) matched one to one to the four lineages by the largest "
              "summed agreement (linear_sum_assignment on the cross-tab of the labelled rows with a lineage), and the "
              "share of a class's (kc_class_group) confident KCs (clone_proxy_confident) that lie in their lineage's "
              "group."),
    'bound': ("Part O's zone rule of E160 with a lineage in the zone's place: on each wiring the lineage with the "
              "largest share of the co-responses over its share of the KCs (E160's `class_shares`, on the table "
              "before the rule; a tie to the lower label) is removed KC by KC in E160's seeded order, with the "
              "response rate held (E160's `_run_removal`), the unheld reading beside; 'passes' E160's, with E160's "
              "random control (part_o_summary.csv)."),
    'kckc': ("The inhibition among KCs by lineage: on the hemibrain's counted matrix (E167's `counted_matrix('H')`, "
             "post x pre) among the model KCs with a lineage, the share of the off-diagonal weight that joins KCs of "
             "one lineage against the share of the ordered off-diagonal pairs that do, against the lineages permuted "
             "1,000 times at seed 0 within KC type and within KC type and sector (among all beside)."),
    'readings_w': ("Part W: the family held at megamat's KC somata by the reading of record on eight wirings (E160's "
                   "`values_at`, 'curve_noise'); beside: raw spike counts (two or more spikes) and the responding KCs "
                   "alone; A1 on its four wirings; part C's saved numbers of odors at validation2's sets i and j and "
                   "the control mixtures (part C not read again); the real wiring against the seven re-drawn ones; "
                   "each lineage's share of the KCs, the responses and the co-responses (E160's `class_shares`)."),
}

READING_NAMES: Dict[str, str] = {
    'carries/a handle/none': "E160's (class_verdict on the permutations among all KCs).",
    'stands within KC type': ("the same count against the permutations within KC type: above their 95th percentile "
                              "on six of eight wirings (three of four)."),
    'stands beyond place': "the same count against the permutations within KC type and sector.",
    'on its own wiring': ("on the hemibrain's real wiring the share lies above the 95th percentile of its "
                          "permutations within KC type and above the largest of the seven re-drawn wirings' shares, at "
                          "megamat's somata and at two or more of the three other readings."),
    'sample differently': ("the statistic of part G on the real wiring lies above the 95th percentile of the "
                           "permutations within KC type; 'beyond place': above those within KC type and sector."),
    'lineage-blind': "(the re-drawn wirings) at most one of the seven lies above its own permutations' 95th percentile.",
    'the proxy matches': ("(a class of KCs) 0.9 or more of its confident KCs lie in their lineage's group; 'does not "
                          "match': under 0.7; 'partly': between."),
    'passes': "(the bound) E160's.",
}

OUTCOMES: Dict[str, str] = {
    'z': 'An identity fails. It stops at the lock.',
    'a': ('Lineage carries. The clones are a handle on the excess that position was not. It goes to Tom before any '
          'mechanism, with a re-drawn wiring that keeps lineage named as the test. Nothing starts.'),
    'b': ('A handle that stands within KC type, on six of eight wirings: something a clone keeps with the KC itself. '
          'The note tables which class of record it follows. A lead (rule 4).'),
    'c': ("On its own wiring alone: the PNs' order reaches a KC's breadth through its clone, on one wiring of one brain: "
          "a lead. A re-drawn wiring that keeps lineage would test it, with model runs, as a new proposal on Tom's word."),
    'd': ("None, or a handle that the KC type carries: a KC's lineage says nothing of how many odors it responds to."),
    'e': 'Whether the lineages sample the glomeruli differently, and beyond place.',
    'f': "Whether the re-drawn wirings are lineage-blind. One that is not is reported before part W is read.",
    'g': 'How well place tells a lineage, and whether the proxy matches.',
    'h': 'Whether the bound passes.',
    'i': "The matrix's weight within a lineage against its permutations.",
}
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'a', 'b', 'c', 'd')
OUTCOME_RULE = ("the first of (z), (a), (b), (c), (d) that applies, at megamat's somata by the reading of record "
                "(the family held, all KCs); (e) to (i) go beside")
CHANCES: Dict[str, str] = {
    'z': '1 in 20', 'a': '1 in 40', 'b': '1 in 8', 'c': '1 in 4', 'd': '11 in 20',
    'e': 'about 9 in 10 (sample differently), and 1 in 2 (beyond place)',
    'g': 'about 1 in 5 for the late-born alpha/beta KCs (the proxy matches)', 'h': 'about 1 in 20',
    'i': 'about 7 in 10 above them'}

IDENTITIES: Dict[str, str] = {
    '1_counts': ("the table's counts return: 1,928 KCs; 483, 429, 543 and 473 by lineage; 1,786 of the zone table's "
                 "1,866 KCs with a lineage (142 of the table's not in it); atlas's cross-tab of 2026-12-09: each "
                 "lineage's KCs in the zone table, its largest sector with that sector's share of the lineage (two "
                 "decimals) and its core / middle / shell counts. The entry's other numbers go beside"),
    '2_part_w': ("part W's five classes of record (the family held and A1, megamat's somata, the reading of record, all "
                 "KCs) through this path (E160's `kc_classes` on `lineage_frame`, `class_rows`) return "
                 "part_w_variance.csv's share, permutations' mean and 95th percentile, KCs and groups within 1e-12"),
    '3_zone': ("the zone read's hemibrain rows for the thirds (zone_radial) and the sectors (zone_sector), the family "
               "held and A1, both counts and both scopes, through this path (`lineage_frame`, `class_rows`) return "
               "part_zone_variance.csv's share, permutations' mean and 95th percentile among all and within KC type, "
               "KCs and groups within 1e-12"),
}

OPEN_POINTS: List[Dict[str, str]] = [
    dict(id='1_kc_type',
         point="Which KC type the permutations 'within KC type' use in parts T, G and K, which read no run.",
         chosen=("The model's KC type ('ab', \"a'b'\", 'g'), from the hemibrain wiring's kc_type level (E130's "
                 "`kc_types_of_wiring`, the same KCs as the family's, E167's `model_kcs('H')`); part W checks it "
                 "against each run's kc_type and refuses a difference. The table's fine Type goes beside in part W."),
         why="The entry's part W strata are the run's KC type (ruling 9 of E160); one stratum everywhere keeps the parts comparable."),
    dict(id='2_sector',
         point="What 'sector' is in the strata 'within KC type and sector'.",
         chosen="E160's zone_sector of the hemibrain zone table (four 90 degree sectors about the long axis).",
         why="The entry's cross-tab of lineage with place is on zone_sector, and E167's cells use it."),
    dict(id='3_lead_glomerulus_t',
         point=("Part T's 'lineages against part W's classes of record' includes the lead glomerulus, which part W "
                "defines from the claw stage's drive with APL on (a value of the model's claws), while the entry says "
                "parts T and G read no model value."),
         chosen=("Read it as part W defines it (E160's `kc_classes` with no soma response given, so no number of "
                 "odors, claws for half the drive or co-response is computed), on the family held's eight megamat "
                 "runs; part G's lead glomerulus by lineage is the connectome's (point 4)."),
         why=("The entry names part W's classes of record; the claws' drive is not a value of a KC's breadth. "
              "Alternatives for the planner: leave the lead glomerulus out of part T, or table the connectome's "
              "(the glomerulus with most of a KC's claws) instead.")),
    dict(id='4_lead_glomerulus_g',
         point="What part G's 'the lead glomerulus by lineage' is.",
         chosen=("Per wiring and lineage, the glomerulus with the largest share of the lineage's claws, its share, and "
                 "its share of the other lineages' claws; from the wiring only."),
         why="Part G reads no model value; part W's lead glomerulus against lineage is part T's (point 3)."),
    dict(id='5_apl_weights_and_boutons',
         point=("The APL weight of record (part T) and the claws' boutons (part G, beside) come from E83's "
                 "`wiring_parts`, which runs the bouton base once per wiring at fixed parameters (no tuning)."),
         chosen=("As E160's part W and zone identity did (E160's `apl_weights`; E90's `wiring_matrix` with its claws "
                 "checked against the units metadata): only the wiring and the normalized APL weights of those runs "
                 "are read. Part G's statistic itself needs no run."),
         why="The class of record is defined through that path, and identity 2 needs it; nothing of those runs' responses is read."),
    dict(id='6_table_permutations',
         point=("The number of permutations where the entry gives none: part T's tables (by KC type, zone, axis, "
                "classes of record) and part K."),
         chosen="1,000 at seed 0, as part G's; part T against all KCs and within KC type, part K as the entry says.",
         why="These are connectome tables, cheap to permute; one number for every table read without a model."),
    dict(id='7_t_population',
         point="Which KCs part T's tables are over.",
         chosen=("The model's 1,732 hemibrain KCs with a lineage (the KCs every class reads); the zone table's 1,786 "
                 "beside for the zone and axis tables."),
         why="Part W reads the model's KCs; the zone table's other KCs enter no model."),
    dict(id='8_t_place_statistic',
         point="What 'the lineages by each kind of zone and along each axis of the calyx's frame' is.",
         chosen=("By zone family (the thirds, the three halves, the sectors and E167's cell, the thirds x sectors): "
                 "Cramer's V of lineage by zone; along each axis (c1, c2, c3, and the radial index r beside): the "
                 "share of the variance of the KCs' frame coordinate that the lineage explains (E160 part Z's "
                 "between-groups share); each against the lineages permuted among all KCs and within KC type."),
         why="V is the entry's statistic for lineage against place; the axes' share is part Z's form for a label against a position."),
    dict(id='9_proxy_matching',
         point="On which KCs the proxy's groups are matched to the lineages.",
         chosen=("One matching over all of the proxy's labelled hemibrain rows with a lineage, confident or not; a "
                 "matching per class beside; the shares are of each class's confident KCs."),
         why="The entry says one to one; the proxy's classes were already matched to one set of groups."),
    dict(id='10_other_readings',
         point="Which are 'the three other readings' of 'on its own wiring'.",
         chosen=("Validation2's sets i and j and the control mixtures (E160's PART_C_OF_RECORD), from part C's saved "
                 "numbers of odors of the family held, by the reading of record; a reading without the real wiring "
                 "counts as not."),
         why="Part C saved a number of odors per KC on every wiring at exactly three readings; raw counts and the responding KCs are megamat's own."),
    dict(id='11_lineage_blind_null',
         point="Which permutations 'its own permutations' 95th percentile' of 'lineage-blind' uses.",
         chosen="Within KC type (the null of 'sample differently'); among all and within KC type and sector beside.",
         why="The re-drawn wirings permute claws within KC type, so the comparable null keeps KC type."),
    dict(id='12_kckc_population',
         point="Part K's KCs and its 'above them'.",
         chosen=("The counted matrix restricted to the model KCs with a lineage (rows and columns), diagonal left out; "
                 "'above them': the weight share above the 95th percentile of the permutations within KC type, "
                 "within KC type and sector and among all beside."),
         why="A KC without a lineage cannot join one; the entry names the within-type permutations first."),
    dict(id='13_bouton_table',
         point="What 'the boutons of a glomerulus by lineage' is.",
         chosen=("Per wiring, the claws by glomerulus, bouton and lineage; per glomerulus with two or more boutons, "
                 "Cramer's V of bouton by lineage among its claws; no permutations."),
         why="A table beside; nothing is classed on it."),
]

BESIDE: Dict[str, str] = {
    'w': ('raw counts; the responding KCs; A1 on its four wirings; validation2 i and j and the control mixtures from '
          "part C's saved numbers; the real wiring against the seven re-drawn ones' range; each lineage's share of "
          'the KCs, the responses and the co-responses; the permutations within the table\'s fine type'),
    'g': "each glomerulus's share of each lineage's claws; the lead glomerulus by lineage; the boutons of a glomerulus by lineage",
    't': 'the zone table\'s 1,786 KCs with a lineage; the entry\'s other numbers',
}
HOLDS: Tuple[str, ...] = (
    'No part runs a model: no simulation of a response, no fit, no search, no gate adopted, no setting chosen.',
    "Pratyush's hemibrain only, with his lineage table; the male CNS has no lineage table and is not read anew.",
    'No file of E160 or E167 is changed; no olfsysm change; no class of record, measure, gate or yardstick changes.',
    'A lineage enters no model; no glomerulus is named in a mechanism.',
    "Validation2 has served once as a test set (E138's item 6); nothing here is chosen from that regression's classes or readings.",
    'The APL16 panel is not read, so no number here involves the stand-in input of paa, euc and -aPine.',
)

# the planner's rulings on OPEN_POINTS: id -> ruling (filled by the session from the planner's text; parts T to K refuse
# until it covers every open point and its record is committed)
RULINGS: Dict[str, str] = {}
RULINGS_PLANNER = ''
RULED = ''


# ---------------------------------------------------------------------------
# folders and small helpers

def results_dir() -> Path:
    """<shared>/results/E172_kc_lineages/ (created; DIRS['results'] in tests)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def lock_path() -> Path:
    return results_dir() / LOCK_NAME


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _host() -> str:
    return socket.gethostname().split('.')[0]


_key = E._key
_jsonable = E._jsonable
_sha256_file = E._sha256_file


def _write_json(path: Path, obj) -> None:
    E._write_json(path, obj)


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    p = results_dir() / name
    tmp = p.with_name(f'.{p.name}.{_host()}.tmp')
    df.to_csv(tmp, index=False)
    tmp.replace(p)
    return p


def _write_outputs(tables: Mapping[str, pd.DataFrame]) -> Dict[str, dict]:
    outs = {}
    for name, df in tables.items():
        p = _write_csv(df, name)
        outs[name] = dict(rows=int(len(df)), sha256=_sha256_file(p))
    return outs


def _rel(p) -> str:
    return str(p).replace(str(H.shared_dir()), '<shared>').replace(str(H.HERE), '<repo>')


def _abs(s: str) -> Path:
    return Path(s.replace('<shared>', str(H.shared_dir())).replace('<repo>', str(H.HERE)))


def _file_record(files: Mapping[str, Path]) -> dict:
    return {k: dict(path=_rel(Path(v)), bytes=Path(v).stat().st_size, sha256=_sha256_file(Path(v)))
            for k, v in files.items()}


def _lock_sha(rec: Mapping) -> str:
    """The content sha256 (E168's rule): the JSON without 'sha256', 'time' and 'host', with sorted keys."""
    body = {k: v for k, v in rec.items() if k not in ('sha256', 'time', 'host')}
    return hashlib.sha256(json.dumps(_jsonable(body), sort_keys=True).encode()).hexdigest()


def _e160_file(name: str) -> Path:
    return E.results_dir() / name


def zone_file() -> Path:
    return _e160_file(f'zones_{CALYX}.parquet')


def proxy_file() -> Path:
    return H.shared_dir() / 'results' / 'kc_clone_proxy' / 'kc_clone_proxy.parquet'


def units_files() -> Dict[str, Path]:
    from experiments import E90_model_stages as E90
    return {w: E90.local_dir('B') / f'{w}_units.json' for w in WIRINGS}


def input_files() -> Dict[str, Path]:
    """Every input table, by name (the lock records each one's sha256)."""
    out = {'lineage_table': KL.lineage_path(), 'zones_hemibrain': zone_file(),
           'e160_part_w_variance': _e160_file('part_w_variance.csv'),
           'e160_part_zone_variance': _e160_file('part_zone_variance.csv'),
           'e160_part_c_n_odors': _e160_file('part_c_n_odors.parquet'),
           'e160_part_o_summary': _e160_file('part_o_summary.csv'),
           'e160_lock': _e160_file('lock.json'), 'e160_rulings': _e160_file('rulings.json'),
           'kc_clone_proxy': proxy_file(),
           'e167_lock': H.results_dir('E167_calyx_neighbourhood_kckc') / 'lock.json',
           'e167_step0_matrices_counted': H.results_dir('E167_calyx_neighbourhood_kckc') / 'step0_matrices_counted.csv'}
    out.update({f'units_{w}': p for w, p in units_files().items()})
    return out


CODE_FILES: Tuple[str, ...] = (SCRIPT, 'kcq/kc_lineages.py', 'experiments/E160_coresponders.py',
                               'experiments/E160_calyx_zones.py', 'experiments/E167_calyx_neighbourhood_kckc.py',
                               'analyses/kc_clone_proxy.py')


# ---------------------------------------------------------------------------
# the lineage table and the model's KCs

def lineage_table(expected_sha256: Optional[str] = None) -> pd.DataFrame:
    """Pratyush's lineage table (kcq.kc_lineages' `load_kc_lineages`: kc_id -> kc_subtype, instance, lineage), with
    its sha256 in attrs; `expected_sha256` the lock's."""
    k = ('lineages', expected_sha256)
    if k not in _C:
        _C[k] = KL.load_kc_lineages(expected_sha256=expected_sha256)
    return _C[k]


def zone_parquet() -> pd.DataFrame:
    """E160's hemibrain zone table, all columns, indexed by kc_id."""
    if 'zones' not in _C:
        _C['zones'] = pd.read_parquet(zone_file()).set_index('kc_id')
    return _C['zones']


def kcs_frame(ids: Sequence[int], types: Sequence[str], lineages: pd.DataFrame, zones: pd.DataFrame) -> pd.DataFrame:
    """Per KC of `ids` (index kc_id): kc_type, lineage, fine_type (the table's Type), the zone families, the cell
    (radial third / sector), the frame coordinates and radial index where `zones` has them, and the strata
    kc_type_sector."""
    idx = pd.Index(np.asarray(ids, dtype=np.int64), name='kc_id')
    out = pd.DataFrame(index=idx)
    out['kc_type'] = np.asarray(types, dtype=object)
    out['lineage'] = lineages['lineage'].reindex(idx).to_numpy(dtype=object)
    out['fine_type'] = lineages['kc_subtype'].reindex(idx).to_numpy(dtype=object)
    for c in ZONE_FAMILIES + AXES:
        if c in zones.columns:
            out[c] = zones[c].reindex(idx).to_numpy()
    if 'kc_subtype' in zones.columns:
        out['zone_kc_subtype'] = zones['kc_subtype'].reindex(idx).to_numpy(dtype=object)
    out[CELL] = (out['zone_radial'].astype(str) + '/' + out[SECTOR].astype(str)).where(
        out['zone_radial'].notna() & out[SECTOR].notna())
    out['kc_type_sector'] = (out['kc_type'].astype(str) + '|' + out[SECTOR].astype(str)).where(out[SECTOR].notna())
    return out


def model_kcs() -> pd.DataFrame:
    """The family's hemibrain KCs (E167's `model_kcs('H')`, the 'first' wiring's KCs checked against the family's) as
    `kcs_frame`: the wiring's KC type, the table's lineage and fine type, E160's zones and frame coordinates."""
    if 'kcs' not in _C:
        from experiments import E130_malecns_family as E130
        from experiments import E167_calyx_neighbourhood_kckc as E167
        ids, W0 = E167.model_kcs('H')
        types = E130.kc_types_of_wiring(W0).reindex(pd.Index(ids))
        _C['kcs'] = kcs_frame(list(ids), types.to_numpy(dtype=object), lineage_table(), zone_parquet())
    return _C['kcs']


# ---------------------------------------------------------------------------
# the statistics

def cramers_v(a: Sequence, b: Sequence) -> float:
    """Cramer's V of two labelings (no bias correction; the clone proxy's `cramers_v`): NaN where either has fewer
    than two values."""
    ca, ua = pd.factorize(pd.Series(list(a), dtype=object), sort=True)
    cb, ub = pd.factorize(pd.Series(list(b), dtype=object), sort=True)
    ok = (ca >= 0) & (cb >= 0)
    return v_codes(ca[ok], cb[ok], len(ua), len(ub))


def v_codes(a: np.ndarray, b: np.ndarray, na: int, nb: int) -> float:
    """Cramer's V of two integer codings (0 .. na - 1, 0 .. nb - 1), over the categories that occur."""
    ct = np.bincount(np.asarray(a) * nb + np.asarray(b), minlength=na * nb).reshape(na, nb).astype(float)
    ct = ct[ct.sum(1) > 0][:, ct.sum(0) > 0]
    if min(ct.shape) < 2:
        return float('nan')
    n = ct.sum()
    e = ct.sum(1, keepdims=True) * ct.sum(0, keepdims=True) / n
    chi2 = float(np.sum((ct - e) ** 2 / e))
    return float(np.sqrt(chi2 / (n * (min(ct.shape) - 1))))


def strata_groups(strata: Optional[Sequence]) -> Optional[List[np.ndarray]]:
    """The positions of each stratum (in first-appearance order, as E160's `variance_explained_within`); None for one
    stratum of all."""
    if strata is None:
        return None
    s = pd.Series(list(strata), dtype=object)
    if s.isna().any():
        raise ValueError('a stratum is missing')
    return [np.flatnonzero(s.to_numpy() == g) for g in pd.unique(s)]


def permute_within(codes: np.ndarray, groups: Optional[List[np.ndarray]], rng: np.random.Generator) -> np.ndarray:
    """`codes` permuted among the positions of each stratum (`strata_groups`; all positions where None): every
    stratum keeps its counts of each code."""
    if groups is None:
        return codes[rng.permutation(len(codes))]
    c = codes.copy()
    for idx in groups:
        c[idx] = codes[idx][rng.permutation(len(idx))]
    return c


def perm_summary(obs: float, perms: Sequence[float]) -> dict:
    p = np.asarray(perms, dtype=float)
    if not len(p):
        return dict(perm_mean=float('nan'), perm_p95=float('nan'), above=False)
    p95 = float(np.percentile(p, PERCENTILE))
    return dict(perm_mean=float(np.mean(p)), perm_p95=p95, above=bool(np.isfinite(obs) and obs > p95))


def label_against(labels: pd.Series, stat, strata: Mapping[str, Optional[pd.Series]], n_perm: int = N_PERM_TABLE,
                  seed: int = SEED) -> dict:
    """A statistic of a labeling (`stat(codes, n_codes)`) against the labels permuted `n_perm` times at `seed` within
    each of `strata` (name -> the stratum per label, None for all): the observed value and, per stratum,
    <name>_perm_mean, <name>_perm_p95 and <name>_above. Labels NaN are left out (with their strata)."""
    ok = labels.notna().to_numpy()
    codes, uniq = pd.factorize(labels[ok].astype(str), sort=True)
    obs = stat(codes, len(uniq))
    out = dict(value=obs, n=int(ok.sum()), n_labels=int(len(uniq)))
    for name, s in strata.items():
        groups = strata_groups(None if s is None else np.asarray(s)[ok])
        rng = np.random.default_rng(seed)
        perms = [stat(permute_within(codes, groups, rng), len(uniq)) for _ in range(int(n_perm))]
        ps = perm_summary(obs, perms)
        out.update({f'{name}_perm_mean': ps['perm_mean'], f'{name}_perm_p95': ps['perm_p95'],
                    f'{name}_above': ps['above']})
    return out


def between_share(x: np.ndarray, codes: np.ndarray, n_groups: int) -> float:
    """The between-groups sum of squares of `x` over its total (E160 part Z's `_between_share`)."""
    from experiments import E160_calyx_zones as Z
    return Z._between_share(np.asarray(x, dtype=float), np.asarray(codes), int(n_groups))


# ---------------------------------------------------------------------------
# part L: the identities

def _round2(x: float) -> float:
    return float(np.round(float(x) + 1e-12, 2))


def count_rows(table: pd.DataFrame, zones: pd.DataFrame, counts: Mapping = None, crosstab: Mapping = None,
               beside: Mapping = None, model_ids: Optional[Sequence[int]] = None) -> pd.DataFrame:
    """Identity 1's rows: the table's counts and its cross-tab with the zone table's sectors and thirds against the
    entry's (`counts`, `crosstab`; ENTRY_COUNTS, ENTRY_CROSSTAB), each a row with role 'identity' (it must pass), and
    the entry's other numbers (`beside`, ENTRY_BESIDE) with role 'beside'. Each row: key, role, what, entry, mine,
    passed."""
    counts = ENTRY_COUNTS if counts is None else counts
    crosstab = ENTRY_CROSSTAB if crosstab is None else crosstab
    beside = ENTRY_BESIDE if beside is None else beside
    rows = []

    def add(role, what, entry, mine):
        ok = (entry == mine) if not isinstance(entry, float) else bool(abs(entry - mine) < 1e-9)
        rows.append(dict(key=_key('id1', role, what), role=role, what=what, entry=json.dumps(_jsonable(entry)),
                         mine=json.dumps(_jsonable(mine)), passed=bool(ok)))

    lin = table['lineage']
    add('identity', 'n_kcs', counts['n_kcs'], int(len(table)))
    vc = lin.value_counts()
    for g, n in counts['per_lineage'].items():
        add('identity', f'n_{g}', int(n), int(vc.get(g, 0)))
    add('identity', 'zone_table_kcs', counts['zone_table_kcs'], int(len(zones)))
    inz = lin.reindex(zones.index)
    add('identity', 'zone_table_with_lineage', counts['zone_table_with_lineage'], int(inz.notna().sum()))
    add('identity', 'table_not_in_zone_table', counts['table_not_in_zone_table'],
        int((~table.index.isin(zones.index)).sum()))
    z = zones.assign(lineage=inz).dropna(subset=['lineage'])
    for g, e in crosstab.items():
        x = z[z.lineage == g]
        add('identity', f'{g}_in_zone_table', int(e['n']), int(len(x)))
        sec = x[SECTOR].value_counts()
        top = sec.sort_values(ascending=False, kind='stable')
        top = top[top == top.max()].sort_index()
        add('identity', f'{g}_largest_sector', e['largest_sector'], str(top.index[0]) if len(top) else None)
        add('identity', f'{g}_largest_sector_share', float(e['largest_share']),
            _round2(top.iloc[0] / max(len(x), 1)) if len(top) else float('nan'))
        th = x['zone_radial'].value_counts()
        add('identity', f'{g}_thirds', [int(v) for v in e['thirds']],
            [int(th.get(t, 0)) for t in ('core', 'middle', 'shell')])
    # beside: the entry's other numbers (no identity rests on them)
    ct = pd.crosstab(z[SECTOR], z['lineage'])
    share = ct.div(ct.sum(axis=1), axis=0).max(axis=1)
    if 'sector_largest_lineage_share' in beside:
        add('beside', 'sector_largest_lineage_share', [float(v) for v in beside['sector_largest_lineage_share']],
            [_round2(share.min()), _round2(share.max())])
    if 'cramers_v_sector' in beside:
        add('beside', 'cramers_v_sector', float(beside['cramers_v_sector']), _round2(cramers_v(z[SECTOR], z.lineage)))
    if 'cramers_v_thirds' in beside:
        add('beside', 'cramers_v_thirds', float(beside['cramers_v_thirds']),
            _round2(cramers_v(z['zone_radial'], z.lineage)))
    for t, e in (beside.get('by_type') or {}).items():
        for scope, ids in (('table', table.index), ('zone_table', z.index)):
            x = table.reindex(ids)
            x = x[x.kc_subtype == t]
            add('beside', f'{t}_by_lineage_{scope}', [int(v) for v in e],
                [int((x.lineage == g).sum()) for g in LINEAGES])
    if 'late_ab' in beside:
        for scope, ids in (('table', table.index), ('zone_table', z.index)):
            x = table.reindex(ids)
            x = x[x.kc_subtype.isin(['KCab-c', 'KCab-m'])]
            add('beside', f'late_ab_c_m_by_lineage_{scope}', [int(v) for v in beside['late_ab']],
                [int((x.lineage == g).sum()) for g in LINEAGES])
    if 'model_kcs' in beside and model_ids is not None:
        add('beside', 'model_kcs', int(beside['model_kcs']), int(len(model_ids)))
    return pd.DataFrame(rows)


def raw_counts(run, wiring: str, odors: Sequence[str]) -> pd.Series:
    """A run's number of odors per KC on raw spike counts (two or more spikes; E160's part W and zone read)."""
    raw = E.read_reading(run, E.base_panel(W_READING), wiring, E.SECOND_READING).values
    ids = np.asarray(raw.index.get_level_values('kc_id'))
    return pd.Series((raw.reindex(columns=list(odors)).to_numpy(dtype=float) >= E.MODEL_SPIKES).sum(axis=1)
                     .astype(float), index=ids)


def lineage_frame(run, responds: pd.DataFrame, odors: Sequence[str], kcs: pd.DataFrame,
                  zones: Optional[pd.DataFrame] = None) -> pd.DataFrame:
    """Per model KC of a run (E160's `zone_frame`: index kc_id in the run's order, kc_type, n_odors and the zone
    families of `zones`, default E160's `zone_table('hemibrain')`), with lineage, fine_type, the cell and the strata
    kc_type_sector from `kcs` (`model_kcs`). ValueError where the run's KC type differs from `kcs`' (point 1)."""
    zones = E.zone_table(CALYX) if zones is None else zones
    zf = E.zone_frame(run, responds, odors, zones)
    k = kcs.reindex(zf.index)
    if k['kc_type'].isna().any() or (k['kc_type'].astype(str) != zf['kc_type'].astype(str)).any():
        raise ValueError(f"{getattr(run, 'tag', run)}: the run's KC types differ from the wiring's")
    for c in ('lineage', 'fine_type', CELL, 'kc_type_sector'):
        zf[c] = k[c].to_numpy(dtype=object)
    return zf


def class_rows(frame: pd.DataFrame, cls: str, n_raw: Optional[pd.Series], strata: Sequence[str] = W_STRATA,
               n_perm: int = N_PERMUTATIONS, seed: int = SEED, counts: Sequence[str] = ('record', 'raw'),
               scopes: Sequence[str] = ('all', 'responding')) -> List[dict]:
    """A class's rows (E160's part W and zone read): for each count ('record': frame['n_odors']; 'raw': `n_raw` by
    kc_id) and scope ('all'; 'responding': KCs at one odor or more by the record), the share of the variance of a KC's
    number of odors that the class explains with its permutations among all KCs (E160's `variance_explained`: share,
    perm_mean, perm_p95, n_kcs, n_groups) and, per stratum of `strata` (STRATA's names), within it (E160's
    `variance_explained_within`: <name>_perm_mean, <name>_perm_p95)."""
    rows = []
    for count in counts:
        y = frame['n_odors'] if count == 'record' else n_raw.reindex(frame.index)
        for scope in scopes:
            f = frame[cls] if scope == 'all' else frame[cls].where(frame['n_odors'] >= 1)
            ve = E.variance_explained(f, y, n_perm, seed)
            row = dict(cls=cls, count=count, scope=scope, of_record=bool(count == 'record' and scope == 'all'), **ve)
            for s in strata:
                vw = E.variance_explained_within(f, y, frame[STRATA[s]], n_perm, seed)
                row[f'{s}_perm_mean'] = vw['within_perm_mean']
                row[f'{s}_perm_p95'] = vw['within_perm_p95']
                row[f'{s}_share'] = vw['share']
            rows.append(row)
    return rows


def _model_runs(model: Tuple[str, str]) -> Dict[str, object]:
    k = ('runs', model)
    if k not in _C:
        _C[k] = E.setting_runs(model[1], E.input_of(W_READING), WIRINGS)
    return _C[k]


def _run_files(runs: Iterable) -> List[dict]:
    out = {}
    for run in runs:
        for f in getattr(run, 'files', []) or []:
            out[_rel(f['path'])] = dict(path=_rel(f['path']), bytes=int(f['bytes']), sha256=f['sha256'])
    return [out[k] for k in sorted(out)]


def _compare(mine: float, theirs: float) -> Tuple[float, bool]:
    if (pd.isna(mine) and pd.isna(theirs)):
        return 0.0, True
    d = abs(float(mine) - float(theirs))
    return d, bool(float(mine) == float(theirs) or d <= IDENTITY_TOL)


def identity_w_and_zone(log=print) -> Tuple[pd.DataFrame, pd.DataFrame, List[dict]]:
    """Identities 2 and 3 on the same runs: part W's five classes of record (E160's `kc_classes`, APL weights by
    E160's `apl_weights`) and the zone read's hemibrain thirds and sectors (`class_rows` on `lineage_frame`, within KC
    type), for the family held and A1, against E160's part_w_variance.csv and part_zone_variance.csv. Returns the two
    tables and the runs' files."""
    t0 = time.time()
    pw = pd.read_csv(_e160_file('part_w_variance.csv'))
    pw = pw[pw.of_record.astype(str).str.lower().eq('true')].set_index(['model', 'wiring', 'cls'])
    pz = pd.read_csv(_e160_file('part_zone_variance.csv'))
    pz = pz[pz.calyx == CALYX].set_index(['model', 'wiring', 'family', 'count', 'scope'])
    od = E.reading_odors(W_READING)
    kcs = model_kcs()
    wrows, zrows, runs_all = [], [], []
    for model in W_MODELS:
        runs = _model_runs(model)
        for w, run in runs.items():
            runs_all.append(run)
            pop = E.values_at(run, W_READING, w)
            rec_w, _ = E.apl_weights(w)
            cl = E.kc_classes(run, od, pop.responds, apl_weights=rec_w)
            fr = lineage_frame(run, pop.responds, od, kcs)
            for c in W_CLASSES:
                fr[c] = cl[c].reindex(fr.index)
            if not fr['n_odors'].equals(cl['n_odors'].reindex(fr.index)):
                raise RuntimeError(f'{model[1]} {w}: the frame\'s numbers of odors differ from kc_classes\'')
            for c in W_CLASSES:
                r = class_rows(fr, c, None, strata=(), counts=('record',), scopes=('all',))[0]
                s = pw.loc[(model[1], w, c)]
                for col in ('share', 'perm_mean', 'perm_p95', 'n_kcs', 'n_groups'):
                    d, ok = _compare(r[col], float(s[col]))
                    wrows.append(dict(key=_key('id2', model[1], w, c, col), model=model[1], wiring=w, cls=c,
                                      column=col, mine=r[col], saved=float(s[col]), abs_diff=d, passed=ok))
            n_raw = raw_counts(run, w, od)
            for fam in ZONE_IDENTITY_FAMILIES:
                for r in class_rows(fr, fam, n_raw, strata=('within',)):
                    s = pz.loc[(model[1], w, fam, r['count'], r['scope'])]
                    pairs = [('share', 'share'), ('perm_mean', 'perm_mean'), ('perm_p95', 'perm_p95'),
                             ('within_perm_mean', 'within_perm_mean'), ('within_perm_p95', 'within_perm_p95'),
                             ('n_kcs', 'n_kcs'), ('n_groups', 'n_groups')]
                    for mine_col, col in pairs:
                        d, ok = _compare(r[mine_col], float(s[col]))
                        zrows.append(dict(key=_key('id3', model[1], w, fam, r['count'], r['scope'], col),
                                          model=model[1], wiring=w, family=fam, count=r['count'], scope=r['scope'],
                                          column=col, mine=r[mine_col], saved=float(s[col]), abs_diff=d, passed=ok))
            log(f'identities 2 and 3: {model[1]} {w} ({time.time() - t0:.0f} s)')
    return pd.DataFrame(wrows), pd.DataFrame(zrows), _run_files(runs_all)


def identities(log=print) -> dict:
    """Part L's three identities (IDENTITIES), before the lock: writes identity_counts.csv, identity_w.csv,
    identity_zone.csv, identity_run_files.csv and identity.json (passed, per identity, the largest difference). Reads
    no share by lineage."""
    t0 = time.time()
    kcs = model_kcs()
    counts = count_rows(lineage_table(), zone_parquet(), model_ids=list(kcs.index))
    wtab, ztab, files = identity_w_and_zone(log)
    outs = _write_outputs({'identity_counts.csv': counts, 'identity_w.csv': wtab, 'identity_zone.csv': ztab,
                           'identity_run_files.csv': pd.DataFrame(files)})
    idc = counts[counts.role == 'identity']
    rec = dict(experiment=EXPERIMENT, part='identities', script=SCRIPT,
               passed=bool(idc.passed.all() and wtab.passed.all() and ztab.passed.all()),
               identity_1=dict(passed=bool(idc.passed.all()), n=int(len(idc)),
                               failed=idc.loc[~idc.passed, 'what'].tolist()),
               beside_1={r['what']: dict(entry=json.loads(r['entry']), mine=json.loads(r['mine']), same=r['passed'])
                         for r in counts[counts.role == 'beside'].to_dict('records')},
               identity_2=dict(passed=bool(wtab.passed.all()), n=int(len(wtab)),
                               max_abs_diff=float(wtab.abs_diff.max()) if len(wtab) else None,
                               wirings={m: sorted(set(wtab[wtab.model == m].wiring)) for m in set(wtab.model)}),
               identity_3=dict(passed=bool(ztab.passed.all()), n=int(len(ztab)),
                               max_abs_diff=float(ztab.abs_diff.max()) if len(ztab) else None),
               n_run_files=len(files), outputs=outs, lineage_sha256=lineage_table().attrs['sha256'],
               commits={k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))},
               seconds=round(time.time() - t0, 1), host=_host(), time=_now())
    _write_json(results_dir() / 'identity.json', rec)
    log(f"identities: {'passed' if rec['passed'] else 'FAILED'} (1: {rec['identity_1']['passed']}, "
        f"2: {rec['identity_2']['passed']}, 3: {rec['identity_3']['passed']})")
    return rec


# ---------------------------------------------------------------------------
# part L: the lock

def stats_written() -> List[str]:
    """Any statistic by lineage already written in results/ (the lock comes before every part)."""
    found = []
    for pat in ('part_*', 'score*', 'provenance_part_*'):
        found += [str(p) for p in results_dir().glob(pat)]
    return sorted(found)


def lock_contents(ident: Mapping) -> dict:
    rec = dict(
        experiment=EXPERIMENT, step='lock (part L)', script=SCRIPT, planner=PLANNER, entry=ENTRY,
        canonical_name=CANONICAL_NAME,
        commits={k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))},
        definitions=DEFINITIONS, lineages=list(LINEAGES), calyx=CALYX, wirings=list(WIRINGS), real=REAL,
        redrawn=list(REDRAWN), models=[list(m) for m in W_MODELS], reading=W_READING,
        other_readings=list(OTHER_READINGS), w_classes=list(W_CLASSES), zone_families=list(ZONE_FAMILIES),
        cell=CELL, axes=list(AXES), strata={k: v for k, v in STRATA.items()}, w_strata=list(W_STRATA),
        g_strata=list(G_STRATA), t_strata=list(T_STRATA),
        permutations=dict(w=N_PERMUTATIONS, table=N_PERM_TABLE, seed=SEED, percentile=PERCENTILE),
        thresholds=dict(carries=CARRIES_SHARE, need={str(n): E.need_of(n) for n in range(1, 9)},
                        min_class_wirings=E.MIN_CLASS_WIRINGS, proxy_match=PROXY_MATCH,
                        proxy_no_match=PROXY_NO_MATCH, identity_tol=IDENTITY_TOL),
        reading_names=READING_NAMES, outcomes=OUTCOMES, outcome_order=list(OUTCOME_ORDER), outcome_rule=OUTCOME_RULE,
        chances=CHANCES, beside=BESIDE, identities_defined=IDENTITIES,
        entry_counts=ENTRY_COUNTS, entry_crosstab=ENTRY_CROSSTAB, entry_beside=ENTRY_BESIDE,
        identities=dict(passed=ident['passed'], identity_1=ident['identity_1'], identity_2=ident['identity_2'],
                        identity_3=ident['identity_3'], beside_1=ident['beside_1'],
                        identity_json_sha256=_sha256_file(results_dir() / 'identity.json')),
        open_points=[dict(p) for p in OPEN_POINTS], holds=list(HOLDS),
        files=_file_record(input_files()),
        run_files=json.loads(json.dumps(pd.read_csv(results_dir() / 'identity_run_files.csv').to_dict('records'))),
        code_files=_file_record({c: H.HERE / c for c in CODE_FILES}),
        host=_host(), time=_now())
    rec = json.loads(json.dumps(_jsonable(rec)))
    rec['sha256'] = _lock_sha(rec)
    return rec


def make_lock(log=print) -> dict:
    """Writes the lock (experiments/E172_lock.json and results/E172_kc_lineages/lock.json, the same bytes, 'sha256' of
    its contents) after identities that pass; refuses a different existing lock, failed or missing identities, or any
    statistic by lineage written before it. Then commit experiments/E172_lock.json."""
    ip = results_dir() / 'identity.json'
    if not ip.exists():
        raise PermissionError('no identity.json: run --part identities first')
    ident = json.loads(ip.read_text())
    if not ident.get('passed'):
        raise RuntimeError('the identities fail: (z), it stops at the lock')
    rec = lock_contents(ident)
    old_p = LOCK_COPY if LOCK_COPY.exists() else (lock_path() if lock_path().exists() else None)
    if old_p is not None:
        old = json.loads(old_p.read_text())
        if old.get('sha256') == rec['sha256']:
            log(f'{old_p} exists with these contents: not rewritten')
            return old
        raise RuntimeError(f'{old_p} exists and differs: the lock is not rewritten')
    found = stats_written()
    if found:
        raise PermissionError(f'statistics exist before the lock ({found[:3]}): the lock comes first')
    txt = json.dumps(rec, indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    lock_path().write_text(txt)
    log(f'wrote {LOCK_COPY} and {lock_path()} (sha256 {rec["sha256"]}); commit {LOCK_COPY.name} before any other part')
    return rec


def check_lock_constants(lock: Mapping) -> None:
    """The code's constants are the lock's (ValueError otherwise)."""
    bad = []
    if lock.get('permutations') != dict(w=N_PERMUTATIONS, table=N_PERM_TABLE, seed=SEED, percentile=PERCENTILE):
        bad.append('permutations')
    if [p.get('id') for p in lock.get('open_points') or []] != [p['id'] for p in OPEN_POINTS]:
        bad.append('open points')
    if lock.get('wirings') != list(WIRINGS) or lock.get('models') != [list(m) for m in W_MODELS]:
        bad.append('wirings or models')
    th = lock.get('thresholds') or {}
    if (th.get('carries'), th.get('proxy_match'), th.get('proxy_no_match')) != (CARRIES_SHARE, PROXY_MATCH,
                                                                                  PROXY_NO_MATCH):
        bad.append('thresholds')
    if lock.get('strata') != dict(STRATA):
        bad.append('strata')
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")


def require_lock(check: bool = True, copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock: LOCK_COPY committed with no uncommitted change, the same bytes as the shared copy, its
    sha256 its contents'; with `check` its input files unchanged and the code's constants the lock's (a changed code
    file is printed, not refused). PermissionError before; ValueError for a changed file, constant or sha256."""
    from kcq import stage_readings as R
    copy = LOCK_COPY if copy is None else Path(copy)
    if not copy.exists():
        raise PermissionError(f'{copy.name}: no lock yet (--part lock, then commit it)')
    if not R._committed(copy):
        raise PermissionError(f'{copy.name} is not committed (or has uncommitted changes)')
    shared = lock_path() if shared is None else Path(shared)
    if not shared.exists() or shared.read_bytes() != copy.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {copy.name}')
    lock = json.loads(copy.read_text())
    if lock.get('sha256') != _lock_sha(lock):
        raise ValueError(f'{copy.name}: its sha256 does not match its contents')
    if check:
        for name, e in (lock.get('files') or {}).items():
            if _sha256_file(_abs(e['path'])) != e['sha256']:
                raise ValueError(f"{name} ({e['path']}) differs from the lock's sha256")
        for name, e in (lock.get('code_files') or {}).items():
            p = _abs(e['path'])
            if p.exists() and _sha256_file(p) != e['sha256']:
                print(f"note: {name} changed since the lock (its sha256 {e['sha256'][:12]}); recorded in provenance",
                      flush=True)
        check_lock_constants(lock)
    return lock


def check_run_files(runs: Iterable, lock: Mapping) -> List[str]:
    """The runs' files against the lock's run_files: ValueError for a file whose sha256 differs; the files the lock
    does not list are returned (recorded in provenance)."""
    saved = {e['path']: e['sha256'] for e in lock.get('run_files') or []}
    extra = []
    for e in _run_files(runs):
        if e['path'] in saved:
            if saved[e['path']] != e['sha256']:
                raise ValueError(f"{e['path']} differs from the lock's run files")
        else:
            extra.append(e['path'])
    return extra


# ---------------------------------------------------------------------------
# the planner's rulings on the open points

def rulings_contents() -> dict:
    note = H.shared_dir() / RULINGS_NOTE
    return json.loads(json.dumps(_jsonable(dict(
        experiment=EXPERIMENT, record="the planner's rulings on the lock's open points, before parts T to K",
        planner=RULINGS_PLANNER, ruled=RULED, rulings=RULINGS,
        note=RULINGS_NOTE, note_sha256=_sha256_file(note) if note.exists() else None,
        lock_sha256=_sha256_file(LOCK_COPY), host=_host(), time=_now(),
        commits={k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))}))))


def make_rulings_record(log=print) -> dict:
    """Writes experiments/E172_rulings.json and results/E172_kc_lineages/rulings.json (the same bytes) from RULINGS,
    which must rule on every open point; refuses to rewrite one that differs in its rulings. Then commit the copy."""
    require_lock(check=False)
    lack = [p['id'] for p in OPEN_POINTS if p['id'] not in RULINGS]
    if lack or not RULINGS_PLANNER or not RULED:
        raise PermissionError(f'RULINGS, RULINGS_PLANNER and RULED are not filled (no ruling on {lack})')
    rec = rulings_contents()
    shared = results_dir() / RULINGS_NAME
    old_p = RULINGS_COPY if RULINGS_COPY.exists() else (shared if shared.exists() else None)
    if old_p is not None:
        old = json.loads(old_p.read_text())
        if old.get('rulings') == rec['rulings']:
            log(f'{old_p} exists with these rulings: not rewritten')
            return old
        raise RuntimeError(f'{old_p} exists and differs: the rulings record is not rewritten')
    txt = json.dumps(rec, indent=1) + '\n'
    RULINGS_COPY.write_text(txt)
    shared.write_text(txt)
    log(f'wrote {RULINGS_COPY} and {shared}; commit {RULINGS_COPY.name} before parts T to K')
    return rec


def require_rulings() -> dict:
    """The committed rulings' record (committed, the same bytes as the shared copy, its rulings the code's RULINGS,
    every open point ruled), with its sha256; PermissionError otherwise. Parts T to K refuse without it."""
    from kcq import stage_readings as R
    if not RULINGS_COPY.exists():
        raise PermissionError(f'{RULINGS_COPY.name}: no rulings record yet (the planner rules on the open points; '
                              '--part rulings, then commit it)')
    if not R._committed(RULINGS_COPY):
        raise PermissionError(f'{RULINGS_COPY.name} is not committed (or has uncommitted changes)')
    shared = results_dir() / RULINGS_NAME
    if not shared.exists() or shared.read_bytes() != RULINGS_COPY.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {RULINGS_COPY.name}')
    rec = json.loads(RULINGS_COPY.read_text())
    if rec.get('rulings') != json.loads(json.dumps(_jsonable(RULINGS))):
        raise ValueError("the code's RULINGS differ from the committed record")
    if [p['id'] for p in OPEN_POINTS if p['id'] not in rec.get('rulings', {})]:
        raise PermissionError('the rulings record does not rule on every open point')
    rec['sha256'] = _sha256_file(RULINGS_COPY)
    return rec


def _require_all() -> Tuple[dict, dict]:
    lock = require_lock()
    rul = require_rulings()
    lineage_table(lock['files']['lineage_table']['sha256'])
    return lock, rul


def _provenance(part: str, lock: Mapping, rul: Mapping, t0: float, outputs: Mapping, **extra) -> dict:
    prov = dict(experiment=EXPERIMENT, part=part, script=SCRIPT, host=_host(), time=_now(),
                seconds=round(time.time() - t0, 1), commits=H.code_commits(), lock_sha256=lock['sha256'],
                rulings_sha256=rul['sha256'], outputs=dict(outputs), **extra)
    _write_json(results_dir() / f'provenance_part_{part}.json', prov)
    return prov


# ---------------------------------------------------------------------------
# part T, the table against the calyx

def proxy_match(groups: pd.Series, lineage: pd.Series, kc_class: pd.Series, confident: pd.Series) -> dict:
    """The clone proxy against the lineages (by KC, aligned indexes): the one-to-one matching of the groups to the
    lineages with the largest summed agreement over the labelled KCs with a lineage (scipy's linear_sum_assignment),
    the overall agreement, and per class the share of its confident KCs in their lineage's group with its verdict
    ('matches' at PROXY_MATCH or more, 'does not match' under PROXY_NO_MATCH, 'partly' between); a matching of each
    class's own beside. Returns dict(mapping, agreement, n, classes: {class: {...}})."""
    from scipy.optimize import linear_sum_assignment
    ok = groups.notna() & lineage.notna()
    g, l = groups[ok].astype(str), lineage[ok].astype(str)

    def matching(gg, ll):
        ct = pd.crosstab(gg, ll)
        r, c = linear_sum_assignment(-ct.to_numpy(dtype=float))
        return {str(ct.index[i]): str(ct.columns[j]) for i, j in zip(r, c)}, \
            float(ct.to_numpy()[r, c].sum() / max(len(gg), 1))

    mapping, agree = matching(g, l)
    out = dict(mapping=mapping, agreement=agree, n=int(ok.sum()), classes={})
    cls = kc_class[ok].astype(str)
    conf = confident[ok].fillna(False).astype(bool)
    for k in sorted(set(cls)):
        m = (cls == k).to_numpy()
        mc = m & conf.to_numpy()
        share = float(np.mean(g[mc].map(mapping).to_numpy() == l[mc].to_numpy())) if mc.any() else float('nan')
        own_map, own_agree = matching(g[m], l[m]) if m.sum() else ({}, float('nan'))
        own = float(np.mean(g[mc].map(own_map).to_numpy() == l[mc].to_numpy())) if mc.any() else float('nan')
        out['classes'][k] = dict(n=int(m.sum()), n_confident=int(mc.sum()), share=share,
                                 verdict=proxy_verdict(share), own_mapping=own_map, own_share=own,
                                 own_verdict=proxy_verdict(own))
    return out


def proxy_verdict(share: float) -> str:
    if not np.isfinite(share):
        return 'not read'
    return 'matches' if share >= PROXY_MATCH else ('does not match' if share < PROXY_NO_MATCH else 'partly')


def _v_stat(other_codes: np.ndarray, n_other: int):
    """A statistic for `label_against`: Cramer's V of the labels with a fixed other coding."""
    return lambda c, n: v_codes(c, other_codes, n, n_other)


def lineage_v_table(kcs: pd.DataFrame, column: str, strata: Sequence[str] = T_STRATA, n_perm: int = N_PERM_TABLE,
                    seed: int = SEED) -> dict:
    """Cramer's V of lineage by `column` over the KCs with both, against the lineages permuted within each of
    `strata`."""
    x = kcs[kcs['lineage'].notna() & kcs[column].notna()]
    oc, ou = pd.factorize(x[column].astype(str), sort=True)
    st = {s: (None if STRATA[s] is None else x[STRATA[s]]) for s in strata}
    return label_against(x['lineage'], _v_stat(oc, len(ou)), st, n_perm, seed)


def lineage_axis_table(kcs: pd.DataFrame, axis: str, strata: Sequence[str] = T_STRATA, n_perm: int = N_PERM_TABLE,
                       seed: int = SEED) -> dict:
    """The share of the variance of the KCs' coordinate `axis` that the lineage explains, against permutations."""
    x = kcs[kcs['lineage'].notna() & kcs[axis].notna()]
    v = x[axis].to_numpy(dtype=float)
    st = {s: (None if STRATA[s] is None else x[STRATA[s]]) for s in strata}
    return label_against(x['lineage'], lambda c, n: between_share(v, c, n), st, n_perm, seed)


def crosstab_rows(kcs: pd.DataFrame, column: str, scope: str) -> List[dict]:
    x = kcs[kcs['lineage'].notna() & kcs[column].notna()]
    ct = pd.crosstab(x[column].astype(str), x['lineage'].astype(str))
    rows = []
    for v in ct.index:
        for g in ct.columns:
            n = int(ct.loc[v, g])
            rows.append(dict(key=_key('tx', scope, column, v, g), scope=scope, column=column, value=v, lineage=g, n=n,
                             share_of_value=n / max(int(ct.loc[v].sum()), 1),
                             share_of_lineage=n / max(int(ct[g].sum()), 1)))
    return rows


def part_t(log=print) -> dict:
    """Part T (after the lock and the rulings): coverage of the model's KCs by type; the lineages by KC type (the
    wiring's and the table's), by each zone family and the cell, and along each axis of the calyx's frame, against
    1,000 permutations among all and within KC type (the model's KCs of record, the zone table's beside); the lineages
    against part W's classes of record on the eight wirings (claw number, the APL weight, the lead glomerulus: E160's
    `kc_classes` with no soma response given, point 3); the clone proxy's match. Writes part_t_coverage.csv,
    part_t_crosstabs.csv, part_t_place.csv, part_t_classes.csv, part_t_proxy.csv and part_t_record.json."""
    lock, rul = _require_all()
    t0 = time.time()
    kcs = model_kcs()
    cov = []
    for t, x in kcs.groupby('kc_type'):
        cov.append(dict(key=_key('cov', 'kc_type', t), by='kc_type', value=t, n=int(len(x)),
                        n_with_lineage=int(x.lineage.notna().sum()), share=float(x.lineage.notna().mean())))
    if 'zone_kc_subtype' in kcs.columns:
        for t, x in kcs.groupby(kcs['zone_kc_subtype'].fillna('none')):
            cov.append(dict(key=_key('cov', 'subtype', t), by='zone_kc_subtype', value=t, n=int(len(x)),
                            n_with_lineage=int(x.lineage.notna().sum()), share=float(x.lineage.notna().mean())))
    cov.append(dict(key='cov_all', by='all', value='all', n=int(len(kcs)), n_with_lineage=int(kcs.lineage.notna().sum()),
                    share=float(kcs.lineage.notna().mean())))
    zt = zone_parquet()
    zkcs = kcs_frame(list(zt.index), ['?'] * len(zt), lineage_table(), zt)   # the zone table's KCs (no model type)
    place, xt = [], []
    for scope, frame, strata in (('model', kcs, T_STRATA), ('zone_table', zkcs, ('all',))):
        cols = (['kc_type', 'fine_type'] if scope == 'model' else ['fine_type']) + list(ZONE_FAMILIES) + [CELL]
        for c in cols:
            # permutations within KC type keep the cross-tab with KC type itself: among all only
            r = lineage_v_table(frame, c, ('all',) if c == 'kc_type' else strata)
            place.append(dict(key=_key('tp', scope, 'v', c), scope=scope, stat='cramers_v', against=c, **r))
            xt += crosstab_rows(frame, c, scope)
        for a in AXES:
            if a in frame.columns:
                r = lineage_axis_table(frame, a, strata)
                place.append(dict(key=_key('tp', scope, 'axis', a), scope=scope, stat='axis_share', against=a, **r))
    log(f'part T place: {time.time() - t0:.0f} s')
    od = E.reading_odors(W_READING)
    runs = _model_runs(FAMILY_HELD)
    extra = check_run_files(runs.values(), lock)
    crow = []
    for w, run in runs.items():
        rec_w, _ = E.apl_weights(w)
        ids = np.asarray(run.conditions['on']['spike_counts'].index.get_level_values('kc_id'))
        none = pd.DataFrame(np.nan, index=pd.Index(ids, name='kc_id'), columns=od)
        cl = E.kc_classes(run, od, none, apl_weights=rec_w)
        fr = kcs.reindex(cl.index).copy()
        for c in ('n_claws', 'apl_weight', 'lead_glomerulus'):
            fr[c] = cl[c].to_numpy(dtype=object)
            r = lineage_v_table(fr, c, T_STRATA)
            crow.append(dict(key=_key('tc', w, c), wiring=w, cls=c, **r))
            for x in crosstab_rows(fr, c, w):
                xt.append(dict(x, key=_key('txc', w, c, x['value'], x['lineage'])))
        log(f'part T classes {w}: {time.time() - t0:.0f} s')
    px = pd.read_parquet(proxy_file())
    px = px[px.calyx == CALYX].set_index('kc_id')
    lin = lineage_table()['lineage'].reindex(px.index)
    pm = proxy_match(px['clone_proxy'], lin, px['kc_class_group'], px['clone_proxy_confident'])
    prow = [dict(key=_key('tpx', k), kc_class=k, scope='all_rows', mapping=json.dumps(pm['mapping']), **{
        kk: (json.dumps(v) if isinstance(v, dict) else v) for kk, v in c.items()}) for k, c in pm['classes'].items()]
    pm_model = proxy_match(px['clone_proxy'].reindex(kcs.index), kcs['lineage'],
                           px['kc_class_group'].reindex(kcs.index), px['clone_proxy_confident'].reindex(kcs.index))
    prow += [dict(key=_key('tpx', 'model', k), kc_class=k, scope='model_kcs', mapping=json.dumps(pm_model['mapping']),
                  **{kk: (json.dumps(v) if isinstance(v, dict) else v) for kk, v in c.items()})
             for k, c in pm_model['classes'].items()]
    place_df, cls_df = pd.DataFrame(place), pd.DataFrame(crow)
    outs = _write_outputs({'part_t_coverage.csv': pd.DataFrame(cov), 'part_t_crosstabs.csv': pd.DataFrame(xt),
                           'part_t_place.csv': place_df, 'part_t_classes.csv': cls_df,
                           'part_t_proxy.csv': pd.DataFrame(prow)})
    mp = place_df[place_df.scope == 'model']
    rec = dict(
        coverage=dict(n_model_kcs=int(len(kcs)), n_with_lineage=int(kcs.lineage.notna().sum())),
        place={f"{r['stat']}|{r['against']}": dict(value=r['value'], all_p95=r.get('all_perm_p95'),
                                                     within_p95=r.get('within_perm_p95'),
                                                     above_within=r.get('within_above'))
               for r in mp.to_dict('records')},
        classes={c: dict(v_mean=float(x.value.mean()), n_above_within=int(x.within_above.sum()),
                         n_wirings=int(len(x))) for c, x in cls_df.groupby('cls')},
        proxy=dict(mapping=pm['mapping'], agreement=pm['agreement'],
                   classes={k: dict(share=c['share'], verdict=c['verdict'], own_share=c['own_share'],
                                    own_verdict=c['own_verdict']) for k, c in pm['classes'].items()}),
        run_files_not_in_lock=extra)
    _write_json(results_dir() / 'part_t_record.json', rec)
    prov = _provenance('t', lock, rul, t0, outs, n_permutations=N_PERM_TABLE, seed=SEED)
    return dict(record=rec, provenance=prov)


# ---------------------------------------------------------------------------
# part G, the lineages in the wiring

def wiring_claws(wiring: str) -> pd.DataFrame:
    """A wiring's claws (E90's `unit_meta`, the saved runs' units metadata, in the wiring's claw order): kc_id and
    glomerulus."""
    from experiments import E90_model_stages as E90
    m = E90.unit_meta(wiring)
    return pd.DataFrame({'kc_id': np.asarray(m['kc_of_claw']).astype(np.int64),
                         'glomerulus': np.asarray(m['claw_glomerulus']).astype(str)})


def wiring_boutons(wiring: str, claws: pd.DataFrame) -> np.ndarray:
    """Each claw's bouton as the wiring names it (kcq.stage_readings' `claw_boutons` of E90's `wiring_matrix`, one
    fixed-parameter run of the bouton base per wiring; point 5), checked against `claws` (the same KCs and glomeruli
    in the same order; RuntimeError otherwise)."""
    from experiments import E90_model_stages as E90
    from kcq import stage_readings as R
    W = E90.wiring_matrix(wiring)
    if not np.array_equal(np.asarray(W.index.get_level_values('kc_id')).astype(np.int64), claws.kc_id.to_numpy()) or \
            not np.array_equal(np.asarray(E90.glomerulus_of_claws(W)).astype(str), claws.glomerulus.to_numpy()):
        raise RuntimeError(f"{wiring}: the wiring's claws differ from its units metadata")
    return R.claw_boutons(W)


def wiring_statistic(claws: pd.DataFrame, kcs: pd.DataFrame, strata: Sequence[str] = G_STRATA,
                     n_perm: int = N_PERM_TABLE, seed: int = SEED) -> dict:
    """Part G's statistic on one wiring: Cramer's V between a claw's glomerulus and its KC's lineage over the claws of
    the KCs with a lineage (`kcs` by kc_id), against the lineages permuted among those KCs `n_perm` times at `seed`
    within each of `strata` (STRATA's names; a KC's claws move with it): value, n_claws, n_kcs and per stratum
    <s>_perm_mean, <s>_perm_p95, <s>_above."""
    lin = kcs['lineage']
    with_l = kcs.index[lin.notna().to_numpy()]
    pos = pd.Index(with_l).get_indexer(claws['kc_id'].to_numpy())
    keep = pos >= 0
    cpos = pos[keep]
    gc, gu = pd.factorize(claws.loc[keep, 'glomerulus'].astype(str), sort=True)
    lc, lu = pd.factorize(lin.reindex(with_l).astype(str), sort=True)
    out = dict(value=v_codes(gc, lc[cpos], len(gu), len(lu)), n_claws=int(keep.sum()), n_kcs=int(len(with_l)),
               n_glomeruli=int(len(gu)))
    for s in strata:
        groups = strata_groups(None if STRATA[s] is None else kcs.loc[with_l, STRATA[s]].to_numpy())
        rng = np.random.default_rng(seed)
        perms = [v_codes(gc, permute_within(lc, groups, rng)[cpos], len(gu), len(lu)) for _ in range(int(n_perm))]
        ps = perm_summary(out['value'], perms)
        out.update({f'{s}_perm_mean': ps['perm_mean'], f'{s}_perm_p95': ps['perm_p95'], f'{s}_above': ps['above']})
    return out


def sample_differently(real: Mapping) -> dict:
    """The names of part G on the real wiring: 'sample differently' above the within-type permutations' 95th
    percentile, 'beyond place' above those within KC type and sector."""
    return dict(sample_differently=bool(real['within_above']), beyond_place=bool(real['place_above']))


def lineage_blind(redrawn: Sequence[Mapping], stratum: str = 'within') -> dict:
    """'Lineage-blind' (the re-drawn wirings): at most one lies above its own permutations' 95th percentile (within KC
    type, point 11; any stratum beside)."""
    n = int(sum(bool(r[f'{stratum}_above']) for r in redrawn))
    return dict(blind=bool(n <= 1), n_above=n, n=int(len(redrawn)), stratum=stratum)


def glomerulus_shares(claws: pd.DataFrame, kcs: pd.DataFrame) -> pd.DataFrame:
    """Per glomerulus and lineage: the claws, the glomerulus's share of the lineage's claws, its share of all claws
    with a lineage, and their ratio."""
    x = claws.assign(lineage=kcs['lineage'].reindex(claws.kc_id).to_numpy(dtype=object)).dropna(subset=['lineage'])
    ct = pd.crosstab(x.glomerulus, x.lineage)
    tot = ct.sum(axis=1) / ct.to_numpy().sum()
    rows = []
    for gl in ct.index:
        for g in ct.columns:
            s = float(ct.loc[gl, g] / ct[g].sum())
            rows.append(dict(glomerulus=gl, lineage=g, n_claws=int(ct.loc[gl, g]), share_of_lineage=s,
                             share_of_all=float(tot[gl]), ratio=s / float(tot[gl]) if tot[gl] > 0 else np.nan))
    return pd.DataFrame(rows)


def lead_by_lineage(shares: pd.DataFrame) -> pd.DataFrame:
    """Per lineage (point 4): the glomerulus with the largest share of its claws (ties to the lower name), that share,
    and the glomerulus's share of the other lineages' claws."""
    rows = []
    for g, x in shares.groupby('lineage'):
        top = x.sort_values(['share_of_lineage', 'glomerulus'], ascending=[False, True]).iloc[0]
        others = shares[(shares.glomerulus == top.glomerulus) & (shares.lineage != g)]
        n_other = shares[shares.lineage != g].n_claws.sum()
        rows.append(dict(lineage=g, glomerulus=top.glomerulus, share_of_lineage=float(top.share_of_lineage),
                         share_of_other_lineages=float(others.n_claws.sum() / n_other) if n_other else np.nan))
    return pd.DataFrame(rows)


def bouton_table(claws: pd.DataFrame, boutons: np.ndarray, kcs: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Point 13: the claws by glomerulus, bouton and lineage, and per glomerulus with two or more boutons Cramer's V of
    bouton by lineage among its claws."""
    x = claws.assign(bouton=np.asarray(boutons).astype(str),
                     lineage=kcs['lineage'].reindex(claws.kc_id).to_numpy(dtype=object)).dropna(subset=['lineage'])
    counts = x.groupby(['glomerulus', 'bouton', 'lineage']).size().rename('n_claws').reset_index()
    vs = []
    for gl, y in x.groupby('glomerulus'):
        nb = y.bouton.nunique()
        vs.append(dict(glomerulus=gl, n_boutons=int(nb), n_claws=int(len(y)),
                       cramers_v=cramers_v(y.bouton, y.lineage) if nb >= 2 else np.nan))
    return counts, pd.DataFrame(vs)


def part_g(log=print) -> dict:
    """Part G (after the lock and the rulings; no model value): `wiring_statistic` on the eight wirings, the names
    (sample differently, beyond place, lineage-blind) and, beside, the glomeruli's shares, the lead glomerulus by
    lineage and the boutons by lineage. Writes part_g_statistic.csv, part_g_glomeruli.csv, part_g_lead.csv,
    part_g_boutons.csv, part_g_bouton_v.csv and part_g_record.json."""
    lock, rul = _require_all()
    t0 = time.time()
    kcs = model_kcs()
    stat, gsh, lead, bcount, bv = [], [], [], [], []
    for w in WIRINGS:
        claws = wiring_claws(w)
        r = wiring_statistic(claws, kcs)
        stat.append(dict(key=_key('g', w), wiring=w, real=bool(w == REAL), **r))
        sh = glomerulus_shares(claws, kcs)
        gsh.append(sh.assign(wiring=w))
        lead.append(lead_by_lineage(sh).assign(wiring=w))
        c, v = bouton_table(claws, wiring_boutons(w, claws), kcs)
        bcount.append(c.assign(wiring=w))
        bv.append(v.assign(wiring=w))
        log(f'part G {w}: V {r["value"]:.4f} ({time.time() - t0:.0f} s)')
    st = pd.DataFrame(stat)
    real = st[st.wiring == REAL].iloc[0].to_dict()
    red = st[st.wiring != REAL].to_dict('records')
    rec = dict(real=dict(value=real['value'], within_p95=real['within_perm_p95'], place_p95=real['place_perm_p95'],
                         all_p95=real['all_perm_p95']),
               **sample_differently(real), lineage_blind=lineage_blind(red),
               lineage_blind_beside={s: lineage_blind(red, s) for s in G_STRATA if s != 'within'},
               not_blind=[r['wiring'] for r in red if r['within_above']])
    outs = _write_outputs({'part_g_statistic.csv': st, 'part_g_glomeruli.csv': pd.concat(gsh, ignore_index=True),
                           'part_g_lead.csv': pd.concat(lead, ignore_index=True),
                           'part_g_boutons.csv': pd.concat(bcount, ignore_index=True),
                           'part_g_bouton_v.csv': pd.concat(bv, ignore_index=True)})
    _write_json(results_dir() / 'part_g_record.json', rec)
    prov = _provenance('g', lock, rul, t0, outs, n_permutations=N_PERM_TABLE, seed=SEED)
    if not rec['lineage_blind']['blind']:
        log(f"part G: the re-drawn wirings are NOT lineage-blind ({rec['not_blind']}): report before part W")
    return dict(record=rec, provenance=prov)


# ---------------------------------------------------------------------------
# part W, lineage as a class of the model's co-responders

def verdict_row(x: pd.DataFrame) -> dict:
    """The verdicts over a model's wirings (rows of `class_rows`): E160's class (on the permutations among all KCs),
    and whether it stands within KC type, beyond place and within the fine type (the same count against those
    permutations' 95th percentile)."""
    s = x.share.to_numpy(dtype=float)
    v = E.class_verdict(s, x.perm_p95.to_numpy(dtype=float))
    out = dict(verdict=v['cls'], n_carries=v['n_carries'], n_above_perm=v['n_above_perm'], n_wirings=v['n_wirings'],
               need=v['need'], share_mean=float(np.mean(s)), share_min=float(np.min(s)), share_max=float(np.max(s)),
               perm_p95_mean=float(x.perm_p95.mean()), wirings=' '.join(x.wiring))
    for st, name in (('within', 'stands_within_type'), ('place', 'stands_beyond_place'), ('fine', 'stands_within_fine')):
        col = f'{st}_perm_p95'
        if col in x.columns:
            vw = E.class_verdict(s, x[col].to_numpy(dtype=float))
            out[f'n_above_{st}'] = vw['n_above_perm']
            out[f'verdict_{st}'] = vw['cls']
            out[name] = bool(vw['cls'] != E.NOT_CLASSED and vw['n_above_perm'] >= vw['need'])
    return out


def own_wiring(rows: pd.DataFrame) -> dict:
    """One reading's 'on its own wiring' test (rows of the family held at one reading, one per wiring): the real
    wiring's share above its within-type permutations' 95th percentile and above every re-drawn wiring's share; False
    where the real wiring or every re-drawn one is missing."""
    real = rows[rows.wiring == REAL]
    red = rows[rows.wiring != REAL]
    if not len(real) or not len(red):
        return dict(holds=False, real=None, redrawn_max=None, within_p95=None, read=False)
    r = real.iloc[0]
    hold = bool(r.share > r.within_perm_p95 and r.share > red.share.max())
    return dict(holds=hold, real=float(r.share), redrawn_max=float(red.share.max()),
                redrawn_min=float(red.share.min()), within_p95=float(r.within_perm_p95), read=True)


def on_its_own_wiring(megamat: Mapping, others: Mapping[str, Mapping]) -> dict:
    """'On its own wiring': at megamat's somata and at two or more of the three other readings."""
    n = int(sum(bool(o['holds']) for o in others.values()))
    return dict(holds=bool(megamat['holds'] and n >= 2), megamat=bool(megamat['holds']), n_other=n,
                others={k: bool(v['holds']) for k, v in others.items()})


def part_w(log=print) -> dict:
    """Part W (after the lock, the rulings and parts T and G): lineage as a class at megamat's somata for the family
    held and A1 on every wiring saved (the reading of record and raw counts, all and responding KCs, 200 permutations
    among all, within KC type, within KC type and sector and within the fine type), the verdicts, the real wiring
    against the re-drawn ones, each lineage's shares, and part C's three readings from part_c_n_odors.parquet. Writes
    part_w_variance.csv, part_w_shares.csv, part_w_verdicts.csv, part_w_other_readings.csv,
    part_w_other_verdicts.csv and part_w_record.json."""
    lock, rul = _require_all()
    for p in ('part_t_record.json', 'part_g_record.json'):
        if not (results_dir() / p).exists():
            raise PermissionError(f'{p} missing: parts T and G come before part W')
    t0 = time.time()
    kcs = model_kcs()
    od = E.reading_odors(W_READING)
    rows, shares, runs_all = [], [], []
    for model in W_MODELS:
        runs = _model_runs(model)
        runs_all += list(runs.values())
        for w, run in runs.items():
            pop = E.values_at(run, W_READING, w)
            fr = lineage_frame(run, pop.responds, od, kcs)
            for r in class_rows(fr, CLASS, raw_counts(run, w, od)):
                rows.append(dict(key=_key('w', model[1], w, r['count'], r['scope']), model=model[1], wiring=w, **r))
            for r in E.class_shares(fr[CLASS], fr['n_odors']).to_dict('records'):
                shares.append(dict(key=_key('wsh', model[1], w, r['value']), model=model[1], wiring=w, **r))
            log(f'part W {model[1]} {w}: {time.time() - t0:.0f} s')
    extra = check_run_files(runs_all, lock)
    ve, sh = pd.DataFrame(rows), pd.DataFrame(shares)
    ver = []
    for (m, count, scope), x in ve.groupby(['model', 'count', 'scope'], sort=False):
        ver.append(dict(key=_key('wv', m, count, scope), model=m, count=count, scope=scope,
                        of_record=bool(m == FAMILY_HELD[1] and count == 'record' and scope == 'all'), **verdict_row(x)))
    verdicts = pd.DataFrame(ver)
    # part C's three readings (the family held; part C not read again)
    cn = pd.read_parquet(_e160_file('part_c_n_odors.parquet'))
    cn = cn[cn.model == FAMILY_HELD[1]]
    orows = []
    for (reading, w), x in cn.groupby(['reading', 'wiring'], sort=False):
        y = pd.Series(x['n_odors'].to_numpy(dtype=float), index=x['kc_id'].to_numpy(dtype=np.int64))
        k = kcs.reindex(y.index)
        if (k['kc_type'].astype(str).to_numpy() != x['kc_type'].astype(str).to_numpy()).any():
            raise ValueError(f'part C {reading} {w}: KC types differ from the wiring\'s')
        fr = pd.DataFrame({'n_odors': y, CLASS: k[CLASS], 'kc_type': k['kc_type'], 'kc_type_sector': k['kc_type_sector'],
                           'fine_type': k['fine_type']}, index=y.index)
        r = class_rows(fr, CLASS, None, counts=('record',), scopes=('all',))[0]
        orows.append(dict(key=_key('wc', reading, w), reading=reading, wiring=w, **r))
    other = pd.DataFrame(orows)
    over = [dict(key=_key('wcv', rd), reading=rd, **verdict_row(x)) for rd, x in other.groupby('reading', sort=False)]
    fam = ve[(ve.model == FAMILY_HELD[1]) & ve.of_record]
    own_m = own_wiring(fam)
    own_o = {rd: own_wiring(other[other.reading == rd]) for rd in OTHER_READINGS}
    rec_row = verdicts[verdicts.of_record].iloc[0].to_dict()
    mean_sh = sh[sh.model == FAMILY_HELD[1]].groupby('value')[['share_kcs', 'share_responses', 'share_coresponses',
                                                               'coresponses_over_kcs']].mean()
    rec = dict(of_record=rec_row,
               beside={f"{r['model']}|{r['count']}|{r['scope']}": dict(
                   verdict=r['verdict'], stands_within_type=r.get('stands_within_type'),
                   stands_beyond_place=r.get('stands_beyond_place'), share_mean=r['share_mean'])
                   for r in ver if not r['of_record']},
               own_wiring=on_its_own_wiring(own_m, own_o), own_wiring_megamat=own_m, own_wiring_others=own_o,
               other_readings={r['reading']: dict(verdict=r['verdict'], share_mean=r['share_mean'],
                                                  stands_within_type=r.get('stands_within_type'))
                               for r in over},
               lineage_shares=json.loads(mean_sh.to_json(orient='index')),
               run_files_not_in_lock=extra)
    outs = _write_outputs({'part_w_variance.csv': ve, 'part_w_shares.csv': sh, 'part_w_verdicts.csv': verdicts,
                           'part_w_other_readings.csv': other, 'part_w_other_verdicts.csv': pd.DataFrame(over)})
    _write_json(results_dir() / 'part_w_record.json', rec)
    prov = _provenance('w', lock, rul, t0, outs, n_permutations=N_PERMUTATIONS, seed=SEED,
                       models=[list(m) for m in W_MODELS])
    return dict(record=rec, provenance=prov)


# ---------------------------------------------------------------------------
# part O, the bound

def richest_lineage(lineage: pd.Series, n_odors: pd.Series) -> Tuple[str, float]:
    """The lineage with the largest share of the co-responses over its share of the KCs (E160's `class_shares`; a tie
    to the lower label), and that ratio."""
    shl = E.class_shares(lineage, n_odors)
    top = shl.sort_values(['coresponses_over_kcs', 'value'], ascending=[False, True]).iloc[0]
    return str(top.value), float(top.coresponses_over_kcs)


def part_o(log=print) -> dict:
    """Part O (after part W): on the family held's eight megamat soma tables (reading of record), the lineage richest in
    co-responders for its share of KCs removed KC by KC with the response rate held (E160's `_run_removal`, its order
    seeded by [SEED, seed index]), the unheld reading beside; 'passes' E160's, with E160's random control. Writes
    part_o_tables.csv, part_o_summary.csv and part_o_record.json."""
    from experiments import E134_population_baseline as B
    from kcq import population_fit as P
    lock, rul = _require_all()
    if not (results_dir() / 'part_w_record.json').exists():
        raise PermissionError('part W comes before part O')
    t0 = time.time()
    kcs = model_kcs()
    od = E.reading_odors(W_READING)
    fs = E.fly_side(W_READING)
    fp, _ = B.fly_side_read(E._population(W_READING))
    ref = P.fly_reference(fp, od, B.breadth_edges(len(od)))
    runs = _model_runs(FAMILY_HELD)
    extra = check_run_files(runs.values(), lock)
    orows = []
    for w in WIRINGS:
        run = runs[w]
        Vdf = E.model_population(run, W_READING, w).values
        V = Vdf.to_numpy(dtype=float)
        c0 = fs['crits'][E.RECORD]
        R0 = V > c0
        k0 = int(R0.sum())
        se0 = E._strength_error(V, R0, Vdf, ref)
        ids = np.asarray(Vdf.index.get_level_values('kc_id'))
        k = pd.Series(R0.sum(axis=1).astype(float), index=ids)
        lin = kcs['lineage'].reindex(ids)
        val, ratio = richest_lineage(pd.Series(lin.to_numpy(dtype=object), index=ids), k)
        members = ids[(lin.astype(str) == val).to_numpy()]
        rng = np.random.default_rng([SEED, E.seed_index(w)])
        order = list(rng.permutation(members))
        kc_pos = {kc: i for i, kc in enumerate(ids)}
        silence = {kc: (np.full(len(od), kc_pos[kc]), np.arange(len(od))) for kc in members}
        base = dict(wiring=w, k0=k0, rate0=float(R0.mean()), co0=E.co_response(R0.astype(float)), strength0=se0,
                    level0=E.level_who(R0.astype(float)), lineage=val, lineage_coresponses_over_kcs=ratio,
                    lineage_kcs=int(len(members)))
        for held in (True, False):
            r = E._run_removal(V, order, silence, k0, c0, fs, Vdf, ref, held)
            orows.append(dict(key=_key('o', 'held' if held else 'unheld', w), rule='lineage',
                              reading='held' if held else 'unheld', of_record=held, **base, **r))
        log(f'part O {w}: {time.time() - t0:.0f} s')
    otab = pd.DataFrame(orows)
    osaved = pd.read_csv(_e160_file('part_o_summary.csv'))
    sd0 = float(osaved.strength_spread_sd.iloc[0])
    osum = []
    for rd_, x in otab.groupby('reading', sort=False):
        n_in = int((x.co_inside & x.level_inside).sum())
        rise = float((x.strength_error - x.strength0).mean())
        ctl = osaved[(osaved.rule == 'random') & (osaved.reading == rd_)]
        ctl_pass = bool(ctl.inside.iloc[0] and ctl.strength_ok.iloc[0]) if len(ctl) else False
        inside, ok = n_in >= E.need_of(len(x)), rise <= sd0
        osum.append(dict(key=_key('osum', rd_), rule='lineage', reading=rd_, n_wirings=int(len(x)),
                         n_reached=int(x.reached.sum()), n_inside_co_and_level=n_in, need=E.need_of(len(x)),
                         inside=inside, strength_rise_mean=rise, strength_spread_sd=sd0, strength_ok=ok,
                         co_mean=float(x.co_response.mean()), level_mean=float(x.level_who.mean()),
                         flies_co_mean=fs['mean'], kcs_removed_mean=float(x.n_kcs_removed.mean()),
                         random_control_passes=ctl_pass, passes=bool(inside and ok and not ctl_pass)))
    osummary = pd.DataFrame(osum)
    held = osummary[osummary.reading == 'held'].iloc[0].to_dict()
    rec = dict(passes=bool(held['passes']), record=held, lineages=otab[otab.of_record].set_index('wiring')
               .lineage.to_dict(), run_files_not_in_lock=extra)
    outs = _write_outputs({'part_o_tables.csv': otab, 'part_o_summary.csv': osummary})
    _write_json(results_dir() / 'part_o_record.json', rec)
    prov = _provenance('o', lock, rul, t0, outs, seed=SEED)
    return dict(record=rec, provenance=prov)


# ---------------------------------------------------------------------------
# part K, the inhibition among KCs by lineage (a table)

def within_weight_share(A: np.ndarray, codes: np.ndarray, n_codes: int) -> float:
    """The share of the off-diagonal weight of `A` that joins two KCs of the same code."""
    Bm = np.zeros((len(codes), n_codes))
    Bm[np.arange(len(codes)), codes] = 1.0
    tot = float(A.sum() - np.trace(A))
    return float((np.sum(Bm * (A @ Bm)) - np.trace(A)) / tot) if tot > 0 else float('nan')


def within_pair_share(codes: np.ndarray, n_codes: int) -> float:
    """The share of the ordered off-diagonal pairs that join two KCs of the same code."""
    n = len(codes)
    c = np.bincount(codes, minlength=n_codes).astype(float)
    return float(np.sum(c * (c - 1)) / (n * (n - 1))) if n > 1 else float('nan')


def kckc_table(A: np.ndarray, lineage: pd.Series, strata: Mapping[str, Optional[pd.Series]],
               n_perm: int = N_PERM_TABLE, seed: int = SEED) -> dict:
    """Part K's statistic: the weight share and pair share within a lineage over the KCs of `A` (all with a lineage),
    their ratio, and the weight share against the lineages permuted within each of `strata`."""
    codes, uniq = pd.factorize(lineage.astype(str), sort=True)
    out = label_against(lineage, lambda c, n: within_weight_share(A, c, n), strata, n_perm, seed)
    out['weight_share'] = out.pop('value')
    out['pair_share'] = within_pair_share(codes, len(uniq))
    out['ratio'] = out['weight_share'] / out['pair_share'] if out['pair_share'] > 0 else float('nan')
    return out


def part_k(log=print) -> dict:
    """Part K (after the lock and the rulings): `kckc_table` on the hemibrain's counted matrix (E167's
    `counted_matrix('H')`) among the model KCs with a lineage, against 1,000 permutations within KC type, within KC
    type and sector and among all; per lineage its weight and pair shares beside. Writes part_k_table.csv,
    part_k_lineages.csv and part_k_record.json."""
    from experiments import E167_calyx_neighbourhood_kckc as E167
    lock, rul = _require_all()
    t0 = time.time()
    kcs = model_kcs()
    M, types = E167.counted_matrix('H')
    if not M.index.equals(M.columns):
        raise RuntimeError('the counted matrix is not square in one KC order')
    lin = kcs['lineage'].reindex(M.index)
    ok = lin.notna().to_numpy()
    if (types.reindex(M.index).astype(str).to_numpy() != kcs['kc_type'].reindex(M.index).astype(str).to_numpy()).any():
        raise ValueError("the counted matrix's KC types differ from the wiring's")
    A = M.to_numpy(dtype=float)[np.ix_(ok, ok)]
    sub = kcs.reindex(M.index[ok])
    strata = {'within': sub['kc_type'], 'place': sub['kc_type_sector'], 'all': None}
    r = kckc_table(A, sub['lineage'], strata)
    per = []
    codes, uniq = pd.factorize(sub['lineage'].astype(str), sort=True)
    tot = float(A.sum() - np.trace(A))
    n = len(codes)
    for i, g in enumerate(uniq):
        m = codes == i
        w = float(A[np.ix_(m, m)].sum() - np.trace(A[np.ix_(m, m)])) / tot
        p = float(m.sum() * (m.sum() - 1)) / (n * (n - 1))
        per.append(dict(lineage=g, n_kcs=int(m.sum()), weight_share=w, pair_share=p, ratio=w / p if p > 0 else np.nan))
    obs = E167.zone_summary(A, {'lineage': sub['lineage'].to_numpy(dtype=object)})[0]
    rec = dict(weight_share=r['weight_share'], pair_share=r['pair_share'], ratio=r['ratio'],
               above=bool(r['within_above']), above_place=bool(r['place_above']), above_all=bool(r['all_above']),
               within_p95=r['within_perm_p95'], place_p95=r['place_perm_p95'], all_p95=r['all_perm_p95'],
               e167_zone_summary=obs, n_kcs=int(ok.sum()), n_kcs_matrix=int(len(ok)),
               matrix_sha256=E167.matrix_sha256(M))
    outs = _write_outputs({'part_k_table.csv': pd.DataFrame([dict(key='k', **r)]),
                           'part_k_lineages.csv': pd.DataFrame(per)})
    _write_json(results_dir() / 'part_k_record.json', rec)
    prov = _provenance('k', lock, rul, t0, outs, n_permutations=N_PERM_TABLE, seed=SEED)
    return dict(record=rec, provenance=prov)


# ---------------------------------------------------------------------------
# part S, the score

def outcome_letter(identities_passed: bool, of_record: Mapping, own: Mapping) -> str:
    """The first of (z), (a), (b), (c), (d) that applies: (z) an identity fails; (a) lineage carries; (b) a handle that
    stands within KC type; (c) on its own wiring; (d) otherwise."""
    if not identities_passed:
        return 'z'
    if of_record.get('verdict') == 'carries':
        return 'a'
    if of_record.get('verdict') == 'a handle' and of_record.get('stands_within_type'):
        return 'b'
    if own.get('holds'):
        return 'c'
    return 'd'


def score(log=print) -> dict:
    """Part S: the letter of record and (e) to (i) beside, from the parts' records. Writes score.json. Nothing is
    scored again; the note opens with the family's stage table as on record."""
    lock, rul = _require_all()
    t0 = time.time()
    rd = lambda n: json.loads((results_dir() / n).read_text())
    ident = rd('identity.json')
    w, g, t, o, k = (rd(f'part_{p}_record.json') for p in 'wgtok')
    letter = outcome_letter(bool(ident['passed']), w['of_record'], w['own_wiring'])
    rec = dict(letter=letter, outcome=OUTCOMES[letter], rule=OUTCOME_RULE, chance=CHANCES.get(letter),
               of_record=w['of_record'], own_wiring=w['own_wiring'],
               e=dict(sample_differently=g['sample_differently'], beyond_place=g['beyond_place'], real=g['real']),
               f=g['lineage_blind'], g=dict(place=t['place'], proxy=t['proxy']),
               h=dict(passes=o['passes'], record=o['record']),
               i=dict(above=k['above'], weight_share=k['weight_share'], pair_share=k['pair_share'],
                      within_p95=k['within_p95']),
               lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'], host=_host(), time=_now())
    _write_json(results_dir() / 'score.json', rec)
    _provenance('score', lock, rul, t0, {'score.json': dict(sha256=_sha256_file(results_dir() / 'score.json'))})
    log(f'score: ({letter}) {OUTCOMES[letter]}')
    return rec


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=['identities', 'lock', 'rulings', 't', 'g', 'tg', 'w', 'o', 'k', 'score'])
    a = ap.parse_args(argv)
    if a.part == 'tg':                        # parts T and G in one process (the bouton base's runs once)
        part_t()
        part_g()
        return
    fn = {'identities': identities, 'lock': make_lock, 'rulings': make_rulings_record, 't': part_t, 'g': part_g,
          'w': part_w, 'o': part_o, 'k': part_k, 'score': score}[a.part]
    fn()


if __name__ == '__main__':
    main()
