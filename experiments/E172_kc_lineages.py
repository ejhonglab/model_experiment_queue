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

The rulings on the lock's open points (notes/E172_rulings.md, planned by a Fable subagent, claude-fable-5-2, spawned
from atlas 2026-12-09 14:37; RULINGS, recorded in experiments/E172_rulings.json) and their ten edits:
- the strata beside (BESIDE_STRATA): the table's fine type in parts T, G, K and W, and KC type x cell (radial third and
  sector) in parts G, W and K; a name they do not support is a near-tie;
- the identities made again through the edited script before part T (`identities(suffix=AGAIN)`, beside the lock's
  files), with a fourth: claw number and the APL weight from the wiring alone (`wiring_classes`) equal E160's
  `kc_classes`; every part refuses without it for the script as it stands;
- part T opens no saved run: the lead glomerulus of record leaves it for part W (beside, naming nothing); coverage by
  fine type and the table's KCs outside the zone table; the proxy's shares with their permutations;
- part G: the boutons' V against the re-drawn wirings (`bouton_v_summary`); every re-drawn wiring above its
  within-type percentile listed, and part W refuses with two or more unless a planner's word is named (--f-word);
- part W: 'on its own wiring' against the sector, the fine type and the cell beside; the class with 1,000 permutations
  beside; part O: a guard against E160's zone rule's tables before the rule; the score: the letter on raw counts and
  with 1,000 permutations, the beside standings, A1's class and the near-ties (`near_ties`);
- the builder's runs (point 5, a departure of record: "no simulation" is "no simulation of a response") recorded in
  every process that makes them (`builder`, `builder_record`).
The lock stands byte for byte; where a ruling differs from a line of it, the ruling is of record.

Outputs: <shared>/results/E172_kc_lineages/ (identity_*.csv, identity.json, identity_*_after_rulings.csv,
identity_after_rulings.json, lock.json, rulings.json, part_<x>_*.csv, part_<x>_record.json, provenance_part_<x>.json,
score.json).

Usage (from the repository root, with -m; atlas: nice -n 10, OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4, one process):
    ./venv/bin/python -u -m experiments.E172_kc_lineages --part identities
    ./venv/bin/python -u -m experiments.E172_kc_lineages --part lock        # then commit experiments/E172_lock.json
    ./venv/bin/python -u -m experiments.E172_kc_lineages --part rulings     # after the planner's ruling; commit it
    ./venv/bin/python -u -m experiments.E172_kc_lineages --part tg          # the identities again, parts T and G
    ./venv/bin/python -u -m experiments.E172_kc_lineages --part w [--f-word <note>]
    ./venv/bin/python -u -m experiments.E172_kc_lineages --part o|k|score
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

# the rulings on the lock's open points (notes/E172_rulings.md, 2026-12-09 14:37), recorded before parts T to K
RULINGS_PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-09 14:37'
RULED = '2026-12-09, before any value was read by lineage (no part T, G, W, O or K had run)'
RULINGS: Dict[str, object] = dict(
    source=("notes/E172_rulings.md, 'Before any value was read by lineage: the lock's open points' (planned by "
            + RULINGS_PLANNER + ", before any value was read by lineage), with its section 'The edits' (10 edits, "
            "applied by atlas's Opus code subagent)"),
    lock=("the lock stands byte for byte (content sha256 90813f3986f2...), and part L's three identities with it; "
          "where a ruling makes a line of the lock precise, adds to it or differs from it, the ruling is of record"),
    entry=("no class of record, outcome, threshold, name or chance of the entry changes; three things of it are "
           "corrected: its type counts were over the whole table and not the zone table; its 'no simulation' is 'no "
           "simulation of a response'; and the lead glomerulus of record leaves part T for part W, so that parts T "
           "and G read no model value; nothing is chosen"),
    points={
        '1_kc_type': ("made precise: the model's three KC types are the stratum of every name, as locked; the "
                      "table's fine type goes beside in parts T, G and K as well as in part W; a name that holds "
                      "within KC type and not within the fine type is a near-tie, written as the fine type's"),
        '2_sector': ("stands as locked for the name 'beyond place'; beside it, in parts G, W and K, the permutations "
                     "within KC type and cell (the radial third and the sector), since a lineage leans to a third "
                     "nearly as much as to a sector; a 'beyond place' that the cell's permutations do not support is "
                     "a near-tie"),
        '3_lead_glomerulus_t': ("changed: the lead glomerulus of record is made from the claws' drive with APL on, a "
                                "model value, and the entry says that parts T and G read none; its table against "
                                "lineage is made in part W, beside, by the same function on the family held's eight "
                                "wirings, and names nothing; part T keeps claw number and the APL weight, made from "
                                "the wiring alone, and opens no saved run; the connectome's lead glomerulus is not "
                                "added"),
        '4_lead_glomerulus_g': ("stands as locked; in text it is 'each lineage's most sampled glomerulus', and 'lead "
                                "glomerulus' stays the name of E160's class; the glomeruli's shares and ratios are "
                                "the fuller table"),
        '5_apl_weights_and_boutons': ("stands, as a departure of record: the entry's own identity 2 and its tables "
                                      "of the APL weight and the boutons need E160's path, which runs the family's "
                                      "builder once per wiring at fixed parameters (eight runs a process: part L's, "
                                      "and one more process for the identities made again with parts T and G); only "
                                      "the claw x bouton matrix and the normalized APL->KC weights are taken, "
                                      "neither depends on the builder's input (the lab's APL16 input), and no "
                                      "response is read; it goes to Tom as a statement, and on his objection the "
                                      "APL weight's rows and the bouton table drop"),
        '6_table_permutations': 'stands as locked',
        '7_t_population': ("made precise: of record, those of the model's 1,732 hemibrain KCs that have a lineage, "
                           "whose number is part T's first value; the zone table's 1,786 beside; the table's 142 KCs "
                           "outside the zone table are tabled by lineage and fine type"),
        '8_t_place_statistic': ("stands as locked; Cramer's V has no bias correction, so every V is given with its "
                                "permutations' mean and 95th percentile"),
        '9_proxy_matching': ("made precise: the names by the one matching, as locked; each class's own matching "
                             "beside, and a verdict that differs between them is a near-tie; each share with its "
                             "chance: the lineages permuted within the proxy's class 1,000 times at seed 0, the "
                             "matching made again at each"),
        '10_other_readings': ("stands as locked; the three readings share KCs, wirings and one family, and the "
                              "control mixtures count three dilutions of one mixture, which the write-up says"),
        '11_lineage_blind_null': ("stands as locked; every re-drawn wiring above its percentile is named before "
                                  "part W, and with two or more part W waits for a planner's word"),
        '12_kckc_population': ("stands as locked; the permutations within the fine type and within KC type and cell "
                               "go beside"),
        '13_bouton_table': ("made precise: no V of a glomerulus's boutons is quoted without the same glomerulus's V "
                            "on the seven re-drawn wirings, which is its baseline; part G's record counts the "
                            "glomeruli whose V on the real wiring is above all seven"),
    },
    departures=dict(
        type_counts=("the entry's type counts were over the whole table; over the zone table ab-c is 69 / 59 / 38 / "
                     "59 and the late-born alpha/beta KCs 155 / 143 / 130 / 149 (577, as many as the proxy's class "
                     "holds): 29 of MBp3's late-born alpha/beta KCs (27 ab-c) have no place, and no other "
                     "lineage's; identity 1's 24 values return and it is not (z); the chances stand"),
        letter=("as coded: the first of (z), (a), (b), (c), (d) at megamat's somata by the reading of record; beside "
                "every letter, whether the class stands within the fine type, beyond place and beyond the cell, the "
                "letter on raw counts and with 1,000 permutations, A1's class and the three other readings"),
        b_and_c=("(b) is written 'the fine type's' where the handle does not stand within the fine type; under (c) "
                 "the same test with the permutations within KC type and sector, and within KC type and cell, says "
                 "whether it is beyond place; where it is not, the lead is place's, on record in E160's zone read, "
                 "and no new lead is counted"),
        sample_differently=("'sample differently' and 'beyond place' as locked; where the statistic is not above "
                            "the fine type's permutations, or the cell's, it is a near-tie and is written so"),
        near_ties=("a near-tie (rule 5) is a letter that differs on megamat's raw counts or with 1,000 permutations "
                   "in the place of 200, a deciding count at the need or one under it, a (b) or (c) that the fine "
                   "type's or the cell's permutations do not support, or a class of A1's that differs from the "
                   "family held's; it is written as one and changes no letter"),
        f_before_w=("with two or more re-drawn wirings above their within-type percentile, part W refuses until a "
                    "planner's word is named"),
        part_o_guard=("before the rule, each wiring's table returns the values before the rule of E160's zone rule "
                      "(part_zone_o.csv) within 1e-9"),
        identities_again=("after the edits and before part T the identities are made again through the edited "
                          "script, written beside the lock's, with a fourth: claw number and the APL weight made "
                          "from the wiring alone equal E160's kc_classes' KC by KC; every part refuses without them "
                          "for the script as it stands; a failure there is an error of the edits, not (z)"),
        edits_before_reads=("every edit is committed with its tests before part T; between parts only an error is "
                            "fixed, named in chat.md first, with the first tables kept under a dated name"),
        builder_provenance=("every process that runs the builder records the runs, what was taken from them and the "
                            "model's provenance"),
        tom=("nothing needs Tom's or Yang's word before the parts run; two statements go to Tom: the builder's runs "
             "and the corrected counts; whether Pratyush is asked stays Tom's, now also why 142 of his table's KCs "
             "have no place"),
    ),
)

# the strata beside (the ruling's edit 2), apart from STRATA: the table's fine type, and KC type x cell (radial third
# and sector)
BESIDE_STRATA: Dict[str, str] = {'fine': 'fine_type', 'cell': 'kc_type_cell'}
AGAIN = '_after_rulings'                      # the identities made again after the edits (edit 3)
AGAIN_FILES: Tuple[str, ...] = (SCRIPT, 'kcq/kc_lineages.py')
O_GUARD_TOL = 1e-9
O_GUARD_COLUMNS: Tuple[str, ...] = ('k0', 'rate0', 'co0', 'strength0', 'level0')
# what part K, G and W read beside their strata of record (edit 2)
T_STRATA_ALL: Tuple[str, ...] = T_STRATA + ('fine',)
G_STRATA_ALL: Tuple[str, ...] = G_STRATA + ('fine', 'cell')
W_STRATA_ALL: Tuple[str, ...] = W_STRATA + ('cell',)
K_STRATA_ALL: Tuple[str, ...] = ('within', 'place', 'all', 'fine', 'cell')
BUILDER_TAKEN: Tuple[str, ...] = ('W', "wnorm['wAPLKC']")
BUILDER_RUNS: List[dict] = []                 # this process's calls of E83's wiring_parts (edit 9)


def stratum_column(name: str) -> Optional[str]:
    """A stratum's column in the KCs' frame: STRATA's, then BESIDE_STRATA's (None for 'all')."""
    if name in STRATA:
        return STRATA[name]
    if name in BESIDE_STRATA:
        return BESIDE_STRATA[name]
    raise KeyError(f'no stratum {name!r}')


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
    kc_type_sector and kc_type_cell (the ruling's edit 2)."""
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
    out['kc_type_cell'] = (out['kc_type'].astype(str) + '|' + out[CELL].astype(str)).where(out[CELL].notna())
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
# the family's builder (point 5, a departure of record; the ruling's edit 9)

def builder(wiring: str) -> dict:
    """E83's `wiring_parts` of a wiring: the family's builder, one fixed-parameter run of the bouton base (and its
    APL-off run where E83's cache lacks it; nothing of it is read). Each call that builds is recorded in BUILDER_RUNS
    (the wiring, its seconds, the cache files it created); only BUILDER_TAKEN is read from it."""
    from experiments import E83_cross_wiring_fit as E83
    if wiring in E83._PARTS:
        return E83._PARTS[wiring]
    d = H.outputs_dir(E83.EXPERIMENT)
    before = {p.name for p in d.iterdir()}
    t0 = time.time()
    parts = E83.wiring_parts(wiring)
    created = sorted({p.name for p in d.iterdir()} - before)
    BUILDER_RUNS.append(dict(wiring=wiring, seconds=round(time.time() - t0, 1), created=[_rel(d / c) for c in created],
                             time=_now()))
    return parts


def apl_weights(wiring: str) -> Tuple[pd.Series, pd.Series]:
    """E160's `apl_weights` (the weight before the breadth weighting of record, the breadth-weighted beside), its
    builder's run recorded by `builder`."""
    builder(wiring)
    return E.apl_weights(wiring)


def builder_record() -> dict:
    """This process's builder runs (edit 9): the runs, what is taken from them and the model's provenance
    (`H.model_provenance` with the builder's input, the lab's APL16 input); {'runs': []} where none was made."""
    if not BUILDER_RUNS:
        return dict(runs=[])
    if 'model_prov' not in _C:
        _C['model_prov'] = H.model_provenance(orn_deltas=H.apl16_orn_deltas())
    return dict(runs=list(BUILDER_RUNS), taken=list(BUILDER_TAKEN), model_provenance=_C['model_prov'])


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
    kc_type_sector and kc_type_cell from `kcs` (`model_kcs`). ValueError where the run's KC type differs from `kcs`'
    (point 1)."""
    zones = E.zone_table(CALYX) if zones is None else zones
    zf = E.zone_frame(run, responds, odors, zones)
    k = kcs.reindex(zf.index)
    if k['kc_type'].isna().any() or (k['kc_type'].astype(str) != zf['kc_type'].astype(str)).any():
        raise ValueError(f"{getattr(run, 'tag', run)}: the run's KC types differ from the wiring's")
    for c in ('lineage', 'fine_type', CELL, 'kc_type_sector', 'kc_type_cell'):
        zf[c] = k[c].to_numpy(dtype=object)
    return zf


def class_rows(frame: pd.DataFrame, cls: str, n_raw: Optional[pd.Series], strata: Sequence[str] = W_STRATA,
               n_perm: int = N_PERMUTATIONS, seed: int = SEED, counts: Sequence[str] = ('record', 'raw'),
               scopes: Sequence[str] = ('all', 'responding')) -> List[dict]:
    """A class's rows (E160's part W and zone read): for each count ('record': frame['n_odors']; 'raw': `n_raw` by
    kc_id) and scope ('all'; 'responding': KCs at one odor or more by the record), the share of the variance of a KC's
    number of odors that the class explains with its permutations among all KCs (E160's `variance_explained`: share,
    perm_mean, perm_p95, n_kcs, n_groups) and, per stratum of `strata` (STRATA's or BESIDE_STRATA's names), within it
    (E160's `variance_explained_within`: <name>_perm_mean, <name>_perm_p95)."""
    rows = []
    for count in counts:
        y = frame['n_odors'] if count == 'record' else n_raw.reindex(frame.index)
        for scope in scopes:
            f = frame[cls] if scope == 'all' else frame[cls].where(frame['n_odors'] >= 1)
            ve = E.variance_explained(f, y, n_perm, seed)
            row = dict(cls=cls, count=count, scope=scope, of_record=bool(count == 'record' and scope == 'all'), **ve)
            for s in strata:
                vw = E.variance_explained_within(f, y, frame[stratum_column(s)], n_perm, seed)
                row[f'{s}_perm_mean'] = vw['within_perm_mean']
                row[f'{s}_perm_p95'] = vw['within_perm_p95']
                row[f'{s}_share'] = vw['share']
            rows.append(row)
    return rows


def wiring_classes(wiring: str, claws: Optional[pd.DataFrame] = None, apl: Optional[pd.Series] = None) -> pd.DataFrame:
    """Claw number and the APL weight in E160's classes from the wiring alone (the ruling's edits 3 and 4), per KC in
    the wiring's KC order (first appearance among its claws): n_claws ('1' .. '9', '10plus', E160's cap) from the
    units' metadata (`wiring_claws`), apl_weight (quartiles within the wiring, E160's `_quartiles`, of the weight
    before the breadth weighting, `apl_weights`; `apl` by kc_id if given)."""
    claws = wiring_claws(wiring) if claws is None else claws
    ids = pd.Index(pd.unique(claws['kc_id'].to_numpy()), name='kc_id')
    n = claws.groupby('kc_id').size().reindex(ids)
    out = pd.DataFrame(index=ids)
    out['n_claws'] = [f'{E.N_CLAWS_CAP}plus' if v >= E.N_CLAWS_CAP else str(int(v)) for v in n.to_numpy()]
    w = (apl_weights(wiring)[0] if apl is None else pd.Series(apl)).reindex(ids).astype(float)
    out['apl_weight'] = E._quartiles(w).to_numpy(dtype=object)
    return out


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


def identity_w_and_zone(log=print, fourth: bool = False) -> Tuple[pd.DataFrame, pd.DataFrame, List[dict],
                                                                    pd.DataFrame]:
    """Identities 2 and 3 on the same runs: part W's five classes of record (E160's `kc_classes`, APL weights by
    E160's `apl_weights`) and the zone read's hemibrain thirds and sectors (`class_rows` on `lineage_frame`, within KC
    type), for the family held and A1, against E160's part_w_variance.csv and part_zone_variance.csv; with `fourth`
    the ruling's fourth identity on the family held's eight runs: `wiring_classes` equals `kc_classes`' n_claws and
    apl_weight KC by KC. Returns the tables of identities 2, 3 and 4 (empty without `fourth`) and the runs' files."""
    t0 = time.time()
    pw = pd.read_csv(_e160_file('part_w_variance.csv'))
    pw = pw[pw.of_record.astype(str).str.lower().eq('true')].set_index(['model', 'wiring', 'cls'])
    pz = pd.read_csv(_e160_file('part_zone_variance.csv'))
    pz = pz[pz.calyx == CALYX].set_index(['model', 'wiring', 'family', 'count', 'scope'])
    od = E.reading_odors(W_READING)
    kcs = model_kcs()
    wrows, zrows, crows, runs_all = [], [], [], []
    for model in W_MODELS:
        runs = _model_runs(model)
        for w, run in runs.items():
            runs_all.append(run)
            pop = E.values_at(run, W_READING, w)
            rec_w, _ = apl_weights(w)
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
            if fourth and model == FAMILY_HELD:
                wc = wiring_classes(w)
                for c in ('n_claws', 'apl_weight'):
                    mine = wc[c].reindex(cl.index)
                    same = (mine.astype(str).to_numpy() == cl[c].astype(str).to_numpy())
                    crows.append(dict(key=_key('id4', w, c), wiring=w, cls=c, n_kcs=int(len(cl)),
                                      n_in_wiring=int(wc.index.isin(cl.index).sum()), n_differ=int((~same).sum()),
                                      same_order=bool(wc.index.equals(cl.index)),
                                      passed=bool(same.all() and len(wc) == len(cl))))
            log(f'identities 2 to {4 if fourth else 3}: {model[1]} {w} ({time.time() - t0:.0f} s)')
    return pd.DataFrame(wrows), pd.DataFrame(zrows), _run_files(runs_all), pd.DataFrame(crows)


def identities(log=print, suffix: str = '') -> dict:
    """Part L's identities (IDENTITIES): the table's counts, part W's five classes of record and the zone read's
    thirds and sectors. With `suffix` '' (part L, before the lock; refused once the lock exists) writes
    identity_counts.csv, identity_w.csv, identity_zone.csv, identity_run_files.csv and identity.json. With AGAIN
    ('_after_rulings', the ruling's edit 3; after the committed lock) the same made again through the edited script,
    with the fourth identity (`wiring_classes` against `kc_classes`, identity_wiring_classes_after_rulings.csv), written
    as identity_*_after_rulings.csv and identity_after_rulings.json beside the lock's, never over them; its record
    gains the sha256 of AGAIN_FILES as they stand and the builder's runs. Reads no share by lineage."""
    if suffix not in ('', AGAIN):
        raise ValueError(f'suffix {suffix!r}')
    if suffix == '' and LOCK_COPY.exists():
        raise PermissionError("the lock exists: its identities stand; make them again with the suffix " + AGAIN)
    lock = require_lock() if suffix else None
    t0 = time.time()
    kcs = model_kcs()
    counts = count_rows(lineage_table(), zone_parquet(), model_ids=list(kcs.index))
    wtab, ztab, files, ctab = identity_w_and_zone(log, fourth=bool(suffix))
    tabs = {f'identity_counts{suffix}.csv': counts, f'identity_w{suffix}.csv': wtab,
            f'identity_zone{suffix}.csv': ztab, f'identity_run_files{suffix}.csv': pd.DataFrame(files)}
    if suffix:
        tabs[f'identity_wiring_classes{suffix}.csv'] = ctab
    outs = _write_outputs(tabs)
    idc = counts[counts.role == 'identity']
    passed = bool(idc.passed.all() and wtab.passed.all() and ztab.passed.all())
    rec = dict(experiment=EXPERIMENT, part='identities' + suffix, script=SCRIPT,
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
    if suffix:
        passed = passed and bool(len(ctab)) and bool(ctab.passed.all())
        rec['identity_4'] = dict(passed=bool(len(ctab)) and bool(ctab.passed.all()), n=int(len(ctab)),
                                 n_differ=int(ctab.n_differ.sum()) if len(ctab) else None,
                                 same_order=bool(ctab.same_order.all()) if len(ctab) else None)
        rec['files_sha256'] = {f: _sha256_file(H.HERE / f) for f in AGAIN_FILES}
        rec['lock_sha256'] = lock['sha256']
        rec['run_files_not_in_lock'] = [e['path'] for e in files
                                        if e['path'] not in {x['path'] for x in lock.get('run_files') or []}]
        rec['run_files_changed'] = [e['path'] for e in files
                                    for x in lock.get('run_files') or [] if x['path'] == e['path']
                                    and x['sha256'] != e['sha256']]
        rec['builder_runs'] = builder_record()
    rec['passed'] = passed
    _write_json(results_dir() / f'identity{suffix}.json', rec)
    log(f"identities{suffix}: {'passed' if rec['passed'] else 'FAILED'} (1: {rec['identity_1']['passed']}, "
        f"2: {rec['identity_2']['passed']}, 3: {rec['identity_3']['passed']}"
        + (f", 4: {rec['identity_4']['passed']})" if suffix else ')'))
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
    whose 'points' must rule on every open point (the ruling's edit 1); refuses where notes/E172_rulings.md is not in
    the shared directory, or to rewrite a record whose rulings differ. Then commit the copy."""
    require_lock(check=False)
    if not (H.shared_dir() / RULINGS_NOTE).exists():
        raise PermissionError(f'{RULINGS_NOTE} is not in the shared directory')
    pts = RULINGS.get('points') or {}
    lack = [p['id'] for p in OPEN_POINTS if p['id'] not in pts]
    if lack or not RULINGS_PLANNER or not RULED:
        raise PermissionError(f"RULINGS['points'], RULINGS_PLANNER and RULED are not filled (no ruling on {lack})")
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
    every open point ruled in RULINGS['points']), with its sha256; PermissionError otherwise. Parts T to K refuse
    without it."""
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
    if [p['id'] for p in OPEN_POINTS if p['id'] not in (rec.get('rulings') or {}).get('points', {})]:
        raise PermissionError('the rulings record does not rule on every open point')
    rec['sha256'] = _sha256_file(RULINGS_COPY)
    return rec


def check_identities_again(rec: Optional[Mapping], root: Optional[Path] = None) -> None:
    """The identities made again (the ruling's edit 3) passed for AGAIN_FILES as they stand (their sha256 under `root`,
    default this repository); PermissionError otherwise."""
    if rec is None:
        raise PermissionError(f'no identity{AGAIN}.json: make the identities again (--part tg)')
    if not rec.get('passed'):
        raise PermissionError(f'identity{AGAIN}.json did not pass: an error of the edits, fixed before any read')
    root = H.HERE if root is None else Path(root)
    now = {f: _sha256_file(root / f) for f in AGAIN_FILES}
    if rec.get('files_sha256') != now:
        changed = [f for f in AGAIN_FILES if (rec.get('files_sha256') or {}).get(f) != now[f]]
        raise PermissionError(f'{changed} changed since the identities were made again: make them again')


def _require_all() -> Tuple[dict, dict]:
    """The committed lock, the committed rulings and the identities made again for the script as it stands."""
    lock = require_lock()
    rul = require_rulings()
    p = results_dir() / f'identity{AGAIN}.json'
    check_identities_again(json.loads(p.read_text()) if p.exists() else None)
    lineage_table(lock['files']['lineage_table']['sha256'])
    return lock, rul


def _provenance(part: str, lock: Mapping, rul: Mapping, t0: float, outputs: Mapping, **extra) -> dict:
    ip = results_dir() / f'identity{AGAIN}.json'
    prov = dict(experiment=EXPERIMENT, part=part, script=SCRIPT, host=_host(), time=_now(),
                seconds=round(time.time() - t0, 1), commits=H.code_commits(), lock_sha256=lock['sha256'],
                rulings_sha256=rul['sha256'], identity_again_sha256=_sha256_file(ip) if ip.exists() else None,
                builder_runs=builder_record(), outputs=dict(outputs), **extra)
    _write_json(results_dir() / f'provenance_part_{part}.json', prov)
    return prov


# ---------------------------------------------------------------------------
# part T, the table against the calyx

def _matching(gg: pd.Series, ll: pd.Series) -> Tuple[Dict[str, str], float]:
    """The one-to-one matching of groups to lineages with the largest summed agreement (linear_sum_assignment), and
    the agreement's share."""
    from scipy.optimize import linear_sum_assignment
    ct = pd.crosstab(gg, ll)
    if not ct.size:
        return {}, float('nan')
    r, c = linear_sum_assignment(-ct.to_numpy(dtype=float))
    return ({str(ct.index[i]): str(ct.columns[j]) for i, j in zip(r, c)},
            float(ct.to_numpy()[r, c].sum() / max(len(gg), 1)))


def _class_shares(g: pd.Series, l: pd.Series, cls: pd.Series, conf: pd.Series) -> Tuple[dict, Dict[str, Tuple]]:
    """The one matching over all, and per class (share, own_share, own mapping) of its confident KCs."""
    mapping, agree = _matching(g, l)
    out = {}
    for k in sorted(set(cls)):
        m = (cls == k).to_numpy()
        mc = m & conf.to_numpy()
        share = float(np.mean(g[mc].map(mapping).to_numpy() == l[mc].to_numpy())) if mc.any() else float('nan')
        own_map, _ = _matching(g[m], l[m]) if m.sum() else ({}, float('nan'))
        own = float(np.mean(g[mc].map(own_map).to_numpy() == l[mc].to_numpy())) if mc.any() else float('nan')
        out[k] = (share, own, own_map)
    return dict(mapping=mapping, agreement=agree), out


def proxy_match(groups: pd.Series, lineage: pd.Series, kc_class: pd.Series, confident: pd.Series,
                n_perm: int = 0, seed: int = SEED) -> dict:
    """The clone proxy against the lineages (by KC, aligned indexes): the one-to-one matching of the groups to the
    lineages with the largest summed agreement over the labelled KCs with a lineage (scipy's linear_sum_assignment),
    the overall agreement, and per class the share of its confident KCs in their lineage's group with its verdict
    ('matches' at PROXY_MATCH or more, 'does not match' under PROXY_NO_MATCH, 'partly' between); a matching of each
    class's own beside, and `differ` where the two verdicts differ (a near-tie, point 9). With `n_perm` (the ruling's
    edit 4) each share's chance: the lineages permuted among the labelled KCs of each class `n_perm` times at `seed`,
    both matchings made again at each (perm_mean, perm_p95, own_perm_mean, own_perm_p95). Returns dict(mapping,
    agreement, n, classes: {class: {...}})."""
    ok = groups.notna() & lineage.notna()
    g, l = groups[ok].astype(str), lineage[ok].astype(str)
    cls = kc_class[ok].astype(str)
    conf = confident[ok].fillna(False).astype(bool)
    head, per = _class_shares(g, l, cls, conf)
    out = dict(mapping=head['mapping'], agreement=head['agreement'], n=int(ok.sum()), classes={})
    perms: Dict[str, List[Tuple[float, float]]] = {k: [] for k in per}
    if n_perm:
        codes, uniq = pd.factorize(l, sort=True)
        groups_ = strata_groups(cls.to_numpy())
        rng = np.random.default_rng(seed)
        for _ in range(int(n_perm)):
            lp = pd.Series(np.asarray(uniq)[permute_within(codes, groups_, rng)], index=l.index)
            _, pp = _class_shares(g, lp, cls, conf)
            for k, v in pp.items():
                perms[k].append((v[0], v[1]))
    for k, (share, own, own_map) in per.items():
        rec = dict(n=int((cls == k).sum()), n_confident=int(((cls == k) & conf).sum()), share=share,
                   verdict=proxy_verdict(share), own_mapping=own_map, own_share=own, own_verdict=proxy_verdict(own))
        rec['differ'] = bool(rec['verdict'] != rec['own_verdict'])
        if n_perm:
            a = np.asarray(perms[k], dtype=float)
            rec.update(perm_mean=float(np.nanmean(a[:, 0])), perm_p95=float(np.nanpercentile(a[:, 0], PERCENTILE)),
                       own_perm_mean=float(np.nanmean(a[:, 1])),
                       own_perm_p95=float(np.nanpercentile(a[:, 1], PERCENTILE)))
        out['classes'][k] = rec
    return out


def proxy_verdict(share: float) -> str:
    if not np.isfinite(share):
        return 'not read'
    return 'matches' if share >= PROXY_MATCH else ('does not match' if share < PROXY_NO_MATCH else 'partly')


def _v_stat(other_codes: np.ndarray, n_other: int):
    """A statistic for `label_against`: Cramer's V of the labels with a fixed other coding."""
    return lambda c, n: v_codes(c, other_codes, n, n_other)


def _strata_of(x: pd.DataFrame, strata: Sequence[str]) -> Dict[str, Optional[pd.Series]]:
    return {s: (None if stratum_column(s) is None else x[stratum_column(s)]) for s in strata}


def lineage_v_table(kcs: pd.DataFrame, column: str, strata: Sequence[str] = T_STRATA, n_perm: int = N_PERM_TABLE,
                    seed: int = SEED) -> dict:
    """Cramer's V of lineage by `column` over the KCs with both, against the lineages permuted within each of
    `strata` (STRATA's or BESIDE_STRATA's names; a KC without that stratum is left out)."""
    x = kcs[kcs['lineage'].notna() & kcs[column].notna()]
    for s in strata:
        if stratum_column(s) is not None:
            x = x[x[stratum_column(s)].notna()]
    oc, ou = pd.factorize(x[column].astype(str), sort=True)
    return label_against(x['lineage'], _v_stat(oc, len(ou)), _strata_of(x, strata), n_perm, seed)


def lineage_axis_table(kcs: pd.DataFrame, axis: str, strata: Sequence[str] = T_STRATA, n_perm: int = N_PERM_TABLE,
                       seed: int = SEED) -> dict:
    """The share of the variance of the KCs' coordinate `axis` that the lineage explains, against permutations."""
    x = kcs[kcs['lineage'].notna() & kcs[axis].notna()]
    for s in strata:
        if stratum_column(s) is not None:
            x = x[x[stratum_column(s)].notna()]
    v = x[axis].to_numpy(dtype=float)
    return label_against(x['lineage'], lambda c, n: between_share(v, c, n), _strata_of(x, strata), n_perm, seed)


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


def _t_strata(column: str) -> Tuple[str, ...]:
    """Part T's strata for a table of the model's KCs (the ruling's edit 2): among all for KC type itself, T_STRATA for
    the fine type itself, T_STRATA and the fine type for every other."""
    if column == 'kc_type':
        return ('all',)
    if column == 'fine_type':
        return T_STRATA
    return T_STRATA_ALL


def part_t(log=print) -> dict:
    """Part T (after the lock, the rulings and the identities made again; no model value, no saved run opened): the
    coverage of the model's KCs (by KC type, by the zone table's type, and those with a lineage by the table's fine
    type) and the lineage table's KCs outside the zone table by lineage and fine type (point 7); the lineages by KC
    type, by the fine type, by each zone family and the cell, and along each axis of the calyx's frame, against 1,000
    permutations among all, within KC type and (the ruling's edit 2) within the fine type (the model's KCs of record,
    the zone table's beside, among all); the lineages against claw number and the APL weight made from the wiring
    alone on the eight wirings (`wiring_classes`; the lead glomerulus left part T for part W, point 3); the clone
    proxy's match with each share's chance (1,000 permutations within the proxy's class, point 9). Writes
    part_t_coverage.csv, part_t_crosstabs.csv, part_t_place.csv, part_t_classes.csv, part_t_proxy.csv and
    part_t_record.json."""
    lock, rul = _require_all()
    t0 = time.time()
    kcs = model_kcs()
    cov = [dict(key='cov_all', by='all', value='all', n=int(len(kcs)), n_with_lineage=int(kcs.lineage.notna().sum()),
                share=float(kcs.lineage.notna().mean()))]
    for t, x in kcs.groupby('kc_type'):
        cov.append(dict(key=_key('cov', 'kc_type', t), by='kc_type', value=t, n=int(len(x)),
                        n_with_lineage=int(x.lineage.notna().sum()), share=float(x.lineage.notna().mean())))
    if 'zone_kc_subtype' in kcs.columns:
        for t, x in kcs.groupby(kcs['zone_kc_subtype'].fillna('none')):
            cov.append(dict(key=_key('cov', 'subtype', t), by='zone_kc_subtype', value=t, n=int(len(x)),
                            n_with_lineage=int(x.lineage.notna().sum()), share=float(x.lineage.notna().mean())))
    for t, x in kcs[kcs.lineage.notna()].groupby('fine_type'):
        cov.append(dict(key=_key('cov', 'fine', t), by='fine_type_with_lineage', value=t, n=int(len(x)),
                        n_with_lineage=int(len(x)), share=1.0))
    lt = lineage_table()
    zt = zone_parquet()
    out_z = lt[~lt.index.isin(zt.index)]
    for (g, t), x in out_z.groupby([out_z.lineage.fillna('none'), out_z.kc_subtype.fillna('none')]):
        cov.append(dict(key=_key('cov', 'outside', g, t), by='outside_zone_table', value=f'{g}|{t}', n=int(len(x)),
                        n_with_lineage=int((g != 'none') * len(x)), share=float('nan')))
    zkcs = kcs_frame(list(zt.index), ['?'] * len(zt), lt, zt)   # the zone table's KCs (no model type)
    place, xt = [], []
    for scope, frame in (('model', kcs), ('zone_table', zkcs)):
        cols = (['kc_type', 'fine_type'] if scope == 'model' else ['fine_type']) + list(ZONE_FAMILIES) + [CELL]
        for c in cols:
            st = _t_strata(c) if scope == 'model' else ('all',)
            r = lineage_v_table(frame, c, st)
            place.append(dict(key=_key('tp', scope, 'v', c), scope=scope, stat='cramers_v', against=c,
                              strata=' '.join(st), **r))
            xt += crosstab_rows(frame, c, scope)
        for a in AXES:
            if a in frame.columns:
                st = T_STRATA_ALL if scope == 'model' else ('all',)
                r = lineage_axis_table(frame, a, st)
                place.append(dict(key=_key('tp', scope, 'axis', a), scope=scope, stat='axis_share', against=a,
                                  strata=' '.join(st), **r))
    log(f'part T place: {time.time() - t0:.0f} s')
    crow = []
    for w in WIRINGS:
        wc = wiring_classes(w)
        fr = kcs.reindex(wc.index).copy()
        if fr['kc_type'].isna().any():
            raise RuntimeError(f"{w}: the wiring's KCs are not the model's")
        for c in ('n_claws', 'apl_weight'):
            fr[c] = wc[c].to_numpy(dtype=object)
            r = lineage_v_table(fr, c, T_STRATA_ALL)
            crow.append(dict(key=_key('tc', w, c), wiring=w, cls=c, **r))
            for x in crosstab_rows(fr, c, w):
                xt.append(dict(x, key=_key('txc', w, c, x['value'], x['lineage'])))
        log(f'part T classes {w}: {time.time() - t0:.0f} s')
    px = pd.read_parquet(proxy_file())
    px = px[px.calyx == CALYX].set_index('kc_id')
    lin = lt['lineage'].reindex(px.index)
    pm = proxy_match(px['clone_proxy'], lin, px['kc_class_group'], px['clone_proxy_confident'], N_PERM_TABLE, SEED)
    pm_model = proxy_match(px['clone_proxy'].reindex(kcs.index), kcs['lineage'],
                           px['kc_class_group'].reindex(kcs.index), px['clone_proxy_confident'].reindex(kcs.index),
                           N_PERM_TABLE, SEED)
    prow = []
    for scope, m in (('all_rows', pm), ('model_kcs', pm_model)):
        prow += [dict(key=_key('tpx', scope, k), kc_class=k, scope=scope, mapping=json.dumps(m['mapping']),
                      agreement=m['agreement'], n_matched=m['n'],
                      **{kk: (json.dumps(v) if isinstance(v, dict) else v) for kk, v in c.items()})
                 for k, c in m['classes'].items()]
    place_df, cls_df = pd.DataFrame(place), pd.DataFrame(crow)
    outs = _write_outputs({'part_t_coverage.csv': pd.DataFrame(cov), 'part_t_crosstabs.csv': pd.DataFrame(xt),
                           'part_t_place.csv': place_df, 'part_t_classes.csv': cls_df,
                           'part_t_proxy.csv': pd.DataFrame(prow)})
    mp = place_df[place_df.scope == 'model']
    beside = lambda r: {s: dict(p95=r.get(f'{s}_perm_p95'), mean=r.get(f'{s}_perm_mean'), above=r.get(f'{s}_above'))
                        for s in r['strata'].split()}
    rec = dict(
        coverage=dict(n_model_kcs=int(len(kcs)), n_with_lineage=int(kcs.lineage.notna().sum()),
                      n_table_outside_zone_table=int(len(out_z))),
        place={f"{r['stat']}|{r['against']}": dict(value=r['value'], n=r['n'], strata=beside(r))
               for r in mp.to_dict('records')},
        classes={c: dict(v_mean=float(x.value.mean()), v_min=float(x.value.min()), v_max=float(x.value.max()),
                         n_above_within=int(x.within_above.sum()), n_above_fine=int(x.fine_above.sum()),
                         n_above_all=int(x.all_above.sum()), n_wirings=int(len(x))) for c, x in cls_df.groupby('cls')},
        proxy=dict(mapping=pm['mapping'], agreement=pm['agreement'],
                   classes={k: {kk: c[kk] for kk in ('share', 'verdict', 'own_share', 'own_verdict', 'differ',
                                                     'perm_mean', 'perm_p95', 'own_perm_mean', 'own_perm_p95',
                                                     'n_confident')}
                            for k, c in pm['classes'].items()}))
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
    from kcq import stage_readings as R
    from experiments import E90_model_stages as E90
    W = builder(wiring)['W']
    if not np.array_equal(np.asarray(W.index.get_level_values('kc_id')).astype(np.int64), claws.kc_id.to_numpy()) or \
            not np.array_equal(np.asarray(E90.glomerulus_of_claws(W)).astype(str), claws.glomerulus.to_numpy()):
        raise RuntimeError(f"{wiring}: the wiring's claws differ from its units metadata")
    return R.claw_boutons(W)


def wiring_statistic(claws: pd.DataFrame, kcs: pd.DataFrame, strata: Sequence[str] = G_STRATA_ALL,
                     n_perm: int = N_PERM_TABLE, seed: int = SEED) -> dict:
    """Part G's statistic on one wiring: Cramer's V between a claw's glomerulus and its KC's lineage over the claws of
    the KCs with a lineage (`kcs` by kc_id), against the lineages permuted among those KCs `n_perm` times at `seed`
    within each of `strata` (STRATA's or BESIDE_STRATA's names; a KC's claws move with it): value, n_claws, n_kcs
    and per stratum <s>_perm_mean, <s>_perm_p95, <s>_above."""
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
        col = stratum_column(s)
        groups = strata_groups(None if col is None else kcs.loc[with_l, col].to_numpy())
        rng = np.random.default_rng(seed)
        perms = [v_codes(gc, permute_within(lc, groups, rng)[cpos], len(gu), len(lu)) for _ in range(int(n_perm))]
        ps = perm_summary(out['value'], perms)
        out.update({f'{s}_perm_mean': ps['perm_mean'], f'{s}_perm_p95': ps['perm_p95'], f'{s}_above': ps['above']})
    return out


def sample_differently(real: Mapping) -> dict:
    """The names of part G on the real wiring: 'sample differently' above the within-type permutations' 95th
    percentile, 'beyond place' above those within KC type and sector; beside (the ruling), whether it is also above the
    fine type's and the cell's permutations (a name they do not support is a near-tie)."""
    out = dict(sample_differently=bool(real['within_above']), beyond_place=bool(real['place_above']))
    for s in ('fine', 'cell'):
        if f'{s}_above' in real:
            out[f'above_{s}'] = bool(real[f'{s}_above'])
    return out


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


def bouton_v_summary(bv: pd.DataFrame, real: str = REAL) -> dict:
    """Point 13 (the ruling): over the glomeruli with a V of bouton by lineage on every wiring of `bv` (rows of
    `bouton_table`'s V with a 'wiring' column), their number, how many have the real wiring's V above all the re-drawn
    wirings', and the claw-weighted mean V per wiring (the real wiring's beside the re-drawn ones' range)."""
    x = bv.dropna(subset=['cramers_v'])
    n_w = x.wiring.nunique() if len(x) else 0
    allw = bv.wiring.nunique()
    keep = x.groupby('glomerulus').wiring.nunique()
    keep = keep[keep == allw].index
    x = x[x.glomerulus.isin(keep)]
    if not len(x):
        return dict(n_glomeruli=0, n_real_above_all=0, expected_by_chance=0.0)
    V = x.pivot(index='glomerulus', columns='wiring', values='cramers_v')
    Nc = x.pivot(index='glomerulus', columns='wiring', values='n_claws')
    red = [w for w in V.columns if w != real]
    above = (V[real] > V[red].max(axis=1))
    wmean = {w: float(np.average(V[w], weights=Nc[w])) for w in V.columns}
    rv = [wmean[w] for w in red]
    return dict(n_glomeruli=int(len(V)), n_real_above_all=int(above.sum()),
                expected_by_chance=float(len(V) / (len(red) + 1)), glomeruli_real_above_all=sorted(above[above].index),
                weighted_mean_real=wmean.get(real), weighted_mean_redrawn_min=float(min(rv)) if rv else None,
                weighted_mean_redrawn_max=float(max(rv)) if rv else None, n_wirings_with_v=int(n_w))


def part_g(log=print) -> dict:
    """Part G (after the lock, the rulings and the identities made again; no model value): `wiring_statistic` on the
    eight wirings against 1,000 permutations among all, within KC type and within KC type and sector, and (the
    ruling's edit 2) within the fine type and within KC type and cell; the names (sample differently, beyond place,
    lineage-blind, every re-drawn wiring above its within-type percentile listed) and, beside, the glomeruli's shares,
    each lineage's most sampled glomerulus (point 4) and the boutons by lineage with their baseline on the re-drawn
    wirings (`bouton_v_summary`, point 13). Writes part_g_statistic.csv, part_g_glomeruli.csv, part_g_lead.csv,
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
        log(f'part G {w}: ({time.time() - t0:.0f} s)')
    st = pd.DataFrame(stat)
    real = st[st.wiring == REAL].iloc[0].to_dict()
    red = st[st.wiring != REAL].to_dict('records')
    bvt = pd.concat(bv, ignore_index=True)
    rec = dict(real={k: real[k] for k in ['value', 'n_claws', 'n_kcs'] + [f'{s}_{x}' for s in G_STRATA_ALL
                                                                         for x in ('perm_mean', 'perm_p95', 'above')]},
               **sample_differently(real), lineage_blind=lineage_blind(red),
               lineage_blind_beside={s: lineage_blind(red, s) for s in G_STRATA_ALL if s != 'within'},
               redrawn_above_within=[r['wiring'] for r in red if r['within_above']],
               redrawn={r['wiring']: {k: r[k] for k in ['value'] + [f'{s}_{x}' for s in G_STRATA_ALL
                                                                    for x in ('perm_p95', 'above')]} for r in red},
               bouton_v=bouton_v_summary(bvt))
    outs = _write_outputs({'part_g_statistic.csv': st, 'part_g_glomeruli.csv': pd.concat(gsh, ignore_index=True),
                           'part_g_lead.csv': pd.concat(lead, ignore_index=True),
                           'part_g_boutons.csv': pd.concat(bcount, ignore_index=True), 'part_g_bouton_v.csv': bvt})
    _write_json(results_dir() / 'part_g_record.json', rec)
    prov = _provenance('g', lock, rul, t0, outs, n_permutations=N_PERM_TABLE, seed=SEED)
    if len(rec['redrawn_above_within']) >= 2:
        log(f"part G: {rec['redrawn_above_within']} lie above their within-type percentile: part W waits for a "
            "planner's word (--f-word)")
    return dict(record=rec, provenance=prov)


# ---------------------------------------------------------------------------
# part W, lineage as a class of the model's co-responders

VERDICT_STRATA: Tuple[Tuple[str, str], ...] = (('within', 'stands_within_type'), ('place', 'stands_beyond_place'),
                                               ('fine', 'stands_within_fine'), ('cell', 'stands_beyond_cell'))


def verdict_row(x: pd.DataFrame) -> dict:
    """The verdicts over a model's wirings (rows of `class_rows`): E160's class (on the permutations among all KCs),
    and whether it stands within KC type, beyond place, within the fine type and (the ruling's edit 2) beyond the cell
    (the same count against those permutations' 95th percentile)."""
    s = x.share.to_numpy(dtype=float)
    v = E.class_verdict(s, x.perm_p95.to_numpy(dtype=float))
    out = dict(verdict=v['cls'], n_carries=v['n_carries'], n_above_perm=v['n_above_perm'], n_wirings=v['n_wirings'],
               need=v['need'], share_mean=float(np.mean(s)), share_min=float(np.min(s)), share_max=float(np.max(s)),
               perm_p95_mean=float(x.perm_p95.mean()), wirings=' '.join(x.wiring))
    for st, name in VERDICT_STRATA:
        col = f'{st}_perm_p95'
        if col in x.columns:
            vw = E.class_verdict(s, x[col].to_numpy(dtype=float))
            out[f'n_above_{st}'] = vw['n_above_perm']
            out[f'verdict_{st}'] = vw['cls']
            out[name] = bool(vw['cls'] != E.NOT_CLASSED and vw['n_above_perm'] >= vw['need'])
    return out


def own_wiring(rows: pd.DataFrame, stratum: str = 'within') -> dict:
    """One reading's 'on its own wiring' test (rows of the family held at one reading, one per wiring): the real
    wiring's share above its permutations' 95th percentile within `stratum` (of record within KC type; any stratum
    beside, the ruling's edit 6) and above every re-drawn wiring's share; False where the real wiring or every re-drawn
    one is missing."""
    real = rows[rows.wiring == REAL]
    red = rows[rows.wiring != REAL]
    if not len(real) or not len(red):
        return dict(holds=False, real=None, redrawn_max=None, p95=None, read=False, stratum=stratum)
    r = real.iloc[0]
    p95 = float(r[f'{stratum}_perm_p95'])
    hold = bool(r.share > p95 and r.share > red.share.max())
    return dict(holds=hold, real=float(r.share), redrawn_max=float(red.share.max()),
                redrawn_min=float(red.share.min()), p95=p95, read=True, stratum=stratum)


def on_its_own_wiring(megamat: Mapping, others: Mapping[str, Mapping]) -> dict:
    """'On its own wiring': at megamat's somata and at two or more of the three other readings."""
    n = int(sum(bool(o['holds']) for o in others.values()))
    return dict(holds=bool(megamat['holds'] and n >= 2), megamat=bool(megamat['holds']), n_other=n,
                others={k: bool(v['holds']) for k, v in others.items()})


def _own_all(fam: pd.DataFrame, other: pd.DataFrame, stratum: str) -> dict:
    """`on_its_own_wiring` against one stratum: megamat's rows `fam` and the three other readings' `other`."""
    m = own_wiring(fam, stratum)
    o = {rd: own_wiring(other[other.reading == rd], stratum) for rd in OTHER_READINGS}
    return dict(on_its_own_wiring(m, o), megamat_detail=m, others_detail=o)


def _suffixed(rows: List[dict], suffix: str) -> pd.DataFrame:
    """Rows of `class_rows` with their permutations' columns renamed to end in `suffix` (share and counts kept)."""
    df = pd.DataFrame(rows)
    return df.rename(columns={c: c + suffix for c in df.columns if 'perm' in c})


def _unsuffixed(df: pd.DataFrame, suffix: str) -> pd.DataFrame:
    return df.rename(columns={c: c[:-len(suffix)] for c in df.columns if c.endswith(suffix)})


def part_w(log=print, f_word: Optional[str] = None) -> dict:
    """Part W (after the lock, the rulings, the identities made again and parts T and G): lineage as a class at
    megamat's somata for the family held and A1 on every wiring saved (the reading of record and raw counts, all and
    responding KCs, 200 permutations among all, within KC type, within KC type and sector, within the fine type and,
    the ruling's edit 2, within KC type and cell), the verdicts, the real wiring against the re-drawn ones (of record
    within KC type; against sector, fine type and cell beside), each lineage's shares, and part C's three readings from
    part_c_n_odors.parquet. The ruling's edit 6: the lead glomerulus of record (E160's `kc_classes`) by lineage on the
    family held's eight runs, beside, naming nothing; the class again with 1,000 permutations for the family held at
    megamat (record and raw counts, all KCs) and at the three other readings (columns ending _1000); it refuses where
    part G's record reads not lineage-blind unless `f_word` names the planner's word. Writes part_w_variance.csv,
    part_w_variance_1000.csv, part_w_shares.csv, part_w_verdicts.csv, part_w_other_readings.csv,
    part_w_other_readings_1000.csv, part_w_other_verdicts.csv, part_w_lead_glomerulus.csv,
    part_w_lead_glomerulus_crosstab.csv and part_w_record.json."""
    lock, rul = _require_all()
    for p in ('part_t_record.json', 'part_g_record.json'):
        if not (results_dir() / p).exists():
            raise PermissionError(f'{p} missing: parts T and G come before part W')
    g = json.loads((results_dir() / 'part_g_record.json').read_text())
    if not g['lineage_blind']['blind'] and not f_word:
        raise PermissionError(f"part G reads not lineage-blind ({g.get('redrawn_above_within')}): part W waits for a "
                              "planner's word (--f-word)")
    t0 = time.time()
    kcs = model_kcs()
    od = E.reading_odors(W_READING)
    rows, rows1k, shares, lead, lead_x, runs_all = [], [], [], [], [], []
    for model in W_MODELS:
        runs = _model_runs(model)
        runs_all += list(runs.values())
        for w, run in runs.items():
            pop = E.values_at(run, W_READING, w)
            fr = lineage_frame(run, pop.responds, od, kcs)
            n_raw = raw_counts(run, w, od)
            for r in class_rows(fr, CLASS, n_raw, strata=W_STRATA_ALL):
                rows.append(dict(key=_key('w', model[1], w, r['count'], r['scope']), model=model[1], wiring=w, **r))
            for r in E.class_shares(fr[CLASS], fr['n_odors']).to_dict('records'):
                shares.append(dict(key=_key('wsh', model[1], w, r['value']), model=model[1], wiring=w, **r))
            if model == FAMILY_HELD:
                for r in class_rows(fr, CLASS, n_raw, strata=W_STRATA_ALL, n_perm=N_PERM_TABLE, scopes=('all',)):
                    rows1k.append(dict(key=_key('w1k', model[1], w, r['count'], r['scope']), model=model[1],
                                       wiring=w, **r))
                cl = E.kc_classes(run, od, pop.responds)
                fr['lead_glomerulus'] = cl['lead_glomerulus'].reindex(fr.index).to_numpy(dtype=object)
                lr = lineage_v_table(fr, 'lead_glomerulus', T_STRATA_ALL)
                lead.append(dict(key=_key('wlg', w), wiring=w, **lr))
                for x in crosstab_rows(fr, 'lead_glomerulus', w):
                    lead_x.append(dict(x, key=_key('wlgx', w, x['value'], x['lineage'])))
            log(f'part W {model[1]} {w}: {time.time() - t0:.0f} s')
    extra = check_run_files(runs_all, lock)
    ve, sh = pd.DataFrame(rows), pd.DataFrame(shares)
    ve1k = _suffixed([{k: v for k, v in r.items()} for r in rows1k], '_1000')
    ver = []
    for (m, count, scope), x in ve.groupby(['model', 'count', 'scope'], sort=False):
        ver.append(dict(key=_key('wv', m, count, scope), model=m, count=count, scope=scope,
                        of_record=bool(m == FAMILY_HELD[1] and count == 'record' and scope == 'all'), **verdict_row(x)))
    verdicts = pd.DataFrame(ver)
    # part C's three readings (the family held; part C not read again)
    cn = pd.read_parquet(_e160_file('part_c_n_odors.parquet'))
    cn = cn[cn.model == FAMILY_HELD[1]]
    orows, orows1k = [], []
    for (reading, w), x in cn.groupby(['reading', 'wiring'], sort=False):
        y = pd.Series(x['n_odors'].to_numpy(dtype=float), index=x['kc_id'].to_numpy(dtype=np.int64))
        k = kcs.reindex(y.index)
        if (k['kc_type'].astype(str).to_numpy() != x['kc_type'].astype(str).to_numpy()).any():
            raise ValueError(f'part C {reading} {w}: KC types differ from the wiring\'s')
        fr = pd.DataFrame({'n_odors': y, CLASS: k[CLASS], 'kc_type': k['kc_type'], 'kc_type_sector': k['kc_type_sector'],
                           'fine_type': k['fine_type'], 'kc_type_cell': k['kc_type_cell']}, index=y.index)
        r = class_rows(fr, CLASS, None, strata=W_STRATA_ALL, counts=('record',), scopes=('all',))[0]
        orows.append(dict(key=_key('wc', reading, w), reading=reading, wiring=w, **r))
        r = class_rows(fr, CLASS, None, strata=W_STRATA_ALL, n_perm=N_PERM_TABLE, counts=('record',),
                       scopes=('all',))[0]
        orows1k.append(dict(key=_key('wc1k', reading, w), reading=reading, wiring=w, **r))
    other = pd.DataFrame(orows)
    other1k = _suffixed(orows1k, '_1000')
    over = [dict(key=_key('wcv', rd), reading=rd, **verdict_row(x)) for rd, x in other.groupby('reading', sort=False)]
    fam = ve[(ve.model == FAMILY_HELD[1]) & ve.of_record]
    fam_raw = ve[(ve.model == FAMILY_HELD[1]) & (ve['count'] == 'raw') & (ve.scope == 'all')]
    own = {s: _own_all(fam, other, s) for s in ('within', 'place', 'fine', 'cell')}
    own_raw = _own_all(fam_raw, other, 'within')
    u1k = _unsuffixed(ve1k, '_1000')
    o1k = _unsuffixed(other1k, '_1000')
    fam1k = u1k[(u1k['count'] == 'record')]
    own_1000 = _own_all(fam1k, o1k, 'within')
    rec_row = verdicts[verdicts.of_record].iloc[0].to_dict()
    raw_row = verdicts[(verdicts.model == FAMILY_HELD[1]) & (verdicts['count'] == 'raw')
                       & (verdicts.scope == 'all')].iloc[0].to_dict()
    a1 = verdicts[(verdicts.model == A1[1]) & (verdicts['count'] == 'record') & (verdicts.scope == 'all')]
    mean_sh = sh[sh.model == FAMILY_HELD[1]].groupby('value')[['share_kcs', 'share_responses', 'share_coresponses',
                                                               'coresponses_over_kcs']].mean()
    lead_df = pd.DataFrame(lead)
    rec = dict(of_record=rec_row, raw=raw_row, of_record_1000=verdict_row(fam1k),
               raw_1000=verdict_row(u1k[u1k['count'] == 'raw']),
               a1=a1.iloc[0].to_dict() if len(a1) else None,
               beside={f"{r['model']}|{r['count']}|{r['scope']}": dict(
                   verdict=r['verdict'], stands_within_type=r.get('stands_within_type'),
                   stands_beyond_place=r.get('stands_beyond_place'), stands_within_fine=r.get('stands_within_fine'),
                   stands_beyond_cell=r.get('stands_beyond_cell'), share_mean=r['share_mean'])
                   for r in ver if not r['of_record']},
               own_wiring=own['within'], own_wiring_place=own['place'], own_wiring_fine=own['fine'],
               own_wiring_cell=own['cell'], own_wiring_raw=own_raw, own_wiring_1000=own_1000,
               other_readings={r['reading']: {k: r.get(k) for k in ('verdict', 'share_mean', 'stands_within_type',
                                                                     'stands_beyond_place', 'stands_within_fine',
                                                                     'stands_beyond_cell', 'n_wirings')}
                               for r in over},
               other_readings_1000={rd: verdict_row(x)['verdict'] for rd, x in o1k.groupby('reading', sort=False)},
               lead_glomerulus=dict(v_mean=float(lead_df.value.mean()), v_min=float(lead_df.value.min()),
                                    v_max=float(lead_df.value.max()),
                                    **{f'n_above_{s}': int(lead_df[f'{s}_above'].sum()) for s in T_STRATA_ALL},
                                    n_wirings=int(len(lead_df))),
               lineage_shares=json.loads(mean_sh.to_json(orient='index')), f_word=f_word,
               run_files_not_in_lock=extra)
    outs = _write_outputs({'part_w_variance.csv': ve, 'part_w_variance_1000.csv': ve1k, 'part_w_shares.csv': sh,
                           'part_w_verdicts.csv': verdicts, 'part_w_other_readings.csv': other,
                           'part_w_other_readings_1000.csv': other1k,
                           'part_w_other_verdicts.csv': pd.DataFrame(over),
                           'part_w_lead_glomerulus.csv': lead_df,
                           'part_w_lead_glomerulus_crosstab.csv': pd.DataFrame(lead_x)})
    _write_json(results_dir() / 'part_w_record.json', rec)
    prov = _provenance('w', lock, rul, t0, outs, n_permutations=N_PERMUTATIONS, n_permutations_beside=N_PERM_TABLE,
                       seed=SEED, models=[list(m) for m in W_MODELS], f_word=f_word)
    return dict(record=rec, provenance=prov)


# ---------------------------------------------------------------------------
# part O, the bound

def richest_lineage(lineage: pd.Series, n_odors: pd.Series) -> Tuple[str, float]:
    """The lineage with the largest share of the co-responses over its share of the KCs (E160's `class_shares`; a tie
    to the lower label), and that ratio."""
    shl = E.class_shares(lineage, n_odors)
    top = shl.sort_values(['coresponses_over_kcs', 'value'], ascending=[False, True]).iloc[0]
    return str(top.value), float(top.coresponses_over_kcs)


def part_o_guard(base: Sequence[Mapping], saved: pd.DataFrame, tol: float = O_GUARD_TOL) -> pd.DataFrame:
    """The ruling's edit 7: each wiring's values before the rule (O_GUARD_COLUMNS of `base`, one dict per wiring) equal
    the held rows of E160's zone rule (part_zone_o.csv, `saved`) within `tol`; RuntimeError otherwise. Returns the
    comparison."""
    held = saved[saved.reading.astype(str) == 'held'].set_index('wiring')
    rows = []
    for b in base:
        w = b['wiring']
        for c in O_GUARD_COLUMNS:
            theirs = float(held.loc[w, c]) if w in held.index else float('nan')
            d = abs(float(b[c]) - theirs)
            rows.append(dict(wiring=w, column=c, mine=float(b[c]), saved=theirs, abs_diff=d,
                             passed=bool(np.isfinite(d) and d <= tol)))
    out = pd.DataFrame(rows)
    if not out.passed.all():
        bad = out[~out.passed]
        raise RuntimeError(f"part O's guard: {bad[['wiring', 'column']].values.tolist()[:5]} differ from E160's "
                           'part_zone_o.csv')
    return out


def part_o(log=print) -> dict:
    """Part O (after part W): on the family held's eight megamat soma tables (reading of record), first the guard (the
    ruling's edit 7: k0, rate0, co0, strength0 and level0 of each table return the held rows of E160's part_zone_o.csv
    within 1e-9), then the lineage richest in co-responders for its share of KCs removed KC by KC with the response
    rate held (E160's `_run_removal`, its order seeded by [SEED, seed index]), the unheld reading beside; 'passes'
    E160's, with E160's random control. Writes part_o_guard.csv, part_o_tables.csv, part_o_summary.csv and
    part_o_record.json."""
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
    tabs, bases = {}, []
    for w in WIRINGS:
        Vdf = E.model_population(runs[w], W_READING, w).values
        V = Vdf.to_numpy(dtype=float)
        c0 = fs['crits'][E.RECORD]
        R0 = V > c0
        k0 = int(R0.sum())
        tabs[w] = (Vdf, V, c0, R0, k0)
        bases.append(dict(wiring=w, k0=k0, rate0=float(R0.mean()), co0=E.co_response(R0.astype(float)),
                          strength0=E._strength_error(V, R0, Vdf, ref), level0=E.level_who(R0.astype(float))))
    zo = _e160_file('part_zone_o.csv')
    guard = part_o_guard(bases, pd.read_csv(zo))
    orows = []
    for b in bases:
        w = b['wiring']
        Vdf, V, c0, R0, k0 = tabs[w]
        ids = np.asarray(Vdf.index.get_level_values('kc_id'))
        k = pd.Series(R0.sum(axis=1).astype(float), index=ids)
        lin = kcs['lineage'].reindex(ids)
        val, ratio = richest_lineage(pd.Series(lin.to_numpy(dtype=object), index=ids), k)
        members = ids[(lin.astype(str) == val).to_numpy()]
        rng = np.random.default_rng([SEED, E.seed_index(w)])
        order = list(rng.permutation(members))
        kc_pos = {kc: i for i, kc in enumerate(ids)}
        silence = {kc: (np.full(len(od), kc_pos[kc]), np.arange(len(od))) for kc in members}
        base = dict(b, lineage=val, lineage_coresponses_over_kcs=ratio, lineage_kcs=int(len(members)))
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
               .lineage.to_dict(), guard=dict(passed=True, max_abs_diff=float(guard.abs_diff.max())),
               run_files_not_in_lock=extra)
    outs = _write_outputs({'part_o_guard.csv': guard, 'part_o_tables.csv': otab, 'part_o_summary.csv': osummary})
    _write_json(results_dir() / 'part_o_record.json', rec)
    prov = _provenance('o', lock, rul, t0, outs, seed=SEED, e160_part_zone_o_sha256=_sha256_file(zo))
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
    """Part K (after the lock, the rulings and the identities made again): `kckc_table` on the hemibrain's counted
    matrix (E167's `counted_matrix('H')`) among the model KCs with a lineage, against 1,000 permutations within KC type,
    within KC type and sector and among all, and (the ruling's edit 2) within the fine type and within KC type and
    cell; per lineage its weight and pair shares beside. Writes part_k_table.csv,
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
    strata = {st: (None if stratum_column(st) is None else sub[stratum_column(st)]) for st in K_STRATA_ALL}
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
               above_fine=bool(r['fine_above']), above_cell=bool(r['cell_above']),
               **{f'{st}_p95': r[f'{st}_perm_p95'] for st in K_STRATA_ALL},
               **{f'{st}_perm_mean': r[f'{st}_perm_mean'] for st in K_STRATA_ALL},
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


def near_ties(letter: str, letter_raw: str, letter_1000: str, of_record: Mapping, own_fine: Mapping,
              own_cell: Mapping, a1_verdict: Optional[str] = None, g: Optional[Mapping] = None) -> List[str]:
    """The near-ties of the ruling's 'The letter and the names' (rule 5), each written as one and changing no letter:
    a letter that differs on megamat's raw counts or with 1,000 permutations; a deciding count at the need or one under
    it (the wirings carrying, above the permutations among all and, where the class is a handle or carries, above those
    within KC type); a (b) that the fine type's or the cell's permutations do not support; a (c) likewise; a class of
    A1's that differs from the family held's; and (part G's names) 'sample differently' or 'beyond place' that the fine
    type's or the cell's permutations do not support."""
    out = []
    if letter_raw != letter:
        out.append(f'letter on raw counts: ({letter_raw})')
    if letter_1000 != letter:
        out.append(f'letter with 1,000 permutations: ({letter_1000})')
    need, n = of_record.get('need'), of_record.get('n_wirings')
    counts = {'n_carries': of_record.get('n_carries'), 'n_above_perm': of_record.get('n_above_perm')}
    if of_record.get('verdict') in ('a handle', 'carries'):
        counts['n_above_within'] = of_record.get('n_above_within')
    for k, c in counts.items():
        if c is not None and need is not None and c in (need, need - 1):
            out.append(f'deciding count {k} {c} of {n} (need {need})')
    if letter == 'b':
        if not of_record.get('stands_within_fine'):
            out.append("(b) not supported by the fine type's permutations: the fine type's")
        if not of_record.get('stands_beyond_cell'):
            out.append("(b) not supported by the cell's permutations")
    if letter == 'c':
        if not own_fine.get('holds'):
            out.append("(c) not supported by the fine type's permutations")
        if not own_cell.get('holds'):
            out.append("(c) not supported by the cell's permutations")
    if a1_verdict is not None and a1_verdict != of_record.get('verdict'):
        out.append(f"A1's class ({a1_verdict}) differs from the family held's ({of_record.get('verdict')})")
    if g:
        for name in ('sample_differently', 'beyond_place'):
            if g.get(name):
                if name == 'sample_differently' and not g.get('above_fine'):
                    out.append("'sample differently' not above the fine type's permutations")
                if not g.get('above_cell'):
                    out.append(f"'{name.replace('_', ' ')}' not above the cell's permutations")
    return out


def letter_written(letter: str, of_record: Mapping, own_place: Mapping, own_cell: Mapping) -> str:
    """The letter as the note writes it (the ruling): '(b), the fine type's' where the handle does not stand within the
    fine type; '(c), on its own wiring, beyond place' where the permutations within KC type and sector and within KC
    type and cell both hold, else '(c), the lead is place's'; '(d), a handle that the KC type carries' or '(d), none'."""
    if letter == 'b':
        return '(b)' if of_record.get('stands_within_fine') else "(b), the fine type's"
    if letter == 'c':
        return ('(c), on its own wiring, beyond place' if own_place.get('holds') and own_cell.get('holds')
                else "(c), the lead is place's")
    if letter == 'd':
        return '(d), a handle that the KC type carries' if of_record.get('verdict') == 'a handle' else '(d), none'
    return f'({letter})'


def score(log=print) -> dict:
    """Part S: the letter of record and (e) to (i) beside, from the parts' records; the ruling's edit 8 adds the letter
    on raw counts and with 1,000 permutations, the class's standing within the fine type, beyond place and beyond the
    cell with their counts and the need, 'on its own wiring' against the sector, the fine type and the cell, A1's class,
    part G's and part K's beside flags and the near-ties. Writes score.json. Nothing is scored again; the note opens
    with the family's stage table as on record."""
    lock, rul = _require_all()
    t0 = time.time()
    rd = lambda n: json.loads((results_dir() / n).read_text())
    ident = rd('identity.json')
    again = rd(f'identity{AGAIN}.json')
    w, g, t, o, k = (rd(f'part_{p}_record.json') for p in 'wgtok')
    ok = bool(ident['passed'] and again['passed'])
    of = w['of_record']
    letter = outcome_letter(ok, of, w['own_wiring'])
    letter_raw = outcome_letter(ok, w['raw'], w['own_wiring_raw'])
    letter_1000 = outcome_letter(ok, w['of_record_1000'], w['own_wiring_1000'])
    a1 = (w.get('a1') or {}).get('verdict')
    nt = near_ties(letter, letter_raw, letter_1000, of, w['own_wiring_fine'], w['own_wiring_cell'], a1, g)
    rec = dict(letter=letter, letter_written=letter_written(letter, of, w['own_wiring_place'], w['own_wiring_cell']),
               outcome=OUTCOMES[letter], rule=OUTCOME_RULE, chance=CHANCES.get(letter),
               letter_raw=letter_raw, letter_1000=letter_1000,
               of_record={kk: of.get(kk) for kk in ('verdict', 'share_mean', 'share_min', 'share_max', 'perm_p95_mean',
                                                    'n_carries', 'n_above_perm', 'n_above_within', 'n_above_place',
                                                    'n_above_fine', 'n_above_cell', 'need', 'n_wirings',
                                                    'stands_within_type', 'stands_beyond_place',
                                                    'stands_within_fine', 'stands_beyond_cell')},
               stands_within_type=of.get('stands_within_type'), stands_within_fine=of.get('stands_within_fine'),
               stands_beyond_place=of.get('stands_beyond_place'), stands_beyond_cell=of.get('stands_beyond_cell'),
               own_wiring=w['own_wiring'], own_wiring_place=w['own_wiring_place'],
               own_wiring_fine=w['own_wiring_fine'], own_wiring_cell=w['own_wiring_cell'],
               a1_class=a1, other_readings=w['other_readings'], near_ties=nt,
               e=dict(sample_differently=g['sample_differently'], beyond_place=g['beyond_place'],
                      above_fine=g.get('above_fine'), above_cell=g.get('above_cell'), real=g['real']),
               f=dict(g['lineage_blind'], redrawn_above_within=g.get('redrawn_above_within'),
                      beside=g.get('lineage_blind_beside')),
               g=dict(place=t['place'], proxy=t['proxy']),
               h=dict(passes=o['passes'], record=o['record']),
               i=dict(above=k['above'], above_place=k['above_place'], above_all=k['above_all'],
                      above_fine=k.get('above_fine'), above_cell=k.get('above_cell'), weight_share=k['weight_share'],
                      pair_share=k['pair_share'], ratio=k['ratio'], within_p95=k['within_p95']),
               bouton_v=g.get('bouton_v'), lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'],
               host=_host(), time=_now())
    _write_json(results_dir() / 'score.json', rec)
    _provenance('score', lock, rul, t0, {'score.json': dict(sha256=_sha256_file(results_dir() / 'score.json'))})
    log(f"score: {rec['letter_written']} {OUTCOMES[letter]}; near-ties: {nt}")
    return rec


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=['identities', 'lock', 'rulings', 'identities_again', 't', 'g', 'tg', 'w', 'o', 'k',
                             'score'])
    ap.add_argument('--f-word', default=None,
                    help="part W only: the planner's word that lets it run where part G reads not lineage-blind")
    a = ap.parse_args(argv)
    if a.part == 'tg':      # the identities made again, then parts T and G, in one process (the builder runs once)
        rec = identities(suffix=AGAIN)
        if not rec['passed']:
            raise RuntimeError('the identities made again fail: an error of the edits, fixed before any read')
        part_t()
        part_g()
        return
    if a.part == 'w':
        part_w(f_word=a.f_word)
        return
    fn = {'identities': identities, 'lock': make_lock, 'rulings': make_rulings_record,
          'identities_again': lambda: identities(suffix=AGAIN), 't': part_t, 'g': part_g, 'o': part_o,
          'k': part_k, 'score': score}[a.part]
    fn()


if __name__ == '__main__':
    main()
