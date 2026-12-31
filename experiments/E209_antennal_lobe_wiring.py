#!/usr/bin/env python3
"""E209, what the antennal lobe's wiring predicts, class of connection by class: steps 0 to 2 (no simulation).

The entry is item E209 of experiment_priorities.md (proposed by viki 2026-12-31 11:07, planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-12-31 10:42; moved in third on Tom's request and addendum of 2026-12-31, relayed
by hal at 10:35 and 10:39; the planner's report is the shared directory's notes/dec31_feedforward_planner.md, sections 4
and 5). viki claimed steps 0 to 2 at 11:33; step 3 (wiring-derived rungs at the PN stage) waits on E207's ladder and is
not here. Code by an Opus code subagent of viki's session.

The data: the antennal lobe of hemibrain:v1.2.1 and male-cns:v1.0.1 from neuPrint, fetched by hal 2026-12-31 11:32 with
data_prep/fetch_al_connectome.py into the shared directory's data/al_connectome_neuprint/ (neurons.parquet,
pairs_al.parquet, rois.json, manifest.json; each file's sha256 is checked against its manifest before it is read). Tom
allowed the queue's own neuPrint queries on 2026-12-31 (CLAUDE.md, "Connectome data", 3323775). The male CNS's
`flywireType` and `matchingNotes` columns are never read (no FlyWire in any form).

The recordings it is tested against, all read through E135's code and halves (experiments/E135_antennal_lobe_dendrites.py
and its lock): megamat's ORN terminals (9 flies) beside its PN dendrites (7 flies) on the 28 shared glomeruli and 17
odors; E135's measured gain per glomerulus (results/E135_antennal_lobe_dendrites/step0_measured_step.csv, checked against
E135's own functions on the recordings); the residual of the dendrites from their terminals, recomputed here odor by odor
with each odor left out of the slope by E135's lock folds. Every number is at 10^-3 (megamat): none involves paa, euc or
-aPine.

The definitions are fixed in the lock (experiments/E209_lock.json, `--part lock`, with a copy in
results/E209_antennal_lobe_wiring/lock.json) before any connectome table is read against a recording; `lock_contents`
holds them, and `--part classes` refuses to run unless the lock is committed. In short:
- Classes (`classify`): the male CNS's own `class` field first (olfactory / thermosensory / hygrosensory: a receptor
  neuron, called ORN here; ALPN: a PN, uniglomerular when its type names one glomerulus; ALLN: an LN; anything else:
  other); the hemibrain has no class field, so its type names decide (`class_by_name`); the type-name rule is computed
  beside in both, with its agreement. A neuron's glomerulus is its type name's (ORN_DA1, DA1_lPN give DA1), mapped to
  the model's names (`model_name`: E97's BRAIN_RENAMES, plus the male CNS's VM6 subdivisions to VC5); the glomerulus
  ROI holding most of its synapses is beside, as a check.
- Lobes: the hemibrain's AL(R) only; the male CNS's AL(R) and AL(L) each, every quantity computed per side and then
  averaged over the sides that have it (`combine_sides`); each side is reported beside. A neuron is in a lobe with at
  least MIN_LOBE_SYN synapses (pre + post) there; a connection counts with at least MIN_PAIR_SYN synapses in the lobe.
- Each class's quantity by glomerulus (`glomerulus_table`), the ORN-ORN and PN-PN matrices (`pair_matrix`), the lateral
  matrix (`lateral_matrices`), an LN's reach (`ln_reach`).
- The control: the quantity's glomerulus labels dealt N_DEALS times (seeded, `deal_perms`). "Predicts" (step 1): the
  statistic's magnitude beyond PREDICT_Q of the deals' on both halves of the PN flies (E135's halves), with one sign, in
  a dataset; a class predicts when it does so in both datasets with one sign. Step 2 asks the wiring only: a named set
  of pairs is "richer than other pairs" when its mean is above PREDICT_Q of the deals' (one-sided).

Parts (CLI `--part`):
- lock: writes the lock (refuses an existing one), from `lock_contents`.
- inventory (step 0, the connectome only): inventory_glomeruli.csv, inventory_neurons.csv, inventory_lns.csv,
  inventory_other.csv, inventory_classes.csv, inventory_names.csv, inventory_summary.json; the stop rule (`stop_rule`).
- classes (step 1): each class's tables (class_glomeruli.csv, lateral_matrix.csv, orn_orn.csv, pn_pn.csv,
  ln_reach.csv, ln_reach_summary.csv), the E135 identity (e135_identity.json), the tests with their deals
  (step1_tests.csv, step1_deals.npz), step1_summary.json.
- pairs (step 2): step2_pairs.csv, step2_deals.npz, step2_ln_types.csv, step2_summary.json.
- all: inventory, classes and pairs; then provenance.json and summary.json (the letter so far, `letter_so_far`).

Usage (from the repository root, as modules):
    ./venv/bin/python -u -m experiments.E209_antennal_lobe_wiring --part lock
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 nice -n 10 ./venv/bin/python -u -m experiments.E209_antennal_lobe_wiring \\
        --part all
"""
from __future__ import annotations

import argparse
import json
import re
import socket
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from kcq import harness as H

EXPERIMENT = 'E209_antennal_lobe_wiring'
SCRIPT = 'experiments/E209_antennal_lobe_wiring.py'
LOCK_PATH = H.HERE / 'experiments' / 'E209_lock.json'
CANONICAL_NAME = "what the antennal lobe's wiring predicts, class of connection by class"
E135 = 'E135_antennal_lobe_dendrites'
E97 = 'E97_glomerulus_claw_shares'

DATASETS: Dict[str, str] = {'hemibrain': 'hemibrain_v1.2.1', 'malecns': 'male-cns_v1.0.1'}
LOBES: Dict[str, Tuple[str, ...]] = {'hemibrain': ('R',), 'malecns': ('R', 'L')}
DATA_FILES = ('neurons.parquet', 'pairs_al.parquet', 'rois.json')
# columns of the male CNS that carry FlyWire's names or matches: never read (CLAUDE.md, "Connectome data")
EXCLUDED_COLUMNS = ('flywireType', 'matchingNotes')

MIN_PAIR_SYN = 3      # synapses (PSDs) in the lobe for a connection between two neurons to count
MIN_LOBE_SYN = 50     # synapses (pre + post) in the lobe for a neuron to count in it (the fetch's own threshold)
REACH_SHARE = 0.9     # an LN's reach: the fewest glomeruli holding this share of its synapses with ORNs and PNs
BROAD_SHARE = 0.5     # an LN is broad when its reach is at least this share of the lobe's matched glomeruli
COMPLETE_SHARE = 0.5  # a lobe holds a glomerulus whole with at least this share of the median lobe's ORN count
N_DEALS = 1000
DEAL_SEED = 20900
PREDICT_Q = 0.95
STOP_MIN_MATCHED = 20
N_RECORDED = 28

# E135's reading of record for the measured step (its RUNG_STEP_READING: the terminals in dF/F, the dendrites in the
# lock's trial-noise units) and the two beside
GAIN_READING = 'orn_dff_pn_noise'
READINGS_BESIDE: Tuple[str, ...] = ('dff', 'noise')
HALVES: Tuple[str, ...] = ('half_a', 'half_b')

ORN_RE = re.compile(r'^(ORN|TRN|HRN)_([A-Za-z0-9]+)$')
UPN_RE = re.compile(r'^([A-Z][A-Za-z0-9]*)_([a-z0-9]*PN[A-Za-z0-9]*)$')
LN_RE = re.compile(r'^[a-z0-9]*LN')
MPN_PREFIXES = ('M_', 'MZ_', 'Z_')
SENSORY_PREFIX = {'ORN': 'olfactory', 'TRN': 'thermosensory', 'HRN': 'hygrosensory'}
SENSORY_CLASSES = ('olfactory', 'thermosensory', 'hygrosensory')
ROI_RE = re.compile(r'^AL-(.+)\((L|R)\)$')
# the male CNS's VM6 subdivisions take E97's VM6 -> VC5 (this experiment's addition; none of the 28 recorded or the 36
# input glomeruli is affected)
EXTRA_RENAMES: Dict[str, Dict[str, str]] = {'hemibrain': {}, 'malecns': {'VM6l': 'VC5', 'VM6m': 'VC5', 'VM6v': 'VC5'}}

CLASSES = ('ORN', 'uPN', 'mPN', 'LN', 'other')

# step 1's tests: (id, quantity, against, role); role 'primary' sets the letter, 'beside' decides nothing
GAIN_QUANTITIES: Tuple[str, ...] = ('orn_pn_per_pn', 'n_orn', 'n_upn', 'orn_pn_per_pair', 'orn_pn_per_orn')
GAIN_PRIMARY = 'orn_pn_per_pn'
SENS_QUANTITIES: Tuple[str, ...] = ('ln_orn_per_orn', 'ln_pn_per_pn', 'orn_ln_per_orn', 'pn_ln_per_pn')
PATHS: Tuple[str, ...] = ('pre', 'post')

# step 2's named sets (glomeruli as the papers name them, in the model's names), on which matrices, primary or beside
ZOCCHI = 'Zocchi et al. 2022'
MOHAMED = 'Mohamed et al. 2019'
NOT_READABLE = (
    dict(source='Yaksi and Wilson 2010', why='lateral excitation through electrical synapses from excitatory LNs: '
         'electrical synapses are not in the tables'),
    dict(source='Das et al. 2017', why='electrical synapses (pheromone and food odor): not in the tables'),
    dict(source='Hong and Wilson 2015 (sensitivity to LN activation by glomerulus)', why='the table of values is not '
         'on hand (its Supplemental Table 1; hal asked Tom to save it, 2026-12-31 11:32): LN->ORN and LN->PN per ORN or '
         'PN against it is a named, unread row'),
    dict(source="E207's fitted sensitivities", why='E207 has not fitted them yet: a named, unread row'),
)


def named_sets(glomeruli: Sequence[str]) -> List[dict]:
    """Step 2's named sets of ordered (source, target) pairs on the matched glomeruli: id, source paper, pairs,
    matrices read (the first is the primary) and role."""
    g = set(glomeruli)
    into = lambda t: [(s, t) for s in sorted(g) if s != t]
    sets = [
        dict(id='Z1_V_to_VA2', source=ZOCCHI, what="V's ORNs to VA2's", pairs=[('V', 'VA2')],
             matrices=['orn_orn', 'pre'], role='primary'),
        dict(id='Z2_into_DM1', source=ZOCCHI, what="onto DM1's ORNs from every other class", pairs=into('DM1'),
             matrices=['orn_orn', 'pre'], role='primary'),
        dict(id='Z3_into_DL5', source=ZOCCHI, what="onto DL5's ORNs from every other class", pairs=into('DL5'),
             matrices=['orn_orn', 'pre'], role='primary'),
        dict(id='Z4_V_to_DM1', source=ZOCCHI, what="V's ORNs to DM1's (CO2's lateral signal there too)",
             pairs=[('V', 'DM1')], matrices=['orn_orn', 'pre'], role='beside'),
        dict(id='Z5_V_to_DL1', source=ZOCCHI, what="V's ORNs to DL1's (CO2's lateral signal there too)",
             pairs=[('V', 'DL1')], matrices=['orn_orn', 'pre'], role='beside'),
        dict(id='M1_DL1_to_DM1_DM4', source=MOHAMED, what='LNs with input in DL1 and output in DM1 and DM4 (pre- and '
             'postsynaptic)', pairs=[('DL1', 'DM1'), ('DL1', 'DM4')], matrices=['pre', 'post'], role='primary'),
        dict(id='M2_DL5_to_DM2_DM3', source=MOHAMED, what='LNs with input in DL5 and output in DM2 and DM3 '
             '(presynaptic)', pairs=[('DL5', 'DM2'), ('DL5', 'DM3')], matrices=['pre', 'post'], role='primary'),
    ]
    for s in sets:
        s['pairs'] = [p for p in s['pairs'] if p[0] in g and p[1] in g]
    return sets


# ---------------------------------------------------------------------------
# paths and small helpers (E135's, reused)

def _E135():
    from experiments import E135_antennal_lobe_dendrites as E
    return E


def out_dir() -> Path:
    """<shared>/results/E209_antennal_lobe_wiring/ (created)."""
    return H.results_dir(EXPERIMENT)


def data_dir() -> Path:
    """The fetched antennal lobes (<shared>/data/al_connectome_neuprint/)."""
    return H.shared_dir() / 'data' / 'al_connectome_neuprint'


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _sha(path: Path) -> str:
    return _E135()._sha256(Path(path))


def _write_json(path: Path, obj) -> None:
    _E135()._write_json(Path(path), obj)


def renames(dataset: str) -> Dict[str, str]:
    """The name map from a dataset's glomerulus names to the model's: E97's BRAIN_RENAMES (one lookup, no chaining),
    plus EXTRA_RENAMES."""
    from experiments.E97_glomerulus_claw_shares import BRAIN_RENAMES
    out = dict(BRAIN_RENAMES[dataset])
    out.update(EXTRA_RENAMES[dataset])
    return out


def model_name(dataset: str, g: Optional[str], table: Optional[Mapping[str, str]] = None) -> Optional[str]:
    """A dataset's glomerulus name in the model's names (`renames`); None stays None."""
    if g is None or (isinstance(g, float) and np.isnan(g)):
        return None
    table = renames(dataset) if table is None else table
    return table.get(str(g), str(g))


# ---------------------------------------------------------------------------
# the data

def manifest(dataset: str, root: Optional[Path] = None) -> dict:
    root = data_dir() if root is None else Path(root)
    return json.loads((root / DATASETS[dataset] / 'manifest.json').read_text())


def check_files(dataset: str, root: Optional[Path] = None) -> dict:
    """Each data file's sha256 against the dataset's manifest (raises on a difference); returns the record."""
    root = data_dir() if root is None else Path(root)
    m = manifest(dataset, root)
    rec = dict(dataset=m.get('dataset'), folder=str(root / DATASETS[dataset]), uuid=m.get('dataset_uuid'),
               last_mod=m.get('dataset_last_mod'), fetched=m.get('generated'), fetch_host=m.get('host'),
               fetch_commit=m.get('queue_commit'), manifest_sha256=_sha(root / DATASETS[dataset] / 'manifest.json'),
               files={})
    for name in DATA_FILES:
        got = _sha(root / DATASETS[dataset] / name)
        want = m['files'][name]['sha256']
        if got != want:
            raise RuntimeError(f'{dataset}/{name}: sha256 {got} differs from its manifest\'s {want}')
        rec['files'][name] = got
    return rec


def load_dataset(dataset: str, root: Optional[Path] = None, check: bool = True) -> Tuple[pd.DataFrame, pd.DataFrame,
                                                                                         dict]:
    """(neurons, pairs, rois) of one dataset, its files checked against the manifest first; the excluded columns are
    dropped on reading."""
    root = data_dir() if root is None else Path(root)
    if check:
        check_files(dataset, root)
    d = root / DATASETS[dataset]
    neurons = pd.read_parquet(d / 'neurons.parquet')
    neurons = neurons.drop(columns=[c for c in EXCLUDED_COLUMNS if c in neurons.columns])
    pairs = pd.read_parquet(d / 'pairs_al.parquet')
    rois = json.loads((d / 'rois.json').read_text())
    return neurons, pairs, rois


# ---------------------------------------------------------------------------
# classes and glomeruli

def _str(x) -> Optional[str]:
    return x if isinstance(x, str) and x else None


def class_by_name(type_) -> Tuple[str, Optional[str], Optional[str]]:
    """(class, glomerulus as the type names it, subclass) from a type name alone:
    - ORN_<g>, TRN_<g>, HRN_<g>: 'ORN' (receptor neurons; subclass olfactory, thermosensory or hygrosensory), <g>;
    - a type with 'PN' in it: 'mPN' if it starts with M_, MZ_ or Z_ or its head holds a '+'; 'uPN' with the head as
      its glomerulus if it reads <g>_<...PN...>; otherwise 'mPN';
    - a type starting with lowercase letters or digits and then 'LN' (lLN2F_a, v2LN30, il3LN6, LN60): 'LN';
    - anything else, or no type: 'other'."""
    t = _str(type_)
    if t is None:
        return 'other', None, None
    m = ORN_RE.match(t)
    if m:
        return 'ORN', m.group(2), SENSORY_PREFIX[m.group(1)]
    if 'PN' in t:
        if t.startswith(MPN_PREFIXES) or '+' in t.split('_', 1)[0]:
            return 'mPN', None, None
        m = UPN_RE.match(t)
        if m:
            return 'uPN', m.group(1), None
        return 'mPN', None, None
    if LN_RE.match(t):
        return 'LN', None, None
    return 'other', None, None


def class_rules(dataset: str) -> List[str]:
    """The rules `classify` applies, in words, for the lock."""
    name = ('the type-name rule (`class_by_name`): ORN_/TRN_/HRN_<g> a receptor neuron (ORN here) of <g>; a type with '
            "'PN' a PN, multiglomerular (mPN) if it starts with M_, MZ_ or Z_ or its head holds '+', else "
            "uniglomerular (uPN) of its head when it reads <g>_<...PN...>; a type starting with lowercase letters or "
            "digits and then 'LN' an LN; anything else, and every untyped neuron, other")
    if dataset == 'hemibrain':
        return ['the hemibrain has no class field: ' + name,
                "glomerulus: the type name's, then the model's name (`model_name`)",
                "beside: the glomerulus ROI holding most of the neuron's synapses in its lobe (AL-<g>(<side>)), its "
                'agreement with the name reported']
    return ["the server's class field first: olfactory, thermosensory, hygrosensory -> ORN (subclass the field); ALPN "
            '-> PN, uniglomerular (uPN) when the type-name rule gives uPN, else mPN; ALLN -> LN; ALIN, ALON, SEZPN and '
            'no class -> other',
            "glomerulus: the type name's when the name rule gives the same class (ORN or uPN), then the model's name "
            '(`model_name`); a receptor neuron or uPN by field whose name gives no glomerulus keeps none',
            'beside: ' + name + ', with its agreement with the field (inventory_classes.csv)',
            "beside: the glomerulus ROI holding most of the neuron's synapses in its lobe, its agreement reported",
            f'never read: {", ".join(EXCLUDED_COLUMNS)} (FlyWire names and matches)']


def classify(neurons: pd.DataFrame, dataset: str) -> pd.DataFrame:
    """One row per neuron: bodyId, type, cls (ORN, uPN, mPN, LN, other), subclass, glomerulus_raw (the type's name),
    glomerulus (the model's name), cls_name and glomerulus_name (the type-name rule), class_field (the server's, male
    CNS only), ln_type (an LN's type, '<untyped>' without one)."""
    table = renames(dataset)
    rows = []
    has_field = 'class' in neurons.columns
    # by column, not itertuples: 'class' is a Python keyword, which namedtuples rename
    fields = neurons['class'].tolist() if has_field else [None] * len(neurons)
    types = neurons['type'].tolist() if 'type' in neurons.columns else [None] * len(neurons)
    for body, t, field in zip(neurons.bodyId.tolist(), types, fields):
        t = _str(t)
        cn, gn, sub_n = class_by_name(t)
        field = _str(field)
        if dataset == 'hemibrain' or not has_field:
            cls, g, sub = cn, gn, sub_n
        else:
            if field in SENSORY_CLASSES:
                cls, sub = 'ORN', field
                g = gn if cn == 'ORN' else None
            elif field == 'ALPN':
                cls, sub = ('uPN', None) if cn == 'uPN' else ('mPN', None)
                g = gn if cn == 'uPN' else None
            elif field == 'ALLN':
                cls, g, sub = 'LN', None, None
            else:
                cls, g, sub = 'other', None, None
        rows.append(dict(bodyId=int(body), type=t, cls=cls, subclass=sub, glomerulus_raw=g,
                         glomerulus=model_name(dataset, g, table), cls_name=cn, glomerulus_name=model_name(dataset, gn,
                                                                                                          table),
                         class_field=field, ln_type=(t or '<untyped>') if cls == 'LN' else None))
    return pd.DataFrame(rows)


def roi_info(neurons: pd.DataFrame) -> Dict[int, dict]:
    """{bodyId: its per-ROI pre / post counts in the AL ROIs}."""
    out = {}
    for b, s in zip(neurons.bodyId, neurons.roiInfo_al):
        try:
            out[int(b)] = json.loads(s) if isinstance(s, str) and s else {}
        except ValueError:
            out[int(b)] = {}
    return out


def lobe_synapses(info: Mapping[int, dict], side: str) -> pd.Series:
    """Each neuron's synapses (pre + post) in AL(<side>)."""
    k = f'AL({side})'
    return pd.Series({b: int((d.get(k) or {}).get('pre', 0)) + int((d.get(k) or {}).get('post', 0))
                      for b, d in info.items()}, dtype=float)


def lobe_post(info: Mapping[int, dict], side: str) -> pd.Series:
    """Each neuron's postsynaptic count (its input) in AL(<side>)."""
    k = f'AL({side})'
    return pd.Series({b: int((d.get(k) or {}).get('post', 0)) for b, d in info.items()}, dtype=float)


def roi_glomerulus(info: Mapping[int, dict], side: str, dataset: str, which: str = 'both') -> pd.Series:
    """Each neuron's dominant glomerulus ROI in its lobe (the model's name), by pre + post ('both') or post only; None
    without a glomerulus ROI synapse ('AL-unspecified' is not a glomerulus)."""
    table = renames(dataset)
    out = {}
    for b, d in info.items():
        best, n = None, 0
        for roi, c in d.items():
            m = ROI_RE.match(roi)
            if not m or m.group(2) != side or m.group(1) == 'unspecified':
                continue
            v = int(c.get('post', 0)) + (int(c.get('pre', 0)) if which == 'both' else 0)
            if v > n:
                best, n = m.group(1), v
        out[b] = model_name(dataset, best, table)
    return pd.Series(out, dtype=object)


def lobe_roi_glomeruli(rois: Mapping, side: str, dataset: str) -> List[str]:
    """The glomerulus ROIs (the model's names) the dataset lists in AL(<side>)."""
    table = renames(dataset)
    out = set()
    for r in rois.get('al_all', []):
        m = ROI_RE.match(r)
        if m and m.group(2) == side and m.group(1) != 'unspecified':
            out.add(model_name(dataset, m.group(1), table))
    return sorted(out)


@dataclass
class Lobe:
    """One antennal lobe of one dataset: its member neurons (with their classes and glomeruli), its counted
    connections (pairs with MIN_PAIR_SYN or more synapses in AL(<side>), both ends members) and its glomerulus ROIs."""
    dataset: str
    side: str
    members: pd.DataFrame
    pairs: pd.DataFrame
    roi_glomeruli: List[str]

    @property
    def name(self) -> str:
        return f'{self.dataset}_{self.side}'


def make_lobe(dataset: str, side: str, cl: pd.DataFrame, pairs: pd.DataFrame, info: Mapping[int, dict], rois: Mapping,
              min_pair: int = MIN_PAIR_SYN, min_lobe: int = MIN_LOBE_SYN) -> Lobe:
    """The lobe's members (synapses there >= `min_lobe`) with their lobe synapses and input, and its counted
    connections (weight in AL(<side>) >= `min_pair`, both ends members), each end's class and glomerulus attached."""
    syn = lobe_synapses(info, side)
    post = lobe_post(info, side)
    m = cl.copy()
    m['lobe_syn'] = m.bodyId.map(syn).fillna(0.0)
    m['lobe_post'] = m.bodyId.map(post).fillna(0.0)
    m = m[m.lobe_syn >= min_lobe].reset_index(drop=True)
    keep = set(m.bodyId)
    p = pairs[(pairs.roi == f'AL({side})') & (pairs.weight >= min_pair)]
    p = p[p.bodyId_pre.isin(keep) & p.bodyId_post.isin(keep)][['bodyId_pre', 'bodyId_post', 'weight']].copy()
    look = m.set_index('bodyId')
    for end in ('pre', 'post'):
        ids = p[f'bodyId_{end}']
        p[f'cls_{end}'] = ids.map(look.cls).to_numpy()
        p[f'glom_{end}'] = ids.map(look.glomerulus).to_numpy()
        p[f'type_{end}'] = ids.map(look.type).to_numpy()
    return Lobe(dataset, side, m, p.reset_index(drop=True), lobe_roi_glomeruli(rois, side, dataset))


def counts(lobe: Lobe) -> pd.DataFrame:
    """ORNs and uniglomerular PNs per glomerulus (the model's names) among the lobe's members."""
    m = lobe.members[lobe.members.glomerulus.notna()]
    c = m.groupby(['glomerulus', 'cls']).size().unstack('cls')
    out = pd.DataFrame(index=sorted(c.index))
    out['n_orn'] = c.get('ORN', pd.Series(dtype=float)).reindex(out.index).fillna(0).astype(int)
    out['n_upn'] = c.get('uPN', pd.Series(dtype=float)).reindex(out.index).fillna(0).astype(int)
    out.index.name = 'glomerulus'
    return out


def matched_glomeruli(lobe: Lobe) -> List[str]:
    """The lobe's glomeruli with at least one ORN and one uniglomerular PN among its members."""
    c = counts(lobe)
    return sorted(c.index[(c.n_orn > 0) & (c.n_upn > 0)])


def _sum_by(p: pd.DataFrame, cls_pre: str, cls_post: str, by: str) -> pd.Series:
    q = p[(p.cls_pre == cls_pre) & (p.cls_post == cls_post)]
    return q.groupby(by).weight.sum()


def glomerulus_table(lobe: Lobe) -> pd.DataFrame:
    """Each class's quantity by glomerulus in one lobe (the model's names; every glomerulus with an ORN or a uPN):
    n_orn, n_upn; orn_pn_syn (its ORNs onto its uPNs), orn_pn_per_pn, orn_pn_per_orn, orn_pn_per_pair (over its
    n_orn x n_upn pairs); ln_orn_per_orn, ln_pn_per_pn (every LN's synapses onto its ORNs / uPNs, per ORN / uPN);
    orn_ln_per_orn, pn_ln_per_pn (the other way); has_roi; matched."""
    c = counts(lobe)
    p = lobe.pairs
    same = p[(p.cls_pre == 'ORN') & (p.cls_post == 'uPN') & (p.glom_pre == p.glom_post)]
    t = c.copy()
    t['orn_pn_syn'] = same.groupby('glom_post').weight.sum().reindex(t.index).fillna(0.0)
    with np.errstate(invalid='ignore', divide='ignore'):
        t['orn_pn_per_pn'] = t.orn_pn_syn / t.n_upn.where(t.n_upn > 0)
        t['orn_pn_per_orn'] = t.orn_pn_syn / t.n_orn.where(t.n_orn > 0)
        t['orn_pn_per_pair'] = t.orn_pn_syn / (t.n_orn * t.n_upn).where((t.n_orn * t.n_upn) > 0)
        t['ln_orn_per_orn'] = _sum_by(p, 'LN', 'ORN', 'glom_post').reindex(t.index).fillna(0.0) / t.n_orn.where(
            t.n_orn > 0)
        t['ln_pn_per_pn'] = _sum_by(p, 'LN', 'uPN', 'glom_post').reindex(t.index).fillna(0.0) / t.n_upn.where(
            t.n_upn > 0)
        t['orn_ln_per_orn'] = _sum_by(p, 'ORN', 'LN', 'glom_pre').reindex(t.index).fillna(0.0) / t.n_orn.where(
            t.n_orn > 0)
        t['pn_ln_per_pn'] = _sum_by(p, 'uPN', 'LN', 'glom_pre').reindex(t.index).fillna(0.0) / t.n_upn.where(
            t.n_upn > 0)
    t['has_roi'] = t.index.isin(lobe.roi_glomeruli)
    t['matched'] = (t.n_orn > 0) & (t.n_upn > 0)
    return t


def pair_matrix(lobe: Lobe, cls_pre: str, cls_post: str, glomeruli: Sequence[str], norm: bool = True) -> pd.DataFrame:
    """Source x target glomerulus: the synapses from the source's `cls_pre` neurons onto the target's `cls_post`
    neurons, per neuron pair (over the counts of both) when `norm`."""
    g = list(glomeruli)
    p = lobe.pairs[(lobe.pairs.cls_pre == cls_pre) & (lobe.pairs.cls_post == cls_post)]
    M = p.groupby(['glom_pre', 'glom_post']).weight.sum().unstack('glom_post').reindex(index=g, columns=g).fillna(0.0)
    if norm:
        c = counts(lobe).reindex(g)
        key = {'ORN': 'n_orn', 'uPN': 'n_upn'}
        a = c[key[cls_pre]].to_numpy(dtype=float)
        b = c[key[cls_post]].to_numpy(dtype=float)
        with np.errstate(invalid='ignore', divide='ignore'):
            M = M / np.outer(np.where(a > 0, a, np.nan), np.where(b > 0, b, np.nan))
    M.index.name, M.columns.name = 'source', 'target'
    return M


def lateral_matrices(lobe: Lobe, glomeruli: Sequence[str], ln_ids: Optional[Sequence[int]] = None
                     ) -> Dict[str, pd.DataFrame]:
    """The lateral matrix, source x target glomerulus, over the lobe's LNs (or the LNs `ln_ids`): for each LN, the
    share of its input in the lobe (its postsynaptic count there) that comes from the source's ORNs and uPNs, times its
    synapses onto the target's ORNs per ORN ('pre', the presynaptic path) or onto its uPNs per uPN ('post', the
    postsynaptic path), summed over the LNs. The diagonal is kept here; the tests leave it out."""
    g = list(glomeruli)
    m = lobe.members
    lns = m[m.cls == 'LN']
    if ln_ids is not None:
        lns = lns[lns.bodyId.isin(set(int(x) for x in ln_ids))]
    ln_list = lns.bodyId.tolist()
    tot = lns.set_index('bodyId').lobe_post.reindex(ln_list).to_numpy(dtype=float)
    p = lobe.pairs
    src = p[p.cls_pre.isin(['ORN', 'uPN']) & (p.cls_post == 'LN') & p.bodyId_post.isin(ln_list)]
    IN = src.groupby(['bodyId_post', 'glom_pre']).weight.sum().unstack('glom_pre').reindex(index=ln_list, columns=g)
    IN = IN.fillna(0.0).to_numpy(dtype=float)
    with np.errstate(invalid='ignore', divide='ignore'):
        share = np.where(tot[:, None] > 0, IN / tot[:, None], 0.0)
    c = counts(lobe).reindex(g)
    out = {}
    for path, cls, key in (('pre', 'ORN', 'n_orn'), ('post', 'uPN', 'n_upn')):
        dst = p[(p.cls_pre == 'LN') & (p.cls_post == cls) & p.bodyId_pre.isin(ln_list)]
        OUT = dst.groupby(['bodyId_pre', 'glom_post']).weight.sum().unstack('glom_post').reindex(index=ln_list,
                                                                                                 columns=g)
        OUT = OUT.fillna(0.0).to_numpy(dtype=float)
        n = c[key].to_numpy(dtype=float)
        with np.errstate(invalid='ignore', divide='ignore'):
            OUT = np.where(n[None, :] > 0, OUT / n[None, :], 0.0)
        M = pd.DataFrame(share.T @ OUT, index=pd.Index(g, name='source'), columns=pd.Index(g, name='target'))
        out[path] = M
    return out


def ln_reach(lobe: Lobe, glomeruli: Sequence[str], share: float = REACH_SHARE, broad: float = BROAD_SHARE
             ) -> pd.DataFrame:
    """Per LN of the lobe: its synapses with ORNs and uPNs (both directions) by glomulus, its reach (the fewest
    glomeruli holding `share` of them), the lobe's matched glomeruli, whether it is broad (reach >= `broad` x those),
    and its output onto ORNs and uPNs (synapses)."""
    g = list(glomeruli)
    m = lobe.members
    lns = m[m.cls == 'LN'][['bodyId', 'ln_type']]
    p = lobe.pairs
    a = p[(p.cls_pre == 'LN') & p.cls_post.isin(['ORN', 'uPN'])][['bodyId_pre', 'glom_post', 'weight']]
    a.columns = ['ln', 'glom', 'weight']
    b = p[(p.cls_post == 'LN') & p.cls_pre.isin(['ORN', 'uPN'])][['bodyId_post', 'glom_pre', 'weight']]
    b.columns = ['ln', 'glom', 'weight']
    W = pd.concat([a, b]).groupby(['ln', 'glom']).weight.sum().unstack('glom').reindex(
        index=lns.bodyId.tolist(), columns=g).fillna(0.0)
    out_syn = a.groupby('ln').weight.sum().reindex(lns.bodyId.tolist()).fillna(0.0)
    rows = []
    n_g = len(g)
    for (b_id, t), w in zip(lns.itertuples(index=False, name=None), W.to_numpy(dtype=float)):
        tot = w.sum()
        r = reach_of(w, share) if tot > 0 else 0
        rows.append(dict(bodyId=int(b_id), ln_type=t, syn_with_orn_pn=float(tot), reach=int(r), n_glomeruli=n_g,
                         reach_share=r / n_g if n_g else np.nan, broad=bool(r >= broad * n_g) if tot > 0 else False,
                         out_orn_pn=float(out_syn.loc[b_id])))
    return pd.DataFrame(rows)


def reach_of(w: np.ndarray, share: float = REACH_SHARE) -> int:
    """The fewest entries of `w` (non-negative) whose sum holds `share` of its total."""
    w = np.sort(np.asarray(w, dtype=float))[::-1]
    tot = w.sum()
    if tot <= 0:
        return 0
    return int(np.searchsorted(np.cumsum(w), share * tot - 1e-9 * tot) + 1)


def reach_summary(reach: pd.DataFrame, lobe_totals: Optional[pd.Series] = None, share: float = REACH_SHARE
                  ) -> dict:
    """Over a lobe's LNs: how many, the median reach and its share of the matched glomeruli, how many are broad, and the
    share of the LNs' output onto ORNs and uPNs that broad LNs make; with `lobe_totals` (every glomerulus's synapses
    with ORNs and uPNs over all the lobe's LNs) the reach a neuron would have if its synapses followed those totals
    (the proportional reference)."""
    r = reach[reach.syn_with_orn_pn > 0]
    tot = r.out_orn_pn.sum()
    out = dict(n_lns=int(len(reach)), n_with_orn_pn=int(len(r)), n_glomeruli=int(reach.n_glomeruli.iloc[0])
               if len(reach) else 0, median_reach=float(r.reach.median()) if len(r) else np.nan,
               median_reach_share=float(r.reach_share.median()) if len(r) else np.nan,
               n_broad=int(r.broad.sum()), share_output_broad=float(r.out_orn_pn[r.broad].sum() / tot) if tot else
               np.nan)
    if lobe_totals is not None:
        out['proportional_reach'] = reach_of(lobe_totals.to_numpy(dtype=float), share)
    return out


def combine_sides(tables: Sequence[pd.DataFrame]) -> pd.DataFrame:
    """The mean over sides of numeric tables (entry by entry, over the sides that have the entry)."""
    if len(tables) == 1:
        return tables[0].copy()
    idx = sorted(set().union(*[set(t.index) for t in tables]))
    cols = list(dict.fromkeys(c for t in tables for c in t.columns))
    A = np.stack([t.reindex(index=idx, columns=cols).to_numpy(dtype=float) for t in tables])
    with np.errstate(invalid='ignore'):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            M = np.nanmean(A, axis=0)
    out = pd.DataFrame(M, index=pd.Index(idx, name=tables[0].index.name), columns=pd.Index(cols,
                                                                                         name=tables[0].columns.name))
    return out


# ---------------------------------------------------------------------------
# the control: deals of glomerulus labels, and a statistic's place among them

def deal_perms(n: int, n_deals: int = N_DEALS, tag: Sequence[int] = (0,), seed: int = DEAL_SEED) -> np.ndarray:
    """n_deals permutations of range(n), from default_rng([seed, *tag])."""
    rng = np.random.default_rng([seed, *[int(x) for x in tag]])
    return np.array([rng.permutation(n) for _ in range(n_deals)], dtype=int)


def place(stat: float, deals: np.ndarray, q: float = PREDICT_Q, two_sided: bool = True) -> dict:
    """Where a statistic stands among its deals: passes when |stat| is above the q-quantile of the deals' |stat|
    (`two_sided`) or stat above their q-quantile; the share of deals at least as extreme; the deals' quantile."""
    d = np.asarray(deals, dtype=float)
    d = d[np.isfinite(d)]
    if not np.isfinite(stat) or len(d) == 0:
        return dict(stat=float(stat), threshold=np.nan, passes=False, share_as_extreme=np.nan, n_deals=int(len(d)))
    if two_sided:
        thr = float(np.quantile(np.abs(d), q))
        ext = float(np.mean(np.abs(d) >= abs(stat)))
        ok = abs(stat) > thr
    else:
        thr = float(np.quantile(d, q))
        ext = float(np.mean(d >= stat))
        ok = stat > thr
    return dict(stat=float(stat), threshold=thr, passes=bool(ok), share_as_extreme=ext, n_deals=int(len(d)))


def spearman_deals(q: np.ndarray, y: np.ndarray, perms: np.ndarray) -> Tuple[float, np.ndarray]:
    """Spearman ρ of q and y, and of q dealt by each permutation (q[perm]) and y."""
    rq, ry = stats.rankdata(q), stats.rankdata(y)
    rho = float(np.corrcoef(rq, ry)[0, 1])
    R = rq[perms]
    Rc = R - R.mean(axis=1, keepdims=True)
    yc = ry - ry.mean()
    d = (Rc @ yc) / np.sqrt((Rc ** 2).sum(axis=1) * (yc ** 2).sum())
    return rho, d


def both_halves(rows: Sequence[Mapping], n: int, **extra) -> dict:
    """The row 'both' of a test read on each half: predicts when every half passes with one sign; with the deals' own
    rate of doing so (`deals_rate_both`: the share of deals whose dealt statistic passes every half's threshold with
    one sign; the halves share their deals, so this is the rule's false-pass rate under the deals, halves correlated
    as they are)."""
    ok = all(r['passes'] for r in rows) and len({np.sign(r['stat']) for r in rows}) == 1
    rate = np.nan
    if all(isinstance(r.get('deals'), np.ndarray) and np.isfinite(r.get('threshold', np.nan)) for r in rows):
        D = np.array([r['deals'] for r in rows], dtype=float)
        thr = np.array([r['threshold'] for r in rows], dtype=float)
        k = (np.abs(D) > thr[:, None]).all(axis=0) & (np.sign(D) == np.sign(D[:1])).all(axis=0)
        rate = float(k.mean())
    return dict(half='both', n=n, **extra, stat=float(np.mean([r['stat'] for r in rows])), passes=bool(ok),
                predicts=bool(ok), deals_rate_both=rate)


def gain_test(q: pd.Series, gains: Mapping[str, pd.Series], perms: Optional[np.ndarray] = None,
              n_deals: int = N_DEALS, tag: Sequence[int] = (0,)) -> List[dict]:
    """A quantity by glomerulus against a measured quantity by glomerulus, on each half: Spearman ρ over the glomeruli
    with finite values in the quantity and in every half, against the same `perms` of the quantity's labels on every
    half. Returns one row per half with its place (`place`, two-sided) and a row 'both' with predicts (both halves
    pass, one sign)."""
    gl = [g for g in q.index if np.isfinite(q.get(g, np.nan))
          and all(np.isfinite(gains[h].get(g, np.nan)) for h in gains)]
    if perms is None or perms.shape[1] != len(gl):
        perms = deal_perms(len(gl), n_deals, tag)
    rows = []
    x = q.reindex(gl).to_numpy(dtype=float)
    for h, s in gains.items():
        rho, d = spearman_deals(x, s.reindex(gl).to_numpy(dtype=float), perms)
        rows.append(dict(half=h, n=len(gl), **place(rho, d), deals=d))
    rows.append(both_halves(rows, len(gl)))
    return rows


def lateral_drive(M: np.ndarray, x: np.ndarray, targets: np.ndarray) -> np.ndarray:
    """L[g, o] = sum over sources s != g of M[s, g] x[s, o], for target indices `targets` into M's glomeruli."""
    W = M[:, targets].copy()
    W[targets, np.arange(len(targets))] = 0.0
    return W.T @ x


def _row_r(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Pearson r row by row over the jointly finite entries (NaN with fewer than 3 or no variance)."""
    ok = np.isfinite(A) & np.isfinite(B)
    n = ok.sum(axis=1)
    A0, B0 = np.where(ok, A, 0.0), np.where(ok, B, 0.0)
    with np.errstate(invalid='ignore', divide='ignore'):
        ma, mb = A0.sum(axis=1) / n, B0.sum(axis=1) / n
        da, db = np.where(ok, A - ma[:, None], 0.0), np.where(ok, B - mb[:, None], 0.0)
        r = (da * db).sum(axis=1) / np.sqrt((da * da).sum(axis=1) * (db * db).sum(axis=1))
    return np.where(n >= 3, r, np.nan)


def lateral_stat(M: np.ndarray, x: np.ndarray, e: np.ndarray, targets: np.ndarray) -> float:
    """The mean over target glomeruli of Pearson r over odors between the wiring's lateral drive (`lateral_drive`) and
    the residual e (targets x odors); targets whose r is undefined are left out."""
    L = lateral_drive(M, x, targets)
    r = _row_r(L, e)
    return float(np.nanmean(r)) if np.isfinite(r).any() else np.nan


def lateral_test(M: pd.DataFrame, x: pd.DataFrame, resid: Mapping[str, pd.DataFrame], targets: Sequence[str],
                 perms: Optional[np.ndarray] = None, n_deals: int = N_DEALS, tag: Sequence[int] = (0,)) -> List[dict]:
    """The lateral matrix (sources x targets over one glomerulus set S) against the residuals (targets x odors, one
    table per half): `lateral_stat`, against the matrix with its glomerulus labels dealt (the same permutation of S on
    rows and columns, the diagonal left out), the same deals on every half. One row per half and a row 'both'."""
    S = [g for g in finite_glomeruli(M) if g in x.index]
    A = M.reindex(index=S, columns=S).to_numpy(dtype=float)
    A = np.nan_to_num(A, nan=0.0)
    X = x.reindex(S).to_numpy(dtype=float)
    T = [g for g in targets if g in S]
    ti = np.array([S.index(g) for g in T], dtype=int)
    if perms is None or perms.shape[1] != len(S):
        perms = deal_perms(len(S), n_deals, tag)
    rows = []
    for h, e in resid.items():
        E = e.reindex(index=T).to_numpy(dtype=float)
        E = E[:, [list(e.columns).index(o) for o in x.columns]] if list(e.columns) != list(x.columns) else E
        s0 = lateral_stat(A, X, E, ti)
        d = np.array([lateral_stat(A[np.ix_(p, p)], X, E, ti) for p in perms])
        rows.append(dict(half=h, n=len(T), n_sources=len(S), **place(s0, d), deals=d))
    rows.append(both_halves(rows, len(T), n_sources=len(S)))
    return rows


def pool_stat(x: pd.DataFrame, e: pd.DataFrame, targets: Sequence[str]) -> float:
    """The model's one shared pool, beside: the mean over targets of Pearson r over odors between the residual and the
    summed terminal response of the other glomeruli (equal weights)."""
    S = list(x.index)
    T = [g for g in targets if g in S]
    A = np.ones((len(S), len(S)))
    return lateral_stat(A, x.to_numpy(dtype=float), e.reindex(index=T, columns=list(x.columns)).to_numpy(dtype=float),
                        np.array([S.index(g) for g in T], dtype=int))


def pair_set_test(Q: pd.DataFrame, pairs: Sequence[Tuple[str, str]], perms: Optional[np.ndarray] = None,
                  n_deals: int = N_DEALS, tag: Sequence[int] = (0,)) -> dict:
    """A named set of ordered pairs on one matrix (glomeruli x the same glomeruli): the mean of its entries against the
    same mean with the glomerulus labels dealt (one-sided: richer than other pairs), and, for each pair, its percentile
    among all ordered pairs of distinct glomeruli (ties at their mean rank, so a zero among many zeros is not at the
    top), with the share of those pairs that are not zero."""
    G = finite_glomeruli(Q)
    A = Q.reindex(index=G, columns=G).to_numpy(dtype=float)
    A = np.nan_to_num(A, nan=0.0)
    idx = [(G.index(s), G.index(t)) for s, t in pairs if s in G and t in G]
    if not idx:
        return dict(n_pairs=0, stat=np.nan, passes=False)
    si, ti = np.array([i for i, _ in idx]), np.array([j for _, j in idx])
    stat = float(A[si, ti].mean())
    if perms is None or perms.shape[1] != len(G):
        perms = deal_perms(len(G), n_deals, tag)
    d = A[perms[:, si], perms[:, ti]].mean(axis=1)
    off = A[~np.eye(len(G), dtype=bool)]
    pct = [float(stats.percentileofscore(off, A[i, j], kind='mean')) for i, j in idx]
    return dict(n_pairs=len(idx), **place(stat, d, two_sided=False), pair_percentiles=pct,
                share_pairs_nonzero=float(np.mean(off > 0)), deals=d)


def finite_glomeruli(Q: pd.DataFrame) -> List[str]:
    """The glomeruli of a square matrix whose row holds a finite entry (a glomerulus a lobe does not hold whole is
    NaN throughout)."""
    A = Q.reindex(columns=list(Q.index)).to_numpy(dtype=float)
    return [g for g, ok in zip(Q.index, np.isfinite(A).any(axis=1)) if ok]


def over_expected(Q: pd.DataFrame) -> pd.DataFrame:
    """A matrix over what its margins expect (entry x total / (row sum x column sum), the diagonal left out first, so
    the ratios are relative: even margins give every pair the same value)."""
    A = Q.to_numpy(dtype=float).copy()
    A = np.nan_to_num(A, nan=0.0)
    np.fill_diagonal(A, 0.0)
    r, c, tot = A.sum(axis=1), A.sum(axis=0), A.sum()
    with np.errstate(invalid='ignore', divide='ignore'):
        E = np.outer(r, c) / tot
        R = np.where(E > 0, A / E, 0.0)
    np.fill_diagonal(R, 0.0)
    return pd.DataFrame(R, index=Q.index, columns=Q.columns)


# ---------------------------------------------------------------------------
# the recordings (E135's readers and halves)

def e135_dir() -> Path:
    return H.shared_dir() / 'results' / E135


def e135_files() -> Dict[str, Path]:
    E = _E135()
    return {'step0_measured_step.csv': e135_dir() / 'step0_measured_step.csv', 'E135_lock.json': E.LOCK_COPY}


def e135_lock() -> dict:
    return json.loads(_E135().LOCK_COPY.read_text())


def e135_gains(path: Optional[Path] = None, reading: str = GAIN_READING) -> pd.DataFrame:
    """E135's saved measured step in one reading: rows (flies, glomerulus) with gain, total_coef, follows."""
    p = e135_files()['step0_measured_step.csv'] if path is None else Path(path)
    t = pd.read_csv(p)
    return t[t.units == reading].reset_index(drop=True)


def recordings(reading: str = GAIN_READING, cache: Optional[dict] = None) -> dict:
    """E135's `read_units` in one reading, with the lock's halves and folds, and the PN flies' indices per half."""
    E = _E135()
    glom = E.shared_glomeruli()
    R = E.read_units(reading, glom, E.MEGAMAT_ODORS, cache)
    lock = e135_lock()
    hv = lock['halves']
    a, b = E.halves(R['pn_flies'], E.SEED)
    if (a, b) != (hv['half_a'], hv['half_b']):
        raise RuntimeError(f"E135's halves {a}, {b} differ from its lock's {hv}")
    R['glomeruli'] = glom
    R['odors'] = list(E.MEGAMAT_ODORS)
    R['halves'] = {h: [R['pn_flies'].index(f) for f in hv[h]] for h in HALVES}
    R['folds'] = [list(f) for f in lock['folds']]
    return R


def e135_identity(R: Mapping, saved: pd.DataFrame, tol: float = 1e-9) -> dict:
    """E135's measured step recomputed from the recordings by its own functions (all flies and both halves) against its
    saved table: the largest differences of slope, gain and total_coef."""
    E = _E135()
    glom, odors = R['glomeruli'], R['odors']
    total = E._total(R['orn_all'])
    out = {}
    for name, idx in (('all', list(range(R['pn'].shape[0]))), *R['halves'].items()):
        st = E.measured_step(R['orn'], R['pn'][idx], glom, odors, total)
        sv = saved[saved.flies == name].set_index('glomerulus').reindex(glom)
        d = {k: float(np.nanmax(np.abs(st[k].to_numpy(dtype=float) - sv[k].to_numpy(dtype=float))))
             for k in ('slope', 'gain', 'total_coef')}
        out[name] = d
    out['passes'] = bool(all(v <= tol for d in out.values() if isinstance(d, dict) for v in d.values()))
    out['tol'] = tol
    return out


def cv_residuals(orn: np.ndarray, pn: np.ndarray, glomeruli: Sequence[str], odors: Sequence[str],
                 folds: Sequence[Sequence[str]]) -> pd.DataFrame:
    """Each odor's residual of the dendrites from their terminals (glomeruli x odors, fly means), about the slope
    through the origin fitted on the other folds' odors (E135's `measured_step` and `residuals`)."""
    E = _E135()
    odors = list(odors)
    out = pd.DataFrame(np.nan, index=pd.Index(list(glomeruli), name='glomerulus'), columns=odors)
    for f in folds:
        v = [odors.index(o) for o in f]
        t = [i for i in range(len(odors)) if i not in v]
        st = E.measured_step(orn[:, :, t], pn[:, :, t], glomeruli, [odors[i] for i in t])
        res = E.residuals(orn[:, :, v], pn[:, :, v], st, glomeruli, [odors[i] for i in v])
        out.loc[:, [odors[i] for i in v]] = res.to_numpy()
    return out


def source_responses(R: Mapping) -> pd.DataFrame:
    """The terminal responses (fly means, the reading's ORN units) of the model input's glomeruli the ORN recordings
    have (E135's partner pool), glomeruli x odors."""
    E = _E135()
    return pd.DataFrame(E._nanmean(R['orn_all']), index=pd.Index(R['partners'], name='glomerulus'),
                        columns=R['odors'])


# ---------------------------------------------------------------------------
# the lock

def model_glomeruli() -> Dict[str, List[str]]:
    """The model's glomeruli: the 28 recorded (E135's lock), the 36 with input (`H.apl16_orn_deltas`) and the 54 of the
    wiring (E97's a1_model.csv, the real wiring's claw counts)."""
    rec = list(e135_lock()['glomeruli'])
    inp = [str(g) for g in H.apl16_orn_deltas().index]
    w = pd.read_csv(H.shared_dir() / 'results' / E97 / 'a1_model.csv').glomerulus.astype(str).tolist()
    return {'recorded28': rec, 'input36': inp, 'wiring54': sorted(w)}


def stop_rule(matched_recorded: Mapping[str, int], minimum: int = STOP_MIN_MATCHED) -> dict:
    """The step 0 stop rule: (z) when no dataset matches `minimum` of the 28 recorded glomeruli; a dataset matching
    fewer is dropped from steps 1 and 2."""
    keep = sorted(d for d, n in matched_recorded.items() if n >= minimum)
    return dict(stop=not keep, letter='z' if not keep else None, datasets_kept=keep,
                datasets_dropped=sorted(set(matched_recorded) - set(keep)), matched=dict(matched_recorded),
                minimum=minimum)


def letter_so_far(stop: bool, primary: Sequence[Mapping]) -> dict:
    """The entry's outcome so far, from the primary tests of step 1 (each with 'predicts_class'): (z) on the stop
    rule; (d) when no class predicts a measured quantity beyond its deals; otherwise a class predicts and the letter
    waits on step 3 (c, b or a)."""
    if stop:
        return dict(letter='z', why='the stop rule: no dataset matches 20 of the 28 recorded glomeruli')
    hits = [p['test'] for p in primary if p.get('predicts_class')]
    if not hits:
        return dict(letter='d', why='no class predicts a measured quantity beyond its deals in both datasets on both '
                                   'halves (step 3 has no rung to build)')
    return dict(letter='c, b or a (step 3)', predicts=hits,
                why='a class predicts a measured quantity; whether its rung is kept waits on E207\'s ladder (step 3)')


def lock_contents() -> dict:
    """The definitions, fixed before any connectome table is read against a recording."""
    E = _E135()
    lk = e135_lock()
    gl = model_glomeruli()
    ds = {}
    for d in DATASETS:
        rec = check_files(d)
        ds[d] = dict(folder=f'data/al_connectome_neuprint/{DATASETS[d]}', dataset=rec['dataset'], uuid=rec['uuid'],
                     last_mod=rec['last_mod'], fetched=rec['fetched'], fetch_host=rec['fetch_host'],
                     fetch_commit=rec['fetch_commit'], manifest_sha256=rec['manifest_sha256'], files=rec['files'],
                     lobes=[f'AL({s})' for s in LOBES[d]], class_rules=class_rules(d), renames=renames(d))
    tests1 = [dict(id=f'T1_{q}', quantity=q, against=f"E135's measured gain by glomerulus ({GAIN_READING})",
                   statistic='Spearman ρ over the matched recorded glomeruli', role='primary' if q == GAIN_PRIMARY
                   else 'beside') for q in GAIN_QUANTITIES]
    tests1 += [dict(id=f'T1b_{q}_{r}', quantity=q, against=f"E135's measured gain ({r})", statistic='Spearman ρ',
                    role='beside') for q in (GAIN_PRIMARY,) for r in READINGS_BESIDE]
    tests1 += [dict(id=f'T2_lateral_{p}', quantity=f'the lateral matrix over all LNs, {p}synaptic path',
                    against="E135's residual of the dendrites from their terminals, each odor left out of the slope",
                    statistic='the mean over targets of Pearson r over the 17 odors between the lateral drive and the '
                              'residual', role='primary') for p in PATHS]
    tests1 += [dict(id=f'T2b_lateral_{p}_{r}', quantity=f'the lateral matrix, {p}', against=f'the residual ({r})',
                    statistic='as T2', role='beside') for p in PATHS for r in READINGS_BESIDE]
    tests1 += [dict(id=f'T3_lateral_{p}_<LN type>', quantity=f'the lateral matrix of one LN type, {p}',
                    against='the residual', statistic='as T2', role='beside (many tests: the passes are counted '
                    'against the number the deals alone would give)') for p in PATHS]
    tests1 += [dict(id=f'T4_{q}', quantity=q, against="E135's coefficient on the odor's summed terminal response "
                    "(total_coef, a measured stand-in for sensitivity to the lobe's lateral input; not the entry's "
                    'test)', statistic='Spearman ρ', role='beside') for q in SENS_QUANTITIES]
    return dict(
        experiment=EXPERIMENT, status='final', written=_now(), host=_host(), script=SCRIPT,
        canonical_name=CANONICAL_NAME,
        entry='experiment_priorities.md item E209 (proposed by viki 2026-12-31 11:07, planned by a Fable subagent, '
              'claude-fable-5-2, spawned from viki 2026-12-31 10:42; steps 0 to 2 claimed by viki 11:33)',
        commits=H.code_commits(),
        datasets=ds,
        excluded_columns=dict(columns=list(EXCLUDED_COLUMNS), why='FlyWire names and matches (CLAUDE.md, "Connectome '
                              'data"): dropped on reading'),
        hemispheres=dict(hemibrain='AL(R) only: its only whole lobe (its AL(L) is partial); pairs in the ROI AL(R)',
                         malecns='AL(R) and AL(L) each; every quantity, matrix and reach per side, then the mean over '
                                 'the sides that have it (entry by entry); each side reported beside',
                         neuron_in_lobe=f'synapses (pre + post) in the lobe >= {MIN_LOBE_SYN}',
                         connection=f'synapses (PSDs, the fetch\'s weight) in the lobe >= {MIN_PAIR_SYN}, both ends in '
                                    'the lobe'),
        names=dict(rule="a neuron's glomerulus is its type name's in the model's names; the dataset's ROIs AL-<g>(<side>) "
                        "likewise; one lookup, no chaining",
                   e97='E97_glomerulus_claw_shares.BRAIN_RENAMES (hemibrain VC3l, VC3m -> VC3; male CNS VC5 -> VC3, '
                       "VM6 -> VC5, after data/Male-CNS_Tom's README)",
                   extra=EXTRA_RENAMES, model=gl),
        matched=dict(rule='a glomerulus is matched in a lobe with at least one ORN and one uniglomerular PN among the '
                          "lobe's members; in the male CNS, matched on at least one side",
                     held_whole=f"the lobe has the glomerulus's ROI, at least one ORN and one uPN, and at least "
                                f"{COMPLETE_SHARE} of the median ORN count of the three lobes (hemibrain AL(R), male "
                                'CNS AL(R) and AL(L)) for that glomerulus',
                     tests='every quantity of a glomerulus a lobe does not hold whole is NaN in that lobe (its row and '
                           "column of every matrix too), so it is in no test of that lobe and the male CNS's combined "
                           'values average the sides that hold it whole; the stop rule counts matched glomeruli; the '
                           'reach runs over all matched glomeruli of the lobe'),
        quantities=dict(
            orn_pn='n_orn and n_upn (members of the glomerulus), orn_pn_syn (its ORNs onto its uPNs), orn_pn_per_pn '
                   '(the primary: own ORN input per PN), orn_pn_per_orn, orn_pn_per_pair (per ORN x uPN pair)',
            ln_orn_ln_pn='ln_orn_per_orn, ln_pn_per_pn: every LN\'s synapses onto the glomerulus\'s ORNs / uPNs, per '
                         'ORN / uPN',
            orn_ln_pn_ln='orn_ln_per_orn, pn_ln_per_pn: the other way, per ORN / uPN',
            orn_orn='source x target: ORN(s) -> ORN(t) synapses per ORN pair (n_orn(s) x n_orn(t))',
            pn_pn='source x target: uPN(s) -> uPN(t) synapses per uPN pair (saved, not tested)',
            ln_ln='LN -> LN synapses by type pair (saved, not tested)'),
        lateral_matrix=dict(
            definition="source x target: over the LNs, the share of an LN's input in the lobe (its postsynaptic count "
                       "there) that comes from the source's ORNs and uPNs, times its synapses onto the target's ORNs "
                       "per ORN ('pre', the presynaptic path) or onto its uPNs per uPN ('post', the postsynaptic "
                       'path), summed over the LNs; once over all LNs and once per LN type (the type field)',
            diagonal='left out of every test (the own slope holds a glomerulus\'s own input)'),
        reach=dict(definition=f'the fewest glomeruli holding {REACH_SHARE} of an LN\'s synapses with ORNs and uPNs (both '
                              "directions, by the partner's glomerulus) over the lobe's matched glomeruli",
                   broad=f'reach >= {BROAD_SHARE} x the lobe\'s matched glomeruli',
                   reading="the model's one shared pool is what the wiring has when broad LNs make at least half of the "
                           "LNs' output onto ORNs and uPNs, in each lobe; beside: the proportional reference (the "
                           'reach of a neuron whose synapses follow the glomeruli\'s totals) and the per-type medians',
                   control='reach does not depend on glomerulus labels, so no deal is drawn for it; the lateral '
                           'matrix\'s deals (T2) test its specificity'),
        recordings=dict(
            e135_files={k: dict(path=str(v), sha256=_sha(v)) for k, v in e135_files().items()},
            reader="E135's read_units (E134's lock, the population files' sha256 checked there); every number is at "
                   '10^-3 (megamat)',
            reading_of_record=GAIN_READING, readings_beside=list(READINGS_BESIDE),
            glomeruli=gl['recorded28'], odors=list(E.MEGAMAT_ODORS), halves=lk['halves'], folds=lk['folds'],
            gains="E135's saved step0_measured_step.csv, flies half_a and half_b, recomputed by E135's own functions "
                  'as an identity (to 1e-9) before any test',
            residual="per half, for each of E135's lock folds: the slope through the origin (dendrites on own "
                     'terminals, fly means; all 9 ORN flies, the half\'s PN flies) on the other folds\' odors, and the '
                     'residual of the fold\'s odors about it (E135\'s measured_step and residuals)',
            sources="the terminal responses (fly means, all 9 ORN flies, the reading's ORN units) of the 36 input "
                    'glomeruli, those matched in the dataset'),
        control=dict(deals=N_DEALS, seed=f'np.random.default_rng([{DEAL_SEED}, *tag]), one permutation per deal; the '
                     'dataset index is the order of DATASETS (hemibrain 0, malecns 1); tags: T1 and T1b (dataset, 1, '
                     'the quantity\'s index in GAIN_QUANTITIES), T2 and T2b (dataset, 2, the path\'s index in PATHS), '
                     'T3 (dataset, 3, path index), T4 (dataset, 4, the quantity\'s index in SENS_QUANTITIES), step 2 '
                     '(dataset, 5, the variant\'s index: combined, then each side, then combined_min1); the same deals '
                     'on both halves of a test and on every side variant',
                     step1='the quantity\'s glomerulus labels dealt over the matched recorded glomeruli (T1, T4); the '
                           'lateral matrix\'s labels dealt over its sources, one permutation on rows and columns (T2, '
                           'T3)',
                     step2='the glomerulus labels dealt over the lobe\'s matched glomeruli, one permutation on rows and '
                           'columns'),
        predicts=dict(step1=f'in a dataset: |statistic| above the {PREDICT_Q} quantile of the deals\' |statistic| on '
                            'both halves of the PN flies, with one sign; a class predicts when it does so in both '
                            'datasets with one sign (a pass in one dataset only is a lead)',
                      step2=f'a named set is richer than other pairs in a dataset when its mean is above the '
                            f'{PREDICT_Q} quantile of its deals (one-sided); found when so in both datasets; each '
                            "pair's percentile among all ordered pairs beside; the matrix over what its margins expect "
                            'beside'),
        tests_step1=tests1,
        tests_step2=dict(sets=[dict(x, pairs=x['pairs'] if not x['id'].startswith(('Z2', 'Z3')) else
                                    f"every other matched glomerulus -> {x['id'].split('_')[-1]}")
                               for x in named_sets(sorted(set(gl['wiring54'])))],
                         readings=dict(primary='the first matrix of a set, raw, the male CNS\'s sides combined',
                                       beside='the other matrix; the matrix over its margins (`over_expected`); each '
                                              'side of the male CNS; every synapse counted (MIN_PAIR_SYN 1, '
                                              'combined_min1)'),
                         note='the pairs of Z2 and Z3 run over the lobe\'s matched glomeruli; the papers\' own text '
                              '(data/papers/text/) names V -> VA2 (CO2, ab1C -> ab1B), DM1 (ab1A) and DL5 (ab4A) '
                              'receiving lateral input from many classes, and DL1 -> DM1, DM4 (pre- and postsynaptic, '
                              'HB4-93 LNs) and DL5 -> DM3 and to some extent DM2 (presynaptic, NP3056 LNs)'),
        not_readable=list(NOT_READABLE),
        stop_rule=dict(rule=f'(z) when no dataset matches {STOP_MIN_MATCHED} of the {N_RECORDED} recorded glomeruli; a '
                            'dataset matching fewer is dropped from steps 1 and 2'),
        letter=dict(rule="the first of (z), (d), (c), (b), (a) that applies, from step 1's primary tests (T1 "
                         f"{GAIN_PRIMARY}, T2 pre, T2 post); (e) beside from step 2's named sets; (c), (b) and (a) wait "
                         'on step 3 (E207\'s ladder)'),
        parameters=dict(MIN_PAIR_SYN=MIN_PAIR_SYN, MIN_LOBE_SYN=MIN_LOBE_SYN, REACH_SHARE=REACH_SHARE,
                        BROAD_SHARE=BROAD_SHARE, COMPLETE_SHARE=COMPLETE_SHARE, N_DEALS=N_DEALS, DEAL_SEED=DEAL_SEED,
                        PREDICT_Q=PREDICT_Q, STOP_MIN_MATCHED=STOP_MIN_MATCHED),
    )


def write_lock(path: Path = LOCK_PATH, copy: bool = True) -> dict:
    """Writes the lock (refuses an existing one) and its copy in the results folder (the same bytes)."""
    path = Path(path)
    if path.exists():
        raise RuntimeError(f'{path} exists: the lock is never rewritten')
    lock = lock_contents()
    text = json.dumps(lock, indent=1, ensure_ascii=False, default=str) + '\n'
    path.write_text(text)
    if copy:
        (out_dir() / 'lock.json').write_text(text)
    return lock


def require_lock(path: Path = LOCK_PATH) -> dict:
    """The committed lock, or an error: no connectome table is read against a recording before it."""
    path = Path(path)
    if not path.exists() or not _E135()._committed(path):
        raise RuntimeError(f'{path} is missing or not committed: run --part lock and commit it first')
    lock = json.loads(path.read_text())
    if lock.get('status') != 'final':
        raise RuntimeError('the lock is not final')
    return lock


# ---------------------------------------------------------------------------
# step 0: the inventory (the connectome only)

def build(dataset: str, root: Optional[Path] = None) -> dict:
    """One dataset read, classified and cut into its lobes: dict(neurons, pairs, rois, classes, info, lobes)."""
    neurons, pairs, rois = load_dataset(dataset, root)
    cl = classify(neurons, dataset)
    info = roi_info(neurons)
    lobes = {s: make_lobe(dataset, s, cl, pairs, info, rois) for s in LOBES[dataset]}
    return dict(neurons=neurons, pairs=pairs, rois=rois, classes=cl, info=info, lobes=lobes)


def part_inventory(built: Optional[Mapping[str, dict]] = None, write: bool = True,
                   model_gl: Optional[Mapping[str, List[str]]] = None, min_matched: int = STOP_MIN_MATCHED) -> dict:
    """Step 0 per dataset and lobe: the glomeruli held whole, ORNs and uPNs per glomerulus, LN counts by type, what the
    'other' neurons are (by the class field, or by status and type in the hemibrain), which names match the model's,
    the class rules' agreement, and the stop rule."""
    t0 = time.time()
    built = {d: build(d) for d in DATASETS} if built is None else built
    gl = model_glomeruli() if model_gl is None else model_gl
    rec, inp, wir = set(gl['recorded28']), set(gl['input36']), set(gl['wiring54'])
    g_rows, n_rows, ln_rows, other_rows, cls_rows, name_rows = [], [], [], [], [], []
    for d, B in built.items():
        cl, info = B['classes'], B['info']
        for s, lobe in B['lobes'].items():
            t = glomerulus_table(lobe)
            for g, r in t.iterrows():
                g_rows.append(dict(dataset=d, lobe=f'AL({s})', glomerulus=g, n_orn=int(r.n_orn), n_upn=int(r.n_upn),
                                   orn_pn_syn=float(r.orn_pn_syn), has_roi=bool(r.has_roi), matched=bool(r.matched),
                                   in_recorded28=g in rec, in_input36=g in inp, in_wiring54=g in wir))
            dom = roi_glomerulus(info, s, d)
            domp = roi_glomerulus(info, s, d, which='post')
            m = lobe.members
            for r in m.itertuples(index=False):
                chk = domp.get(r.bodyId) if r.cls == 'uPN' else dom.get(r.bodyId)
                n_rows.append(dict(dataset=d, lobe=f'AL({s})', bodyId=r.bodyId, type=r.type, cls=r.cls,
                                   subclass=r.subclass, glomerulus_raw=r.glomerulus_raw, glomerulus=r.glomerulus,
                                   class_field=r.class_field, cls_name=r.cls_name, lobe_syn=r.lobe_syn,
                                   roi_glomerulus=chk, roi_agrees=(chk == r.glomerulus) if r.glomerulus else None))
            lc = m[m.cls == 'LN'].groupby('ln_type').size()
            for typ, n in lc.items():
                ln_rows.append(dict(dataset=d, lobe=f'AL({s})', ln_type=typ, n=int(n)))
            o = m[m.cls == 'other']
            if d == 'hemibrain':
                full = B['neurons'].set_index('bodyId')
                o = o.assign(group=np.where(o.type.notna(), 'typed: ' + o.type.fillna(''), 'untyped'),
                             status=o.bodyId.map(full.status).to_numpy(),
                             statusLabel=o.bodyId.map(full.statusLabel).to_numpy())
                for (grp, st, sl), n in o.assign(group=np.where(o.type.notna(), 'typed', 'untyped')).groupby(
                        ['group', 'status', 'statusLabel'], dropna=False).size().items():
                    other_rows.append(dict(dataset=d, lobe=f'AL({s})', by='typed / status / statusLabel',
                                           what=f'{grp} / {st} / {sl}', n=int(n)))
            else:
                for f, n in o.class_field.fillna('<no class>').value_counts().items():
                    other_rows.append(dict(dataset=d, lobe=f'AL({s})', by='class field', what=f, n=int(n)))
        # the whole fetch, beside the lobes' members
        for (c, cn), n in cl.groupby(['cls', 'cls_name']).size().items():
            cls_rows.append(dict(dataset=d, cls=c, cls_name=cn, n=int(n)))
        if d == 'hemibrain':
            full = B['neurons']
            oth = cl[cl.cls == 'other'].merge(full[['bodyId', 'status', 'statusLabel']], on='bodyId')
            for (typed, st, sl), n in oth.assign(typed=oth.type.notna()).groupby(['typed', 'status', 'statusLabel'],
                                                                                 dropna=False).size().items():
                other_rows.append(dict(dataset=d, lobe='whole fetch', by='typed / status / statusLabel',
                                       what=f'{"typed" if typed else "untyped"} / {st} / {sl}', n=int(n)))
            for typ, n in oth[oth.type.notna()].type.value_counts().items():
                other_rows.append(dict(dataset=d, lobe='whole fetch', by='type of a typed other', what=typ, n=int(n)))
        else:
            for f, n in cl[cl.cls == 'other'].class_field.fillna('<no class>').value_counts().items():
                other_rows.append(dict(dataset=d, lobe='whole fetch', by='class field', what=f, n=int(n)))
        names = set(cl.glomerulus_raw.dropna())
        for r in B['rois'].get('al_all', []):
            mm = ROI_RE.match(r)
            if mm and mm.group(1) != 'unspecified':
                names.add(mm.group(1))
        table = renames(d)
        for g in sorted(names):
            mn = model_name(d, g, table)
            name_rows.append(dict(dataset=d, name=g, model_name=mn, renamed=mn != g, in_wiring54=mn in wir,
                                  in_input36=mn in inp, in_recorded28=mn in rec))
    G = pd.DataFrame(g_rows)
    # held whole: ROI, an ORN and a uPN, and >= COMPLETE_SHARE of the median lobe's ORN count
    med = G.groupby('glomerulus').n_orn.median()
    G['median_lobe_n_orn'] = G.glomerulus.map(med)
    G['completeness'] = G.n_orn / G.median_lobe_n_orn.where(G.median_lobe_n_orn > 0)
    G['held_whole'] = G.has_roi & G.matched & (G.completeness >= COMPLETE_SHARE)
    N, LNT = pd.DataFrame(n_rows), pd.DataFrame(ln_rows)
    OT, CT, NM = pd.DataFrame(other_rows), pd.DataFrame(cls_rows), pd.DataFrame(name_rows)
    matched_rec = {}
    per_lobe = {}
    for d in built:
        sub = G[(G.dataset == d) & G.in_recorded28]
        m_any = sorted(set(sub[sub.matched].glomerulus))
        matched_rec[d] = len(m_any)
        per_lobe[d] = {lb: dict(matched_recorded=int(x[x.matched].shape[0]),
                                held_whole_recorded=int(x[x.held_whole].shape[0]),
                                matched_all=int(G[(G.dataset == d) & (G.lobe == lb) & G.matched].shape[0]),
                                held_whole_all=int(G[(G.dataset == d) & (G.lobe == lb) & G.held_whole].shape[0]),
                                matched_wiring54=int(G[(G.dataset == d) & (G.lobe == lb) & G.matched
                                                       & G.in_wiring54].shape[0]),
                                not_matched_recorded=sorted(set(gl['recorded28']) - set(x[x.matched].glomerulus)),
                                not_whole_recorded=sorted(set(gl['recorded28']) - set(x[x.held_whole].glomerulus)))
                       for lb, x in sub.groupby('lobe')}
    stop = stop_rule(matched_rec, min_matched)
    agree = {}
    for d in built:
        sub = N[N.dataset == d]
        a = sub[sub.roi_agrees.notna()]
        agree[d] = dict(roi_agreement={c: float(a[a.cls == c].roi_agrees.astype(bool).mean())
                                       for c in ('ORN', 'uPN') if (a.cls == c).any()},
                        class_name_agreement=float((CT[CT.dataset == d].pipe(lambda x: x[x.cls == x.cls_name]).n.sum())
                                                   / CT[CT.dataset == d].n.sum()))
    summ = dict(experiment=EXPERIMENT, part='inventory', host=_host(), time=_now(), seconds=None,
                neurons={d: int(len(B['neurons'])) for d, B in built.items()},
                classes_whole_fetch={d: B['classes'].cls.value_counts().to_dict() for d, B in built.items()},
                members_by_lobe={d: {f'AL({s})': lb.members.cls.value_counts().to_dict() for s, lb in
                                     B['lobes'].items()} for d, B in built.items()},
                connections_by_lobe={d: {f'AL({s})': int(len(lb.pairs)) for s, lb in B['lobes'].items()}
                                     for d, B in built.items()},
                per_lobe=per_lobe, matched_recorded=matched_rec, stop_rule=stop, agreement=agree,
                renamed={d: NM[(NM.dataset == d) & NM.renamed][['name', 'model_name']].to_dict('records')
                         for d in built},
                wiring54_not_matched={d: sorted(set(gl['wiring54']) - set(G[(G.dataset == d) & G.matched].glomerulus))
                                      for d in built})
    summ['seconds'] = round(time.time() - t0, 1)
    if write:
        o = out_dir()
        G.to_csv(o / 'inventory_glomeruli.csv', index=False)
        N.to_csv(o / 'inventory_neurons.csv', index=False)
        LNT.to_csv(o / 'inventory_lns.csv', index=False)
        OT.to_csv(o / 'inventory_other.csv', index=False)
        CT.to_csv(o / 'inventory_classes.csv', index=False)
        NM.to_csv(o / 'inventory_names.csv', index=False)
        _write_json(o / 'inventory_summary.json', summ)
    return dict(summary=summ, glomeruli=G)


# ---------------------------------------------------------------------------
# step 1: each class's quantities against the measured ones

def whole_sets(G: pd.DataFrame) -> Dict[str, Dict[str, set]]:
    """{dataset: {side: the glomeruli its lobe holds whole}} from the inventory's glomerulus table."""
    out: Dict[str, Dict[str, set]] = {}
    for (d, lb), x in G[G.held_whole.astype(bool)].groupby(['dataset', 'lobe']):
        out.setdefault(d, {})[ROI_SIDE.match(lb).group(1)] = set(x.glomerulus)
    return out


ROI_SIDE = re.compile(r'^AL\((L|R)\)$')


def _mask(M: pd.DataFrame, keep: set) -> pd.DataFrame:
    """A matrix with the rows and columns of glomeruli outside `keep` set to NaN."""
    M = M.copy()
    out = [g for g in M.index if g not in keep]
    M.loc[out, :] = np.nan
    M.loc[:, [g for g in M.columns if g not in keep]] = np.nan
    return M


def dataset_tables(B: Mapping, glomeruli: Optional[Sequence[str]] = None,
                   whole: Optional[Mapping[str, set]] = None, lobes: Optional[Mapping[str, Lobe]] = None) -> dict:
    """Per lobe and combined over the sides: the glomerulus table, the ORN-ORN and PN-PN matrices, the lateral matrices
    (all LNs and per LN type) and the reach, on the dataset's matched glomeruli (union over its lobes) unless given.
    With `whole` ({side: the glomeruli that lobe holds whole}), every quantity of a glomerulus a lobe does not hold
    whole is NaN in that lobe (its row and column of each matrix), so the combined values average the sides that hold
    it whole; the reach is over all matched glomeruli of the lobe."""
    lobes = B['lobes'] if lobes is None else lobes
    if glomeruli is None:
        glomeruli = sorted(set().union(*[set(matched_glomeruli(lb)) for lb in lobes.values()]))
    g = list(glomeruli)
    per = {}
    for s, lb in lobes.items():
        keep = set(g) if whole is None else set(whole.get(s, set()))
        t = glomerulus_table(lb).reindex(g)
        num_cols = [c for c in t.columns if c not in ('has_roi', 'matched')]
        t.loc[[x for x in g if x not in keep], num_cols] = np.nan
        t['held_whole'] = [x in keep for x in g]
        lat = {p: _mask(M, keep) for p, M in lateral_matrices(lb, g).items()}
        types = sorted(lb.members[lb.members.cls == 'LN'].ln_type.dropna().unique())
        by_type = {}
        for typ in types:
            ids = lb.members[(lb.members.cls == 'LN') & (lb.members.ln_type == typ)].bodyId.tolist()
            by_type[typ] = {p: _mask(M, keep) for p, M in lateral_matrices(lb, g, ids).items()}
        reach = ln_reach(lb, [x for x in g if x in set(matched_glomeruli(lb))])
        per[s] = dict(table=t, orn_orn=_mask(pair_matrix(lb, 'ORN', 'ORN', g), keep),
                      pn_pn=_mask(pair_matrix(lb, 'uPN', 'uPN', g), keep), lateral=lat, by_type=by_type, reach=reach)
    num = lambda t: t.select_dtypes(include=[np.number]).astype(float)
    comb = dict(table=combine_sides([num(per[s]['table']) for s in per]),
                orn_orn=combine_sides([per[s]['orn_orn'] for s in per]),
                pn_pn=combine_sides([per[s]['pn_pn'] for s in per]),
                lateral={p: combine_sides([per[s]['lateral'][p] for s in per]) for p in PATHS})
    types = sorted(set().union(*[set(per[s]['by_type']) for s in per]))
    comb['by_type'] = {typ: {p: combine_sides([per[s]['by_type'][typ][p] for s in per if typ in per[s]['by_type']])
                             for p in PATHS} for typ in types}
    return dict(glomeruli=g, per_side=per, combined=comb)


def _gains_by_half(saved: pd.DataFrame, column: str = 'gain') -> Dict[str, pd.Series]:
    return {h: saved[saved.flies == h].set_index('glomerulus')[column].astype(float) for h in HALVES}


def part_classes(built: Optional[Mapping[str, dict]] = None, recs: Optional[Mapping[str, dict]] = None,
                 n_deals: int = N_DEALS, write: bool = True, inventory: Optional[Mapping] = None,
                 lock_check: bool = True, saved: Optional[Mapping[str, pd.DataFrame]] = None) -> dict:
    """Step 1: each class's quantities by glomerulus, the matrices and the reach (saved), and the tests against the
    measured ones (E135's gains and residuals, on both halves of the PN flies, against their deals)."""
    t0 = time.time()
    if lock_check:
        require_lock()
    built = {d: build(d) for d in DATASETS} if built is None else built
    invd = part_inventory(built, write=False) if inventory is None else inventory
    inv, whole = invd['summary'], whole_sets(invd['glomeruli'])
    keep = inv['stop_rule']['datasets_kept']
    readings = (GAIN_READING, *READINGS_BESIDE)
    cache: dict = {}
    if recs is None:
        recs = {r: recordings(r, cache) for r in readings}
    saved = {r: e135_gains(reading=r) for r in readings} if saved is None else saved
    ident = {r: e135_identity(recs[r], saved[r]) for r in readings}
    if not all(v['passes'] for v in ident.values()):
        raise RuntimeError(f'E135 identity failed: {ident}')
    R0 = recs[GAIN_READING]
    recorded = list(R0['glomeruli'])
    resid = {}
    for r in readings:
        R = recs[r]
        resid[r] = {h: cv_residuals(R['orn'], R['pn'][idx], R['glomeruli'], R['odors'], R['folds'])
                    for h, idx in R['halves'].items()}
    xs = {r: source_responses(recs[r]) for r in readings}
    rows, deals_store, tables = [], {}, {}
    for di, d in enumerate(DATASETS):
        if d not in keep:
            continue
        T = dataset_tables(built[d], whole=whole.get(d, {}))
        tables[d] = T
        variants = [('combined', T['combined'])] + ([(f'AL({s})', dict(table=v['table'], lateral=v['lateral'],
                                                                         by_type=v['by_type']))
                                                     for s, v in T['per_side'].items()] if len(T['per_side']) > 1
                                                    else [])
        for vname, V in variants:
            tab = V['table']
            matched_rec = [g for g in recorded if g in tab.index and np.isfinite(tab.loc[g, 'n_orn'])
                           and tab.loc[g, 'n_orn'] > 0 and tab.loc[g, 'n_upn'] > 0]
            # T1: ORN->PN quantities against the measured gains
            for qi, q in enumerate(GAIN_QUANTITIES):
                for r in ((GAIN_READING,) + (READINGS_BESIDE if q == GAIN_PRIMARY else ())):
                    tid = f'T1_{q}' if r == GAIN_READING else f'T1b_{q}_{r}'
                    res = gain_test(tab[q].reindex(matched_rec), _gains_by_half(saved[r]), n_deals=n_deals,
                                    tag=(di, 1, qi))
                    for x in res:
                        deals_store[f'{d}|{vname}|{tid}|{x["half"]}'] = x.pop('deals', None)
                        rows.append(dict(dataset=d, variant=vname, test=tid, quantity=q, against=f'gain ({r})',
                                         role='primary' if tid == f'T1_{GAIN_PRIMARY}' else 'beside', **x))
            # T4 (beside): LN quantities against total_coef
            for qi, q in enumerate(SENS_QUANTITIES):
                res = gain_test(tab[q].reindex(matched_rec), _gains_by_half(saved[GAIN_READING], 'total_coef'),
                                n_deals=n_deals, tag=(di, 4, qi))
                for x in res:
                    deals_store[f'{d}|{vname}|T4_{q}|{x["half"]}'] = x.pop('deals', None)
                    rows.append(dict(dataset=d, variant=vname, test=f'T4_{q}', quantity=q,
                                     against=f'total_coef ({GAIN_READING})', role='beside', **x))
            # T2: the lateral matrix against the residuals
            for pi, p in enumerate(PATHS):
                for r in readings:
                    tid = f'T2_lateral_{p}' if r == GAIN_READING else f'T2b_lateral_{p}_{r}'
                    M = V['lateral'][p]
                    S = [g for g in xs[r].index if g in M.index]
                    res = lateral_test(M.reindex(index=S, columns=S), xs[r].reindex(S), resid[r], matched_rec,
                                       n_deals=n_deals, tag=(di, 2, pi))
                    for x in res:
                        deals_store[f'{d}|{vname}|{tid}|{x["half"]}'] = x.pop('deals', None)
                        rows.append(dict(dataset=d, variant=vname, test=tid, quantity=f'lateral {p}',
                                         against=f'residual ({r})', role='primary' if r == GAIN_READING else 'beside',
                                         **x))
            # T3 (beside): per LN type, on the reading of record
            if vname == 'combined':
                for pi, p in enumerate(PATHS):
                    for typ, Mt in V['by_type'].items():
                        M = Mt[p]
                        S = [g for g in xs[GAIN_READING].index if g in M.index]
                        A = M.reindex(index=S, columns=S)
                        if not np.nansum(A.to_numpy()) > 0:
                            continue
                        res = lateral_test(A, xs[GAIN_READING].reindex(S), resid[GAIN_READING], matched_rec,
                                           n_deals=n_deals, tag=(di, 3, pi))
                        for x in res:
                            x.pop('deals', None)
                            rows.append(dict(dataset=d, variant=vname, test=f'T3_lateral_{p}_{typ}',
                                             quantity=f'lateral {p}, {typ}', against=f'residual ({GAIN_READING})',
                                             role='beside', **x))
    tests = pd.DataFrame(rows)
    # the model's one shared pool, beside
    pool = []
    for r in readings:
        for h in HALVES:
            pool.append(dict(reading=r, half=h, stat=pool_stat(xs[r], resid[r][h], recorded)))
    # primary and class verdicts (both datasets, one sign)
    both = tests[(tests.half == 'both') & (tests.variant == 'combined')]
    verdicts = []
    for tid in [f'T1_{GAIN_PRIMARY}', 'T2_lateral_pre', 'T2_lateral_post']:
        sub = both[both.test == tid]
        per_ds = {r.dataset: dict(predicts=bool(r.predicts), stat=float(r.stat)) for r in sub.itertuples()}
        signs = {np.sign(v['stat']) for v in per_ds.values()}
        ok = len(per_ds) == len(keep) and len(keep) == len(DATASETS) and all(v['predicts'] for v in per_ds.values()) \
            and len(signs) == 1
        verdicts.append(dict(test=tid, per_dataset=per_ds, predicts_class=bool(ok)))
    t3 = tests[tests.test.str.startswith('T3_') & (tests.half == 'both')]
    t3_count = {d: dict(n_tests=int((t3.dataset == d).sum()), n_predict=int(t3[(t3.dataset == d)].predicts.sum()),
                        expected_by_deals=float(t3[t3.dataset == d].deals_rate_both.sum()),
                        expected_if_halves_independent=float((t3.dataset == d).sum() * (1 - PREDICT_Q) ** 2),
                        which=t3[(t3.dataset == d) & t3.predicts.astype(bool)].test.tolist()) for d in keep}
    reach_rows, reach_summ = [], []
    for d, T in tables.items():
        for s, v in T['per_side'].items():
            r = v['reach'].assign(dataset=d, lobe=f'AL({s})')
            reach_rows.append(r)
            lb = built[d]['lobes'][s]
            mg = [x for x in T['glomeruli'] if x in set(matched_glomeruli(lb))]
            totals = ln_reach_totals(lb, mg)
            sm = reach_summary(v['reach'], totals)
            sm.update(dataset=d, lobe=f'AL({s})', one_shared_pool=bool(sm['share_output_broad'] >= 0.5))
            reach_summ.append(sm)
            for typ, x in v['reach'].groupby('ln_type'):
                reach_summ.append(dict(dataset=d, lobe=f'AL({s})', ln_type=typ, n_lns=int(len(x)),
                                       median_reach=float(x.reach.median()),
                                       median_reach_share=float(x.reach_share.median()),
                                       n_broad=int(x.broad.sum()), out_orn_pn=float(x.out_orn_pn.sum())))
    summ = dict(experiment=EXPERIMENT, part='classes', host=_host(), time=_now(), datasets=keep,
                identity=ident, primary=verdicts, t3_counts=t3_count, pool=pool,
                reach=[x for x in reach_summ if 'ln_type' not in x],
                letter=letter_so_far(inv['stop_rule']['stop'], verdicts), seconds=round(time.time() - t0, 1))
    if write:
        o = out_dir()
        tests.to_csv(o / 'step1_tests.csv', index=False)
        np.savez_compressed(o / 'step1_deals.npz', **{k.replace('/', '_'): v for k, v in deals_store.items()
                                                       if v is not None})
        cg, lat, oo, pp = [], [], [], []
        for d, T in tables.items():
            for vname, V in [('combined', T['combined'])] + [(f'AL({s})', v) for s, v in T['per_side'].items()]:
                tb = V['table'].copy()
                tb.insert(0, 'variant', vname)
                tb.insert(0, 'dataset', d)
                cg.append(tb.reset_index())
                for p in PATHS:
                    lat.append(_long(V['lateral'][p], d, vname, f'all LNs, {p}'))
                oo.append(_long(V['orn_orn'], d, vname, 'ORN->ORN per ORN pair'))
                pp.append(_long(V['pn_pn'], d, vname, 'uPN->uPN per uPN pair'))
            for typ, Mt in T['combined']['by_type'].items():
                for p in PATHS:
                    lat.append(_long(Mt[p], d, 'combined', f'{typ}, {p}'))
        pd.concat(cg, ignore_index=True).to_csv(o / 'class_glomeruli.csv', index=False)
        pd.concat(lat, ignore_index=True).to_csv(o / 'lateral_matrix.csv', index=False)
        pd.concat(oo, ignore_index=True).to_csv(o / 'orn_orn.csv', index=False)
        pd.concat(pp, ignore_index=True).to_csv(o / 'pn_pn.csv', index=False)
        if reach_rows:
            pd.concat(reach_rows, ignore_index=True).to_csv(o / 'ln_reach.csv', index=False)
        pd.DataFrame(reach_summ).to_csv(o / 'ln_reach_summary.csv', index=False)
        _write_json(o / 'e135_identity.json', ident)
        resid_rows = []
        for r in readings:
            for h in HALVES:
                x = resid[r][h].stack().rename('resid').reset_index()
                x.columns = ['glomerulus', 'odor', 'resid']
                resid_rows.append(x.assign(reading=r, half=h))
        pd.concat(resid_rows, ignore_index=True).to_csv(o / 'step1_cv_residuals.csv', index=False)
        lnln = []
        for d in tables:
            for s, lb in built[d]['lobes'].items():
                q = lb.pairs[(lb.pairs.cls_pre == 'LN') & (lb.pairs.cls_post == 'LN')]
                q = q.assign(type_pre=q.type_pre.fillna('<untyped>'), type_post=q.type_post.fillna('<untyped>'))
                for (a, b), w in q.groupby(['type_pre', 'type_post']).weight.sum().items():
                    lnln.append(dict(dataset=d, lobe=f'AL({s})', type_pre=a, type_post=b, synapses=int(w)))
        pd.DataFrame(lnln).to_csv(o / 'ln_ln_by_type.csv', index=False)
        _write_json(o / 'step1_summary.json', summ)
    return dict(summary=summ, tests=tests, tables=tables)


def ln_reach_totals(lobe: Lobe, glomeruli: Sequence[str]) -> pd.Series:
    """Every glomerulus's synapses with ORNs and uPNs over all the lobe's LNs (both directions)."""
    p = lobe.pairs
    a = p[(p.cls_pre == 'LN') & p.cls_post.isin(['ORN', 'uPN'])].groupby('glom_post').weight.sum()
    b = p[(p.cls_post == 'LN') & p.cls_pre.isin(['ORN', 'uPN'])].groupby('glom_pre').weight.sum()
    return a.add(b, fill_value=0.0).reindex(list(glomeruli)).fillna(0.0)


def _long(M: pd.DataFrame, dataset: str, variant: str, what: str) -> pd.DataFrame:
    x = M.stack(future_stack=True).rename('value').reset_index() if hasattr(M, 'stack') else M
    x.columns = ['source', 'target', 'value']
    return x.assign(dataset=dataset, variant=variant, matrix=what)[['dataset', 'variant', 'matrix', 'source', 'target',
                                                                    'value']]


# ---------------------------------------------------------------------------
# step 2: the published pairs asked of the wiring

def part_pairs(built: Optional[Mapping[str, dict]] = None, tables: Optional[Mapping[str, dict]] = None,
               n_deals: int = N_DEALS, write: bool = True, inventory: Optional[Mapping] = None,
               lock_check: bool = True) -> dict:
    """Step 2: Zocchi's and Mohamed's named pairs on the ORN-ORN matrix and the lateral matrices, against all other
    pairs (their glomerulus labels dealt), per dataset (the male CNS's sides combined, each side beside), and the LN
    types that carry each named LN path."""
    t0 = time.time()
    if lock_check:
        require_lock()
    built = {d: build(d) for d in DATASETS} if built is None else built
    invd = part_inventory(built, write=False) if inventory is None else inventory
    inv, whole = invd['summary'], whole_sets(invd['glomeruli'])
    keep = inv['stop_rule']['datasets_kept']
    rows, deals_store, carry = [], {}, []
    for di, d in enumerate(DATASETS):
        if d not in keep:
            continue
        T = dataset_tables(built[d], whole=whole.get(d, {})) if tables is None or d not in tables else tables[d]
        G = T['glomeruli']
        sets = named_sets(G)
        variants = [('combined', T['combined'])] + ([(f'AL({s})', v) for s, v in T['per_side'].items()]
                                                    if len(T['per_side']) > 1 else [])
        # beside: every synapse counted (MIN_PAIR_SYN 1), the sides combined
        lobes1 = {s: make_lobe(d, s, built[d]['classes'], built[d]['pairs'], built[d]['info'], built[d]['rois'],
                               min_pair=1) for s in LOBES[d]}
        T1 = dataset_tables(built[d], G, whole=whole.get(d, {}), lobes=lobes1)
        variants.append(('combined_min1', T1['combined']))
        for vi, (vname, V) in enumerate(variants):
            mats = {'orn_orn': V['orn_orn'], 'pre': V['lateral']['pre'], 'post': V['lateral']['post']}
            for si, S in enumerate(sets):
                for mi, mname in enumerate(S['matrices']):
                    for norm in ('raw', 'over_expected'):
                        Q = mats[mname].reindex(index=G, columns=G)
                        F = finite_glomeruli(Q)
                        Q = Q.reindex(index=F, columns=F)
                        if norm == 'over_expected':
                            Q = over_expected(Q)
                        res = pair_set_test(Q, S['pairs'], n_deals=n_deals, tag=(di, 5, vi))
                        deals_store[f'{d}|{vname}|{S["id"]}|{mname}|{norm}'] = res.pop('deals', None)
                        role = S['role'] if (mi == 0 and norm == 'raw' and vname == 'combined') else 'beside'
                        rows.append(dict(dataset=d, variant=vname, set=S['id'], source=S['source'], what=S['what'],
                                         matrix=mname, norm=norm, role=role, **{k: v for k, v in res.items()
                                                                                 if k != 'pair_percentiles'},
                                         pair_percentiles=';'.join(f'{x:.1f}' for x in res.get('pair_percentiles',
                                                                                                []))))
        # which LN types carry each named LN path (combined)
        for S in sets:
            for p in PATHS:
                tot = sum(float(T['combined']['lateral'][p].reindex(index=G, columns=G).loc[s, t]) for s, t in S['pairs'])
                if tot <= 0:
                    continue
                contrib = {}
                for typ, Mt in T['combined']['by_type'].items():
                    A = Mt[p].reindex(index=G, columns=G).fillna(0.0)
                    contrib[typ] = sum(float(A.loc[s, t]) for s, t in S['pairs'])
                for typ, v in sorted(contrib.items(), key=lambda kv: -kv[1])[:5]:
                    carry.append(dict(dataset=d, set=S['id'], path=p, ln_type=typ, share=v / tot))
    pairs_df = pd.DataFrame(rows)
    comb = pairs_df[(pairs_df.variant == 'combined') & (pairs_df.norm == 'raw')]
    found = []
    for S in named_sets(['V', 'VA2', 'DM1', 'DL5', 'DL1', 'DM2', 'DM3', 'DM4']):
        for mname in S['matrices']:
            sub = comb[(comb.set == S['id']) & (comb.matrix == mname)]
            per = {r.dataset: dict(passes=bool(r.passes), stat=float(r.stat), share_as_extreme=float(r.share_as_extreme))
                   for r in sub.itertuples()}
            found.append(dict(set=S['id'], source=S['source'], matrix=mname, role=S['role'] if mname == S['matrices'][0]
                              else 'beside', per_dataset=per,
                              found=bool(per and len(per) == len(DATASETS) and all(v['passes'] for v in per.values()))))
    summ = dict(experiment=EXPERIMENT, part='pairs', host=_host(), time=_now(), datasets=keep, sets=found,
                not_readable=list(NOT_READABLE), seconds=round(time.time() - t0, 1))
    if write:
        o = out_dir()
        pairs_df.to_csv(o / 'step2_pairs.csv', index=False)
        np.savez_compressed(o / 'step2_deals.npz', **{k: v for k, v in deals_store.items() if v is not None})
        pd.DataFrame(carry).to_csv(o / 'step2_ln_types.csv', index=False)
        _write_json(o / 'step2_summary.json', summ)
    return dict(summary=summ, pairs=pairs_df)


# ---------------------------------------------------------------------------
# all parts, provenance

def provenance(parts: Sequence[str], seconds: float) -> dict:
    return dict(experiment=EXPERIMENT, script=H.script_path(__file__), parts=list(parts), host=_host(), time=_now(),
                seconds=round(seconds, 1), **H.code_commits(),
                lock=dict(path=str(LOCK_PATH), sha256=_sha(LOCK_PATH) if LOCK_PATH.exists() else None),
                datasets={d: check_files(d) for d in DATASETS},
                e135={k: dict(path=str(v), sha256=_sha(v)) for k, v in e135_files().items()},
                e97_a1_model=dict(path=str(H.shared_dir() / 'results' / E97 / 'a1_model.csv'),
                                  sha256=_sha(H.shared_dir() / 'results' / E97 / 'a1_model.csv')),
                parameters=dict(MIN_PAIR_SYN=MIN_PAIR_SYN, MIN_LOBE_SYN=MIN_LOBE_SYN, REACH_SHARE=REACH_SHARE,
                                BROAD_SHARE=BROAD_SHARE, COMPLETE_SHARE=COMPLETE_SHARE, N_DEALS=N_DEALS,
                                DEAL_SEED=DEAL_SEED, PREDICT_Q=PREDICT_Q), simulation=False)


def part_all() -> dict:
    t0 = time.time()
    require_lock()
    built = {d: build(d) for d in DATASETS}
    inv = part_inventory(built)
    if inv['summary']['stop_rule']['stop']:
        res = dict(letter=letter_so_far(True, []), inventory=inv['summary'])
        _write_json(out_dir() / 'summary.json', res)
        _write_json(out_dir() / 'provenance.json', provenance(['inventory'], time.time() - t0))
        return res
    c = part_classes(built, inventory=inv)
    p = part_pairs(built, tables=c['tables'], inventory=inv)
    res = dict(experiment=EXPERIMENT, time=_now(), host=_host(), letter=c['summary']['letter'],
               primary=c['summary']['primary'], e_beside=[s for s in p['summary']['sets']],
               stop_rule=inv['summary']['stop_rule'], step3='waits on E207\'s ladder')
    _write_json(out_dir() / 'summary.json', res)
    _write_json(out_dir() / 'provenance.json', provenance(['inventory', 'classes', 'pairs'], time.time() - t0))
    return res


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=['lock', 'inventory', 'classes', 'pairs', 'all'])
    args = ap.parse_args(argv)
    if args.part == 'lock':
        lock = write_lock()
        print(f'wrote {LOCK_PATH} and its copy in {out_dir()}: commit {LOCK_PATH} before any other part', flush=True)
        print(json.dumps(lock['parameters']), flush=True)
    elif args.part == 'inventory':
        s = part_inventory()['summary']
        print(json.dumps(dict(matched_recorded=s['matched_recorded'], stop=s['stop_rule']), default=str), flush=True)
    elif args.part == 'classes':
        s = part_classes()['summary']
        print(json.dumps(dict(primary=s['primary'], letter=s['letter']), default=str), flush=True)
    elif args.part == 'pairs':
        s = part_pairs()['summary']
        print(json.dumps(s['sets'], default=str), flush=True)
    else:
        print(json.dumps(part_all(), default=str, indent=1), flush=True)


if __name__ == '__main__':
    main()
