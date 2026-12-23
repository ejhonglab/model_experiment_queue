#!/usr/bin/env python3
"""E196, the megamat ORN terminals and PN dendrites over the pulse, with the saved models on each window's measured
input (experiment_priorities.md E196; planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 10:36;
moved in and claimed by hal 2026-12-21 10:54 on Tom's word of about 10:33; the planner's full text in the shared
directory's notes/E196_to_E199_entries_planner.md). Code by hal's Opus code subagent.

Recordings first, then reads at fixed values with no new hold; no fit and no search; no input factor; no olfsysm
change. Megamat only, at 10^-3.

Steps (the entry's Design):
0. the inventory (`part_inventory`): the loaders' nine megamat ORN flies and seven PN-dendrite flies (the stage
   populations' flies, `loader_flies`), each mapped to its megamat recordings and trace files in
   Tom/2p_data/analysis_intermediates (`recordings`); per glomerulus and trial each sample's time after the odor's
   onset from its plane's place in the volume, the frame rate and the flyback (`recording_timing`, `sample_rows`); the
   pulse lengths and onsets from the stimulus files and ThorSync's valve line; whether the recordings are "readable"
   (`readable`, the entry's rule; `readable_a1`, amendment a1's, with its coverage by glomerulus, plane and odor). No
   response value is read: the trace files' schemas (ROI names, number of volumes), the ROI masks' planes and rows,
   Experiment.xml, the stimulus YAML, the cached trial frames and ThorSync's clock, Frame Out, scopePin and
   olfDispPin lines only.
I. the identity (`part_identity`): the lab's own response window on the traces against the loaders' per-trial
   tables, per fly and table exact, near or not read (`identity_tiers`), (z) from the flies left (`identity_z`).
1. the ORN terminals and PN dendrites by window (`part_windows`, `part_planted`, `part_score`): E179's reader and
   planted check, unchanged, on amendment a1's samples (`a1_samples`) and read pairs (`pair_masks`), in these
   recordings' noise; the halves; the rise guard (`rise_guard`); the classes (`stage_class`) and the letter
   (`outcome`), written "under amendment a1" with the entry's (z) beside.
2. gated, only with (a) or (b) (`part_plan`, `part_read --lane`, `part_step2`): an early and a late megamat input
   table by the lab's own path from a1's read pairs (`window_input`, `lab_path`), read in the unrefitted family and
   the fitted model at their saved megamat factors with no new hold, on the hemibrain's wiring and M1 at the
   half-second pulse (E195's read path); E142's imposed arm on the dendrites' window tables
   (`window_dendrite_table`, `run_imposed`; a lead) if the dendrites fall and the ORN terminals do not.

Amendment a1 (hal, 2026-12-21 11:59; planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 11:42;
the rulings in the shared directory's notes/E196_rulings.md): under the entry's own stop rule the entry ends at (z)
(two samples inside the valve's 3 s on every glomerulus-trial: 8 of 9 ORN flies, 0 of 7 dendrite flies); it goes on
with windows by time after the valve's rise, early 0.5 <= t < 1.25 s and late from 2.0 s with the whole frame before
the valve's fall, read on the pairs with both on two or more repeats.

Every part past step 0 reads response values, and refuses to run (`require_traces_allowed`) until the committed lock
is final and records Tom's word that the queue may read his megamat ORN and PN-dendrite traces.

E142's imposed arm (`run_imposed`; step 1's letter (a) of 2026-12-22 16:55 opened it, classes.json's `follows`): E142's
main arm on A1's own PN stage (megamat_a1stage_imposed_<wiring>) at that saved run's parameters with no new hold, its
dendrite table the record's (E135's `dendrite_means`, E142's own: the identity row, which must return E142's saved run
exactly) or a window's (`imposed_dendrites`), ranked onto A1's PN rates as E142 ranks it. Its class is a lead beside in
`part_step2` and gives no (e) alone (the rulings' imposed).

Parts (CLI `--part`): inventory; lock (the draft; --final, the final lock under a1); allow_traces --words --when
(records Tom's word in the final lock); identity; windows; planted; score; plan; list; read --lane <host>-<n>;
step2; writeup and variants (the write-up's tables and the archive's parameters, from saved results and runs: no
trace read, no simulation).

Outputs: results/E196_input_pulse_windows/ (inventory_*.csv, inventory.json, lock_draft.json, lock.json, identity.json,
windows.json, windows_*.csv, planted.csv, planted_summary.json, classes.json, read_list.csv, reads_<host>_<lane>.csv,
provenance_read_<host>_<lane>.json, step2.csv, step2.json, writeup_*.csv, writeup.json, variants.csv,
provenance.json); window tables (per fly, glomerulus, odor and window) and their README in
data/megamat_orn_pn_windows/; the timing caches and model runs in outputs/E196_input_pulse_windows/.

Usage (from the repository root, with -m):
    nice -n 10 ./venv/bin/python -u -m experiments.E196_input_pulse_windows --part inventory
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import socket
import time
import warnings
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E196_input_pulse_windows'
SCRIPT = 'experiments/E196_input_pulse_windows.py'
LOCK_COPY = H.HERE / 'experiments' / 'E196_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 10:36'
CANONICAL_NAME = ("the megamat ORN terminals and PN dendrites over the pulse, with the saved models on each window's "
                  "measured input")
ENTRY = ("experiment_priorities.md item E196 (planned by " + PLANNER + "; moved in and claimed by hal 2026-12-21 10:54 "
         "on Tom's word of about 10:33, \"plan some new experiments and get all the hosts going please\")")
SPEC_NOTE = 'notes/E196_to_E199_entries_planner.md'
PANEL = 'megamat'
COHORT = 'wild_type'
STAGES: Tuple[str, ...] = ('orn', 'pn_dendrite')
STAGE_WORDS: Dict[str, str] = {'orn': 'the ORN terminals (pebbled > GCaMP6f)',
                               'pn_dendrite': 'the PN dendrites (GH146 > GCaMP6f)'}
# test hooks: {'results': ..., 'local': ..., 'nas': ...} replace the folders
DIRS: Dict[str, Path] = {}

# ---------------------------------------------------------------------------
# step 0's definitions

# "readable" (the entry's): two samples in the pulse for every glomerulus, with times known to 0.2 s, in at least six
# ORN flies and five dendrite flies
N_IN_PULSE = 2
KNOWN_TO_S = 0.2
MIN_READABLE_FLIES: Dict[str, int] = {'orn': 6, 'pn_dendrite': 5}
N_LOADER_FLIES: Dict[str, int] = {'orn': 9, 'pn_dendrite': 7}
POOL_BIN_S = 0.25                       # the pooled time course's bins (beside)
# amendment a1 (notes/E196_rulings.md, applied by hal 2026-12-21 11:59): windows by time after the valve's rise
A1_EARLY_S: Tuple[float, float] = (0.5, 1.25)   # early: frame mid-time 0.5 <= t < 1.25 s
A1_LATE_FROM_S = 2.0                    # late: t >= 2.0 s with t + half a frame period <= the valve-open time
A1_MIN_REPEATS = 2                      # a pair is read where 2 or more of its repeats hold both samples
A1_MIN_PAIRS = 100                      # a fly is read where its times are known and 100 or more pairs are read
# the lab's response window (al_analysis's compute_trial_stats as configured: the mean over the first
# n_volumes_for_response volumes from the first odor volume, dF/F against the mean of the trial's pre-odor volumes)
LAB_N_VOLUMES = 2
# hong2p's thresholds on ThorSync's lines (its thor.ANALOG_0_TO_5V_THRESHOLD, DIGITAL_THRESHOLD), checked at import of
# the timing code
VALVE_THRESHOLD_V = 4.5
SYNC_DATASETS: Tuple[str, ...] = ('gctr', 'frame_out', 'scope_pin', 'olf_disp_pin')
TRACE_FILE = 'best_plane_traces.parquet'
ROI_FILE = 'best_plane_rois.p'
BOUNDING_FILE = 'trial_bounding_frames.yaml'
ODORS_FILE = 'trial_frames_and_odors.json'

OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='recordings',
         point="'the recordings: megamat's nine ORN flies and seven PN-dendrite flies, as the loaders' tables name "
               "them, with the trace file of each'",
         chosen=("the flies of the stage populations orn__megamat__wild_type and pn_dendrite__megamat__wild_type (the "
                 "ORN population is olfdb dataset 1, equal to al_analysis's pebbled table that the queue's ORN reading "
                 "uses; the dendrites al_analysis's GH146 table of data/sent_to_remy/2023-10-29); each fly's megamat "
                 "recordings the folders of Tom/2p_data/analysis_intermediates/<date>/<fly> whose names start with "
                 "'megamat' (megamat1 with 10 odors and megamat2 with 7); the trace file best_plane_traces.parquet "
                 "(each ROI's trace on its best plane, the traces al_analysis's ij_trial_df is computed from)"),
         why=("the planner's probe named the folders and files; the model's megamat ORN input "
              "(megamat_mean_est_spike_deltas.csv) is 'estimated from my dF/F data' with no fly list on hand, so the "
              "flies are the ORN population's, which the entry calls the loaders' nine")),
    dict(id='sample_time',
         point="'each glomerulus's sample time after the odor's onset, from its plane's place in the volume and the "
               "trial's frames'",
         chosen=("the plane's frame time: hong2p's volume time (thor.get_frame_times: the mean of the mid-times of the "
                 "volume's non-flyback Frame Out pulses in ThorSync) plus (z - (Z - 1) / 2) frame periods, the frame "
                 "period the median interval of the Frame Out onsets in the recording's block (checked uniform); z the "
                 "plane of the ROI's best-plane mask; the onset the valve command's rise (ThorSync's olfDispPin above "
                 "4.5 V, hong2p's threshold) inside the block, matched in order to the trials; beside, the time of the "
                 "ROI's centroid row within its frame"),
         why=("the frames of a volume are scanned in plane order and the flyback frames close each volume (hong2p's "
              "get_flyback_indices), at one frame period apart")),
    dict(id='in_pulse',
         point="'its first and second samples inside the pulse'",
         chosen=("a sample is inside the pulse where its frame's mid-time t after the valve's onset has 0 <= t < the "
                 "trial's valve-open time (olfDispPin's fall minus its rise); 'early' the first such sample, 'late' "
                 "the second; beside, the count with the whole frame inside (t - half a frame period >= 0 and t + half "
                 "a frame period <= the valve-open time)"),
         why="the stimulus file's 3 s is the valve command's; the frame is scanned over one frame period"),
    dict(id='known_to',
         point="'with times known to 0.2 s'",
         chosen=("a recording's sample times are known to 0.2 s where (1) its frame period, the span over which a "
                 "plane's frame is scanned, is at most 0.2 s, (2) the Frame Out intervals deviate from their median by "
                 "at most 1 ms in its block, (3) hong2p's trial frames from ThorSync equal the cached "
                 "trial_bounding_frames.yaml and (4) the valve's onsets number the trials; otherwise the times are "
                 "not known and the recording is not readable"),
         why="the chain from ThorSync's clock to each sample is then the one al_analysis used for the loaders' tables"),
    dict(id='every_glomerulus',
         point="'two samples in the pulse for every glomerulus' of a fly",
         chosen=("every glomerulus of the fly in the loader's table (its units), on every trial of the 17 megamat "
                 "odors that the recordings hold, has two samples inside the pulse, with its ROI found by name on a "
                 "plane of the recording that presented the odor; a fly is readable when all of its (glomerulus, "
                 "trial) entries are; beside, each fly's share of such entries, the glomeruli that fail, and the "
                 "looser reading per pair (every glomerulus and odor has two samples inside the pulse on at least "
                 "one of its trials, the others left out of the windows), for a planner to choose between"),
         why=("the entry's 'every glomerulus', read strictly; the planner's probe saw a volume of about 1.5 s, at "
              "which every trial holds two samples in a 3 s pulse, but a volume of 1.66 s (9 planes and a flyback "
              "at 6.0 frames a second) holds two on only some trials, depending on where the onset falls")),
    dict(id='odor_lag',
         point="the odor's arrival at the fly after the valve opens",
         chosen=("the draft's count times the pulse by the valve's command; beside, the lag measured on ThorSync's "
                 "PID line (AI/pid, a stimulus measurement, read on hal's follow-up of 2026-12-21: `part_odor_lag`): "
                 "per pulse the baseline the median over 2.0 to 0.1 s before the valve's rise, the rise the 95th "
                 "percentile of the 10 ms boxcar over the open valve and 1 s after, less the baseline; the lags to the "
                 "boxcar's crossings of 10 % and 50 % of the rise after the rise and back through 50 % and 10 % after "
                 "the fall; a rise under 10 mV flat, a raw value of 4.0 V or more saturated, a 10 % crossing within "
                 "5 ms of the rise an electrical step; the re-count (inventory_odor.json) with each fly's median "
                 "lags at 50 %, and a fly with none not measured and not counted readable"),
         why="the planner's ruling chooses between the two timings; nothing is guessed where the PID says nothing"),
)


# ---------------------------------------------------------------------------
# paths and small helpers

def results_dir() -> Path:
    """<shared>/results/E196_input_pulse_windows/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    """<repository>/outputs/E196_input_pulse_windows/[part] (created)."""
    base = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = base / part if part else base
    d.mkdir(parents=True, exist_ok=True)
    return d


def nas_2p() -> Path:
    """Tom's 2p_data on the NAS (Tom/2p_data, beside the shared directory)."""
    return Path(DIRS['nas']) if 'nas' in DIRS else H.shared_dir().parent / '2p_data'


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, np.ndarray):
        return _jsonable(x.tolist())
    if isinstance(x, Path):
        return str(x)
    return x


def _write_json(path: Path, obj) -> None:
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(_jsonable(obj), indent=1) + '\n')
    os.replace(tmp, path)


def _read_json(path: Path) -> dict:
    return json.loads(Path(path).read_text()) if Path(path).exists() else {}


def _write_csv(df: pd.DataFrame, name: str, folder: Optional[Path] = None) -> Path:
    p = (results_dir() if folder is None else Path(folder)) / name
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, p)
    return p


def _rel(p: Path) -> str:
    return (str(p).replace(str(H.shared_dir()), '<shared>').replace(str(nas_2p()), '<2p_data>')
            .replace(str(H.HERE), '<repo>'))


def _commits() -> dict:
    return {k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))}


def _D():
    from data_prep import stage_population_data as D
    return D


def open_point(pid: str) -> str:
    """The reading OPEN_POINTS chose for a point."""
    return next(p['chosen'] for p in OPEN_POINTS if p['id'] == pid)


def megamat_odor(abbrev: str) -> Optional[str]:
    """A stimulus file's abbreviation as the megamat panel names it (case aside: 'VA' is 'va'); None off the panel."""
    by = {o.lower(): o for o in _D().MEGAMAT_ODORS}
    return by.get(str(abbrev).lower())


# ---------------------------------------------------------------------------
# step 0: the flies and their recordings (names only)

def loader_flies(stage: str) -> List[str]:
    """The loaders' flies of a stage ('orn': the megamat ORN population's, olfdb dataset 1 = al_analysis's pebbled
    table; 'pn_dendrite': the GH146 table's), as '<date>/<fly_num>' labels, sorted, from the population's 'fly' column
    alone."""
    p = _D().pop_path((stage, PANEL, COHORT))
    return sorted(set(pd.read_parquet(p, columns=['fly']).fly.astype(str)))


def loader_units(stage: str) -> Dict[str, List[str]]:
    """Per fly of a stage the glomeruli its loader's table holds (the population's 'unit' names; no value read)."""
    p = _D().pop_path((stage, PANEL, COHORT))
    d = pd.read_parquet(p, columns=['fly', 'unit']).drop_duplicates()
    return {str(f): sorted(g.unit.astype(str)) for f, g in d.groupby('fly', sort=True)}


def fly_parts(fly: str) -> Tuple[str, int]:
    date, num = fly.split('/')
    return date, int(num)


def recordings(fly: str) -> List[str]:
    """The fly's megamat recordings: the folders of analysis_intermediates/<date>/<fly_num> whose names start with
    'megamat', sorted."""
    date, num = fly_parts(fly)
    d = nas_2p() / 'analysis_intermediates' / date / str(num)
    if not d.is_dir():
        return []
    return sorted(p.name for p in d.iterdir() if p.is_dir() and p.name.startswith('megamat'))


def analysis_dir(fly: str, rec: str) -> Path:
    date, num = fly_parts(fly)
    return nas_2p() / 'analysis_intermediates' / date / str(num) / rec


def raw_dir(fly: str, rec: Optional[str] = None) -> Path:
    date, num = fly_parts(fly)
    d = nas_2p() / 'raw_data' / date / str(num)
    return d / rec if rec else d


def trace_index(path: Path) -> dict:
    """A trace file's shape, ROI names and index (its 'frame' range) from its parquet schema and pandas metadata, with
    no value read."""
    import pyarrow.parquet as pq
    pf = pq.ParquetFile(path)
    s = pf.schema_arrow
    meta = json.loads((s.metadata or {}).get(b'pandas', b'{}') or b'{}')
    idx = [c for c in meta.get('index_columns', [])]
    names = [n for n in s.names if not any(isinstance(i, str) and i == n for i in idx)]
    rng = [i for i in idx if isinstance(i, dict) and i.get('kind') == 'range']
    out = dict(n_rows=int(pf.metadata.num_rows), rois=names, n_rois=len(names),
               column_levels=[c.get('name') for c in meta.get('column_indexes', [])])
    if rng:
        out.update(index_name=rng[0].get('name'), index_start=rng[0].get('start'), index_stop=rng[0].get('stop'),
                   index_step=rng[0].get('step'))
    return out


def roi_planes(path: Path) -> pd.DataFrame:
    """Each best-plane ROI's plane and rows from its mask (best_plane_rois.p: a boolean z x y x roi array; geometry,
    no response): roi, z (the one plane the mask lies in; -1 where it spans none or several), the mask's rows (min,
    max, centroid) and the frame's number of rows."""
    x = pd.read_pickle(path)
    if tuple(x.dims) != ('z', 'y', 'x', 'roi'):
        raise ValueError(f'{path}: dims {x.dims}')
    names = np.asarray(getattr(x._coords['roi']._data, 'array', x._coords['roi']._data)).astype(str)
    m = np.asarray(x.variable._data).astype(bool)
    rows = []
    for j, r in enumerate(names):
        mj = m[..., j]
        zs = np.flatnonzero(mj.any(axis=(1, 2)))
        yy = np.flatnonzero(mj.any(axis=(0, 2)))
        ys = np.nonzero(mj)[1]
        rows.append(dict(roi=r, z=int(zs[0]) if len(zs) == 1 else -1, n_planes=int(len(zs)),
                         row_min=int(yy.min()) if len(yy) else -1, row_max=int(yy.max()) if len(yy) else -1,
                         row_centroid=float(ys.mean()) if len(ys) else np.nan, n_rows=int(m.shape[1])))
    return pd.DataFrame(rows)


def acquisition(xml_path: Path) -> dict:
    """Experiment.xml's acquisition: the frame rate, planes, flyback frames, frames per volume, the volume period, the
    frames saved, the averaging, the date and the stimulus file named in its notes."""
    from hong2p import thor
    xml = thor.get_thorimage_xmlroot(xml_path.parent)
    fps = float(thor.get_thorimage_fps_xml(xml))
    z = int(thor.get_thorimage_z_xml(xml))
    fb = int(thor.get_thorimage_n_flyback_xml(xml))
    nav = int(thor.get_thorimage_n_averaged_frames_xml(xml))
    n_frames = int(thor.get_thorimage_n_frames(xml))
    lsm = xml.find('LSM').attrib
    notes = thor.get_thorimage_notes(xml)
    date = xml.find('Date').attrib.get('date')
    return dict(frame_rate=fps, planes=z, flyback=fb, frames_per_volume=z + fb, volume_period_s=(z + fb) / fps,
                frame_period_s=1.0 / fps, n_frames=n_frames, n_averaged=nav, average_mode=lsm.get('averageMode'),
                scanner=lsm.get('name'), pixel_y=int(lsm.get('pixelY', 0)), date=date, notes=notes)


def stimulus(rec_raw: Path) -> dict:
    """The recording's stimulus file (hong2p's stimulus_yaml_from_thorimage on Experiment.xml's notes, under
    2p_data/stimulus_data_files): its path, the pre-pulse, pulse and post-pulse times (s) and the odors in trial
    order."""
    import yaml
    from hong2p import util as U
    p = Path(U.stimulus_yaml_from_thorimage(rec_raw, stimfile_dir=nas_2p() / 'stimulus_data_files'))
    y = yaml.safe_load(p.read_text())
    t = y['settings']['timing']
    seq = []
    p2o = y.get('pins2odors') or {}
    for g in y['pin_sequence']['pin_groups']:
        ods = [p2o[q]['abbrev'] for q in g['pins'] if q in p2o]
        seq.append('+'.join(ods) if ods else 'solvent')
    return dict(path=p, pre_s=t['pre_pulse_us'] / 1e6, pulse_s=t['pulse_us'] / 1e6, post_s=t['post_pulse_us'] / 1e6,
                trial_odors=seq)


def cached_trials(ad: Path) -> pd.DataFrame:
    """The cached trial frames and odors (trial_frames_and_odors.json; volume indices, the end inclusive): trial,
    start, first_odor, end, abbrev, odor (megamat's name), log10_conc."""
    d = json.loads((ad / ODORS_FILE).read_text())
    return pd.DataFrame([dict(trial=i, start=int(x['start_frame']), first_odor=int(x['first_odor_frame']),
                              end=int(x['end_frame']), abbrev=x.get('abbrev'), odor=megamat_odor(x.get('abbrev')),
                              log10_conc=x.get('log10_conc')) for i, x in enumerate(d)])


def cached_bounding(ad: Path) -> List[Tuple[int, int, int]]:
    import yaml
    y = yaml.safe_load((ad / BOUNDING_FILE).read_text())
    return [tuple(int(v) for v in b) for b in y['bounding_frames']]


# ---------------------------------------------------------------------------
# step 0: the timing (ThorSync's clock, Frame Out, scopePin and valve lines only)

def plane_offsets(planes: int, flyback: int) -> np.ndarray:
    """Each plane's time from its volume's time, in frame periods: the volume's time is the mean of its non-flyback
    frames' times (hong2p's get_frame_times), its frames scanned in plane order with the flyback frames last
    (hong2p's get_flyback_indices), so plane z sits z - (planes - 1) / 2 frame periods from it."""
    del flyback
    return np.arange(planes, dtype=float) - (planes - 1) / 2.0


def plane_sample_times(volume_times: np.ndarray, frame_period: float, planes: int, flyback: int) -> np.ndarray:
    """Per volume and plane the sample's time (s, ThorSync's clock): volumes x planes."""
    return np.asarray(volume_times, dtype=float)[:, None] + plane_offsets(planes, flyback)[None, :] * float(
        frame_period)


def edges(x: np.ndarray, threshold: float) -> Tuple[np.ndarray, np.ndarray]:
    """Rise and fall indices of a line above `threshold` (a rise at the first sample above it; a fall at the first
    sample at or below it)."""
    b = np.asarray(x) > threshold
    on = np.flatnonzero(~b[:-1] & b[1:]) + 1
    off = np.flatnonzero(b[:-1] & ~b[1:]) + 1
    return on, off


def valve_pulses(t: np.ndarray, valve: np.ndarray, t0: float, t1: float,
                 threshold: float = VALVE_THRESHOLD_V) -> pd.DataFrame:
    """The valve command's pulses whose rise lies in [t0, t1] (the recording's block): onset_s, offset_s, open_s."""
    on, off = edges(valve, threshold)
    rows = []
    for i in on:
        ti = float(t[i])
        if not (t0 <= ti <= t1):
            continue
        later = off[off > i]
        to = float(t[later[0]]) if len(later) else np.nan
        rows.append(dict(onset_s=ti, offset_s=to, open_s=to - ti))
    return pd.DataFrame(rows, columns=['onset_s', 'offset_s', 'open_s'])


def timing_cache_path(fly: str, rec: str) -> Path:
    date, num = fly_parts(fly)
    return local_dir('timing') / f'{date}_{num}_{rec}.json'


def recording_timing(fly: str, rec: str, log=print, refresh: bool = False) -> dict:
    """A recording's timing from ThorSync (cached under outputs/.../timing/): the paired ThorSync folder (hong2p's
    pair_thor_subdirs, 'anat' left out as al_analysis's paired_thor_dirs leaves it), the volume times (hong2p's
    get_frame_times), the frame period and its uniformity (the Frame Out onsets' intervals in the block), the valve's
    pulses in the block and hong2p's trial frames (assign_frames_to_odor_presentations) for the check against the
    cache. Only the clock, Frame Out, scopePin and olfDispPin lines are read."""
    cp = timing_cache_path(fly, rec)
    if cp.exists() and not refresh:
        return _read_json(cp)
    from hong2p import thor
    if (thor.ANALOG_0_TO_5V_THRESHOLD, thor.DIGITAL_THRESHOLD) != (VALVE_THRESHOLD_V, 0.5):
        raise RuntimeError("hong2p's thresholds are not the ones this code records")
    t0 = time.time()
    rd = raw_dir(fly)
    pairs = thor.pair_thor_subdirs(rd, ignore_prepairing=('anat',))
    sync = [s for i, s in pairs if Path(i).name == rec]
    if len(sync) != 1:
        raise RuntimeError(f'{fly} {rec}: no single ThorSync folder paired ({[(Path(a).name, Path(b).name) for a, b in pairs]})')
    sdir = Path(sync[0])
    df = thor.load_thorsync_hdf5(sdir, datasets=list(SYNC_DATASETS))
    tt = df['time_s'].to_numpy()
    acq_on, acq_off = thor.get_col_onset_offset_indices(df, 'scope_pin', threshold=thor.ANALOG_0_TO_5V_THRESHOLD)
    fo_on, _ = edges(df['frame_out'].to_numpy(), thor.DIGITAL_THRESHOLD)
    blocks = [(float(tt[a]), float(tt[b])) for a, b in zip(acq_on, acq_off)]
    long_blocks = [b for b in blocks if b[1] - b[0] >= 3.0]
    tb0, tb1 = long_blocks[0][0], long_blocks[-1][1]
    fo_t = tt[fo_on]
    fo_t = fo_t[(fo_t >= tb0) & (fo_t <= tb1)]
    d = np.diff(fo_t)
    med = float(np.median(d)) if len(d) else np.nan
    keep = d < 1.5 * med
    dev = float(np.max(np.abs(d[keep] - med))) if keep.any() else np.nan
    pulses = valve_pulses(tt, df['olf_disp_pin'].to_numpy(), tb0, tb1)
    rec_path = raw_dir(fly, rec)
    vol = thor.get_frame_times(df, rec_path, warn=False)
    bf = thor.assign_frames_to_odor_presentations(df, rec_path)
    del df
    out = dict(fly=fly, recording=rec, thorsync=_rel(sdir), thorimage=_rel(rec_path), n_blocks=len(blocks),
               n_long_blocks=len(long_blocks), block_s=[tb0, tb1], frame_period_s=med, frame_period_max_dev_s=dev,
               n_frame_out=int(len(fo_t)), volume_times=[float(v) for v in vol],
               valve=pulses.to_dict(orient='list'), bounding_frames=[[int(a), int(b), int(c)] for a, b, c in bf],
               seconds=round(time.time() - t0, 1), host=_host(), time=_now())
    _write_json(cp, out)
    log(f'{fly} {rec}: ThorSync {sdir.name}, {len(vol)} volumes, {len(pulses)} valve pulses, frame period {med:.5f} s '
        f'(max deviation {dev * 1e3:.3f} ms), {out["seconds"]} s')
    return out


# ---------------------------------------------------------------------------
# step 0: the samples and "readable" (pure, tested on planted timings)

def sample_rows(fly: str, stage: str, rec: str, trials: pd.DataFrame, onsets: Sequence[float],
                open_s: Sequence[float], plane_times: np.ndarray, frame_period: float, rois: pd.DataFrame,
                row_period: Optional[float] = None) -> pd.DataFrame:
    """Per ROI and trial the samples' times after the valve's onset (OPEN_POINTS 'sample_time', 'in_pulse'): from
    the trial's first volume to its last, the ROI's plane's times minus the onset; the count inside the pulse (frame
    mid-time in [0, open)), the count with the whole frame inside, the entry's early and late samples' (the first and
    second inside) volumes and times, the late sample's margin to the valve's fall, whether they are the lab's two
    volumes (the first odor volume and the next), the first sample's time after the pulse, the centroid row's times
    beside; and amendment a1's early and late samples (`a1_samples`: volumes, times, and 'a1_read', the repeat holds
    both).

    Args:
        trials: cached_trials' rows (trial, start, first_odor, end, odor).
        onsets, open_s: per trial the valve's onset (s, ThorSync's clock) and its open time (s).
        plane_times: volumes x planes (s, ThorSync's clock).
        rois: roi_planes' rows (roi, z, row_centroid, n_rows).
        row_period: the time per row (s); default frame_period / n_rows.
    """
    rows = []
    for tr in trials.itertuples():
        on, op = float(onsets[tr.trial]), float(open_s[tr.trial])
        vols = np.arange(int(tr.start), int(tr.end) + 1)
        for r in rois.itertuples():
            base = dict(stage=stage, fly=fly, recording=rec, roi=r.roi, plane=int(r.z), trial=int(tr.trial),
                        odor=tr.odor, first_odor_volume=int(tr.first_odor), onset_s=on, open_s=op)
            if r.z < 0 or not np.isfinite(on) or not np.isfinite(op):
                rows.append(dict(base, n_in_pulse=0, n_whole_frame=0, a1_early_volume=-1, a1_late_volume=-1,
                                 a1_read=False))
                continue
            t = plane_times[vols, int(r.z)] - on
            inside = (t >= 0) & (t < op)
            whole = (t - frame_period / 2 >= 0) & (t + frame_period / 2 <= op)
            iv = vols[inside]
            it = t[inside]
            rp = (frame_period / r.n_rows) if row_period is None else row_period
            t_row = t - frame_period / 2 + (float(r.row_centroid) + 0.5) * rp if np.isfinite(r.row_centroid) else t * np.nan
            after = t[t >= op]
            a1e, a1l = a1_samples(t, op, frame_period)
            rows.append(dict(base, n_in_pulse=int(inside.sum()), n_whole_frame=int(whole.sum()),
                             a1_early_volume=int(vols[a1e]) if a1e >= 0 else -1,
                             a1_late_volume=int(vols[a1l]) if a1l >= 0 else -1,
                             a1_t_early=float(t[a1e]) if a1e >= 0 else np.nan,
                             a1_t_late=float(t[a1l]) if a1l >= 0 else np.nan, a1_read=bool(a1e >= 0 and a1l >= 0),
                             early_volume=int(iv[0]) if len(iv) else -1, late_volume=int(iv[1]) if len(iv) > 1 else -1,
                             t_early=float(it[0]) if len(it) else np.nan, t_late=float(it[1]) if len(it) > 1 else np.nan,
                             late_margin_s=float(op - it[1]) if len(it) > 1 else np.nan,
                             t_after=float(after[0]) if len(after) else np.nan,
                             t_before=float(t[t < 0][-1]) if (t < 0).any() else np.nan,
                             lab_volumes=bool(len(iv) > 1 and iv[0] == tr.first_odor and iv[1] == tr.first_odor + 1),
                             t_row_early=float(t_row[inside][0]) if len(it) else np.nan,
                             t_row_late=float(t_row[inside][1]) if len(it) > 1 else np.nan))
    return pd.DataFrame(rows)


def a1_samples(t: np.ndarray, open_s: float, frame_period: float) -> Tuple[int, int]:
    """Amendment a1's early and late samples of one ROI's trial (indices into `t`, its samples' frame mid-times after
    the valve's rise; -1 for none): early the first with A1_EARLY_S[0] <= t < A1_EARLY_S[1], late the first with
    t >= A1_LATE_FROM_S and t + half a frame period <= the valve-open time. No sample at or after the valve's fall is
    either. With volumes of 1.33 s or more a trial holds at most one of each."""
    t = np.asarray(t, dtype=float)
    e = np.flatnonzero((t >= A1_EARLY_S[0]) & (t < A1_EARLY_S[1]))
    l_ = np.flatnonzero((t >= A1_LATE_FROM_S) & (t + float(frame_period) / 2 <= float(open_s)) & (t < float(open_s)))
    return (int(e[0]) if len(e) else -1), (int(l_[0]) if len(l_) else -1)


def pair_reads(samples: pd.DataFrame, units: Sequence[str], odors: Sequence[str], known: Mapping[str, bool]
               ) -> pd.DataFrame:
    """Per loader glomerulus and odor of a fly: its trials, the trials (repeats) that a1 reads (both samples, the
    recording's times known), and whether the pair is read (A1_MIN_REPEATS or more), with the plane of its ROI in the
    recording that presented the odor (-1 where the ROI is not found)."""
    s = samples[samples.odor.isin(list(odors)) & samples.roi.isin(list(units))]
    rows = []
    for o in odors:
        so = s[s.odor == o]
        n_tr = so[['recording', 'trial']].drop_duplicates().shape[0]
        for u in units:
            su = so[so.roi == u]
            ok = su.a1_read.astype(bool) & su.recording.map(lambda r: bool(known.get(r))).astype(bool) if len(su) \
                else pd.Series([], dtype=bool)
            n = int(ok.sum())
            rows.append(dict(unit=u, odor=o, n_trials=int(n_tr), n_found=int(len(su)), repeats_read=n,
                             read=bool(n >= A1_MIN_REPEATS),
                             plane=int(su.plane.iloc[0]) if len(su) else -1))
    return pd.DataFrame(rows, columns=['unit', 'odor', 'n_trials', 'n_found', 'repeats_read', 'read', 'plane'])


def fly_a1(samples: pd.DataFrame, units: Sequence[str], odors: Sequence[str], known: Mapping[str, bool]) -> dict:
    """Amendment a1's reading of a fly: its pairs, the pairs read (`pair_reads`), the glomeruli with a pair read, the
    glomerulus-trials holding both samples, and 'a1_readable': every recording's times known to 0.2 s and
    A1_MIN_PAIRS or more pairs read."""
    pr = pair_reads(samples, units, odors, known)
    s = samples[samples.odor.isin(list(odors)) & samples.roi.isin(list(units))]
    times_known = bool(known) and all(bool(v) for v in known.values())
    n_read = int(pr.read.sum())
    return dict(a1_pairs=int(len(pr)), a1_pairs_read=n_read,
                a1_glomeruli_read=int(pr[pr.read].unit.nunique()), a1_glomeruli=int(len(units)),
                a1_trials_both=int(s.a1_read.astype(bool).sum()), a1_trials=int(len(s)), a1_times_known=times_known,
                a1_readable=bool(times_known and n_read >= A1_MIN_PAIRS), pairs=pr)


def a1_coverage(pairs: pd.DataFrame) -> pd.DataFrame:
    """Amendment a1's coverage (rows of `pair_reads` with stage and fly): per stage and glomerulus, per stage and
    plane (the ROI's plane in its recording) and per stage and odor, the flies, the fly-pairs and those read with their
    share; 'level' 'glomerulus', 'plane' or 'odor'. At the glomerulus level also the flies that read it on at least
    one odor."""
    out = []
    for level, key in (('glomerulus', 'unit'), ('plane', 'plane'), ('odor', 'odor')):
        g = pairs.groupby(['stage', key], sort=True).agg(flies=('fly', 'nunique'), pairs=('read', 'size'),
                                                         pairs_read=('read', 'sum')).reset_index()
        g['share_read'] = g.pairs_read / g.pairs
        if level == 'glomerulus':
            fr = pairs[pairs.read.astype(bool)].groupby(['stage', key]).fly.nunique().rename('flies_reading')
            g = g.merge(fr.reset_index(), on=['stage', key], how='left').fillna({'flies_reading': 0})
        out.append(g.rename(columns={key: 'key'}).assign(level=level, key=lambda d: d.key.astype(str)))
    cols = ['level', 'stage', 'key', 'flies', 'pairs', 'pairs_read', 'share_read', 'flies_reading']
    return pd.concat(out, ignore_index=True).reindex(columns=cols)


def recording_known(acq: Mapping, timing: Mapping, cached: Sequence[Sequence[int]], n_trials: int,
                    known_to: float = KNOWN_TO_S, max_dev_s: float = 1e-3) -> dict:
    """OPEN_POINTS 'known_to': a recording's sample times are known to `known_to` where the frame period is at most
    that, the Frame Out intervals deviate from their median by at most `max_dev_s`, hong2p's trial frames from
    ThorSync equal the cache and the valve's onsets number the trials. Returns each check and 'known'."""
    fp = float(timing.get('frame_period_s', np.nan))
    checks = dict(
        frame_period=bool(np.isfinite(fp) and fp <= known_to),
        frame_period_matches_xml=bool(np.isfinite(fp) and abs(fp - float(acq['frame_period_s'])) <= 0.01 * fp),
        uniform=bool(np.isfinite(timing.get('frame_period_max_dev_s', np.nan))
                     and float(timing['frame_period_max_dev_s']) <= max_dev_s),
        bounding_equal=bool([list(b) for b in timing.get('bounding_frames', [])] == [list(b) for b in cached]),
        valve_count=bool(len((timing.get('valve') or {}).get('onset_s', [])) == n_trials),
        volumes=bool(len(timing.get('volume_times', [])) * int(acq['frames_per_volume']) == int(acq['n_frames'])),
    )
    return dict(checks, known=bool(all(checks.values())))


def fly_readable(samples: pd.DataFrame, units: Sequence[str], odors: Sequence[str], known: Mapping[str, bool],
                 n_in_pulse: int = N_IN_PULSE) -> dict:
    """OPEN_POINTS 'every_glomerulus' for one fly: every loader glomerulus (`units`) on every trial of `odors` has
    `n_in_pulse` samples inside the pulse, its ROI found by name in the recording that presented the odor, and that
    recording's times known (`known`: recording -> bool). Returns 'readable', the entries, the entries that pass, the
    share, the glomeruli missing from a recording's traces, the glomeruli that fail and the odors not found; beside,
    the looser reading 'readable_per_pair' (every glomerulus and odor has `n_in_pulse` samples inside the pulse on at
    least one of its trials: OPEN_POINTS 'every_glomerulus'), its pairs, the pairs that pass and the fewest trials that
    pass for a pair."""
    s = samples[samples.odor.isin(list(odors))]
    need, ok, missing, failing = 0, 0, set(), set()
    pair_ok: Dict[Tuple[str, str], int] = {}
    odors_found = set(s.odor.dropna())
    for o in odors:
        so = s[s.odor == o]
        if not len(so):
            continue
        trials = so[['recording', 'trial']].drop_duplicates()
        for u in units:
            su = so[so.roi == u]
            pair_ok.setdefault((u, o), 0)
            for rec, tr in trials.itertuples(index=False):
                need += 1
                x = su[(su.recording == rec) & (su.trial == tr)]
                if not len(x) or int(x.plane.iloc[0]) < 0:
                    missing.add((u, rec))
                    failing.add(u)
                    continue
                if bool(known.get(rec)) and int(x.n_in_pulse.iloc[0]) >= n_in_pulse:
                    ok += 1
                    pair_ok[(u, o)] += 1
                else:
                    failing.add(u)
    not_found = [o for o in odors if o not in odors_found]
    n_pairs_ok = sum(v > 0 for v in pair_ok.values())
    return dict(readable=bool(need > 0 and ok == need and not not_found), entries=need, entries_ok=ok,
                share=(ok / need) if need else np.nan, missing=sorted(f'{u} ({r})' for u, r in missing),
                failing=sorted(failing), odors_not_found=not_found,
                readable_per_pair=bool(pair_ok and n_pairs_ok == len(pair_ok) and not missing and not not_found),
                pairs=len(pair_ok), pairs_ok=int(n_pairs_ok),
                min_trials_ok=int(min(pair_ok.values())) if pair_ok else 0)


def readable(fly_rows: pd.DataFrame, min_flies: Mapping[str, int] = MIN_READABLE_FLIES) -> dict:
    """The entry's "readable": at least six ORN flies and five dendrite flies readable (`fly_readable`). `fly_rows`:
    stage, fly, readable."""
    by = {s: int(fly_rows[(fly_rows.stage == s)].readable.astype(bool).sum()) for s in STAGES}
    per = {s: bool(by[s] >= int(min_flies[s])) for s in STAGES}
    out = dict(readable_flies=by, min_flies=dict(min_flies), by_stage=per, readable=bool(all(per.values())))
    if 'readable_per_pair' in fly_rows:
        bp = {s: int(fly_rows[(fly_rows.stage == s)].readable_per_pair.astype(bool).sum()) for s in STAGES}
        pp = {s: bool(bp[s] >= int(min_flies[s])) for s in STAGES}
        out.update(readable_flies_per_pair=bp, by_stage_per_pair=pp, readable_per_pair=bool(all(pp.values())))
    return out


def readable_a1(fly_rows: pd.DataFrame, min_flies: Mapping[str, int] = MIN_READABLE_FLIES) -> dict:
    """Amendment a1's "readable": six ORN flies and five dendrite flies read (`fly_a1`'s 'a1_readable'), with the pairs
    read over the pairs per stage."""
    by = {s: int(fly_rows[fly_rows.stage == s].a1_readable.astype(bool).sum()) for s in STAGES}
    per = {s: bool(by[s] >= int(min_flies[s])) for s in STAGES}
    pairs = {s: dict(read=int(fly_rows[fly_rows.stage == s].a1_pairs_read.sum()),
                     of=int(fly_rows[fly_rows.stage == s].a1_pairs.sum())) for s in STAGES}
    rng = {s: [int(fly_rows[fly_rows.stage == s].a1_pairs_read.min()),
               int(fly_rows[fly_rows.stage == s].a1_pairs_read.max())] for s in STAGES if (fly_rows.stage == s).any()}
    return dict(readable_flies=by, flies=dict(fly_rows.groupby('stage').size()), min_flies=dict(min_flies),
                by_stage=per, readable=bool(all(per.values())), pairs=pairs, pairs_read_per_fly=rng,
                rule="a fly's times known to 0.2 s and 100 or more glomerulus-odor pairs with both a1 samples on two "
                     "or more repeats; six ORN and five dendrite flies")


def pooled_bins(samples: pd.DataFrame, bin_s: float = POOL_BIN_S, lo: float = -2.0, hi: float = 6.0) -> pd.DataFrame:
    """The pooled time course's bins (beside): per stage, the number of in-trial samples of every glomerulus and trial
    in each bin of `bin_s` seconds of time after the valve's onset, from the early and late samples' times (counts
    only; no value)."""
    edges_ = np.arange(lo, hi + bin_s / 2, bin_s)
    rows = []
    for s, g in samples.groupby('stage', sort=False):
        for col in ('t_early', 't_late'):
            v = g[col].to_numpy(dtype=float)
            v = v[np.isfinite(v)]
            n, _ = np.histogram(v, edges_)
            rows += [dict(stage=s, sample=col[2:], bin_lo=float(a), bin_hi=float(b), n=int(k))
                     for a, b, k in zip(edges_[:-1], edges_[1:], n)]
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# step 0: the part

def recording_inventory(stage: str, fly: str, rec: str, log=print) -> Tuple[dict, pd.DataFrame]:
    """One recording's row of the inventory and its sample rows (no response value read)."""
    ad, rd = analysis_dir(fly, rec), raw_dir(fly, rec)
    row = dict(stage=stage, fly=fly, recording=rec, analysis_dir=_rel(ad), raw_dir=_rel(rd))
    tr = trace_index(ad / TRACE_FILE)
    row.update(trace_file=_rel(ad / TRACE_FILE), n_volumes=tr['n_rows'], n_rois=tr['n_rois'],
               trace_column_levels='|'.join(map(str, tr['column_levels'])))
    acq = acquisition(rd / 'Experiment.xml')
    row.update({k: v for k, v in acq.items() if k != 'notes'})
    st = stimulus(rd)
    trials = cached_trials(ad)
    cached = cached_bounding(ad)
    row.update(stimulus_file=_rel(st['path']), pre_s=st['pre_s'], pulse_s=st['pulse_s'], post_s=st['post_s'],
               n_trials=len(trials), odors='|'.join(sorted(set(trials.odor.dropna()))),
               off_panel=int(trials.odor.isna().sum()),
               stimulus_order_matches=bool([megamat_odor(o) for o in st['trial_odors'] if o != 'solvent'] ==
                                           list(trials.odor)),
               first_odor_volumes='|'.join(sorted({str(int(x)) for x in trials.first_odor - trials.start})))
    tm = recording_timing(fly, rec, log=log)
    kn = recording_known(acq, tm, cached, len(trials))
    row.update(thorsync=tm['thorsync'], frame_period_sync_s=tm['frame_period_s'],
               frame_period_max_dev_s=tm['frame_period_max_dev_s'], n_valve=len(tm['valve']['onset_s']),
               valve_open_min_s=float(np.min(tm['valve']['open_s'])) if tm['valve']['open_s'] else np.nan,
               valve_open_max_s=float(np.max(tm['valve']['open_s'])) if tm['valve']['open_s'] else np.nan,
               **{f'known_{k}': v for k, v in kn.items()})
    rois = recording_rois(ad)
    row.update(roi_planes_used='|'.join(str(z) for z in sorted(set(rois.z))), rois_not_one_plane=int((rois.z < 0).sum()))
    pt = plane_sample_times(np.asarray(tm['volume_times']), tm['frame_period_s'], acq['planes'], acq['flyback'])
    on = list(tm['valve']['onset_s']) if kn['valve_count'] else [np.nan] * len(trials)
    op = list(tm['valve']['open_s']) if kn['valve_count'] else [np.nan] * len(trials)
    smp = sample_rows(fly, stage, rec, trials, on, op, pt, tm['frame_period_s'], rois)
    smp['known'] = kn['known']
    return row, smp


def part_inventory(log=print) -> dict:
    """Step 0: the inventory tables (no traces, no response values) in results/ and the lock draft's inventory.

    inventory_recordings.csv (one row per recording), inventory_samples.csv (per ROI and trial: plane, the samples'
    times after the valve's onset, counts inside the pulse), inventory_flies.csv (per fly: readable, entries, share,
    failing glomeruli), inventory_bins.csv (the pooled time course's bins: counts) and inventory.json (the summary and
    the verdict)."""
    t0 = time.time()
    odors = list(_D().MEGAMAT_ODORS)
    recs_rows, samples, fly_rows, pair_rows = [], [], [], []
    for stage in STAGES:
        flies = loader_flies(stage)
        if len(flies) != N_LOADER_FLIES[stage]:
            log(f'{stage}: {len(flies)} loader flies, the entry names {N_LOADER_FLIES[stage]}')
        units = loader_units(stage)
        for fly in flies:
            recs = recordings(fly)
            known, smp_f = {}, []
            if not recs:
                log(f'{stage} {fly}: no megamat recording folder')
            for rec in recs:
                try:
                    row, smp = recording_inventory(stage, fly, rec, log=log)
                except Exception as e:  # a recording that cannot be timed is "not readable", named with its reason
                    log(f'{stage} {fly} {rec}: {type(e).__name__}: {e}')
                    row, smp = dict(stage=stage, fly=fly, recording=rec, error=f'{type(e).__name__}: {e}'), None
                recs_rows.append(row)
                known[rec] = bool(row.get('known_known'))
                if smp is not None:
                    smp_f.append(smp)
            sf = pd.concat(smp_f, ignore_index=True) if smp_f else pd.DataFrame(
                columns=['stage', 'fly', 'recording', 'roi', 'plane', 'trial', 'odor', 'n_in_pulse'])
            samples.append(sf)
            fr = fly_readable(sf, units.get(fly, []), odors, known)
            fa = fly_a1(sf, units.get(fly, []), odors, known) if len(sf) else dict(
                a1_pairs=len(units.get(fly, [])) * len(odors), a1_pairs_read=0, a1_glomeruli_read=0,
                a1_glomeruli=len(units.get(fly, [])), a1_trials_both=0, a1_trials=0, a1_times_known=False,
                a1_readable=False, pairs=pd.DataFrame(columns=['unit', 'odor', 'read', 'plane']))
            pair_rows.append(fa.pop('pairs').assign(stage=stage, fly=fly))
            fly_rows.append(dict(stage=stage, fly=fly, recordings='|'.join(recs), n_glomeruli=len(units.get(fly, [])),
                                 readable=fr['readable'], entries=fr['entries'], entries_ok=fr['entries_ok'],
                                 share=fr['share'], readable_per_pair=fr['readable_per_pair'], pairs=fr['pairs'],
                                 pairs_ok=fr['pairs_ok'], min_trials_ok=fr['min_trials_ok'],
                                 failing='|'.join(fr['failing']), missing='|'.join(fr['missing']),
                                 odors_not_found='|'.join(fr['odors_not_found']), **fa))
            log(f"{stage} {fly}: a1 {fa['a1_pairs_read']} of {fa['a1_pairs']} pairs read "
                f"({'read' if fa['a1_readable'] else 'NOT read'}); entry's rule "
                f"{'readable' if fr['readable'] else 'not readable'} ({fr['entries_ok']} of "
                f"{fr['entries']} glomerulus-trials with {N_IN_PULSE} samples in the pulse; failing "
                f"{fr['failing'][:6]}{'...' if len(fr['failing']) > 6 else ''}); per pair {fr['pairs_ok']} of "
                f"{fr['pairs']} glomerulus-odor pairs with a trial that has them")
    rec_df = pd.DataFrame(recs_rows)
    smp_df = pd.concat(samples, ignore_index=True)
    fly_df = pd.DataFrame(fly_rows)
    verdict = readable(fly_df)
    verdict_a1 = readable_a1(fly_df)
    bins = pooled_bins(smp_df[smp_df.odor.isin(odors)])
    cov = a1_coverage(pd.concat(pair_rows, ignore_index=True))
    files = {}
    for name, df in (('inventory_recordings.csv', rec_df), ('inventory_samples.csv', smp_df),
                     ('inventory_flies.csv', fly_df), ('inventory_bins.csv', bins),
                     ('inventory_a1_coverage.csv', cov)):
        files[name] = _rel(_write_csv(df, name))
    summary = summarize_inventory(rec_df, smp_df, fly_df, verdict)
    summary['a1'] = summarize_a1(smp_df, fly_df)
    rec = dict(experiment=EXPERIMENT, step='inventory', script=SCRIPT, files=files, verdict=verdict,
               verdict_a1=verdict_a1, summary=summary,
               open_points=[dict(p) for p in OPEN_POINTS], commits=_commits(), host=_host(), time=_now(),
               seconds=round(time.time() - t0, 1),
               limit=("step 0 read no response value: trace files' schemas only, ROI masks' planes and rows, "
                      "Experiment.xml, stimulus YAML, cached trial frames and ThorSync's clock, Frame Out, scopePin "
                      "and olfDispPin lines"))
    _write_json(results_dir() / 'inventory.json', rec)
    log(f"inventory under a1: flies read {verdict_a1['readable_flies']}, pairs read {verdict_a1['pairs']}: "
        f"{'readable' if verdict_a1['readable'] else 'NOT readable: (z)'}")
    log(f"inventory: readable flies {verdict['readable_flies']} (need {verdict['min_flies']}): "
        f"{'readable' if verdict['readable'] else 'NOT readable: outcome (z)'}; per pair "
        f"{verdict.get('readable_flies_per_pair')}: {'readable' if verdict.get('readable_per_pair') else 'not'}")
    return rec


def summarize_a1(smp_df: pd.DataFrame, fly_df: pd.DataFrame) -> dict:
    """Amendment a1's summary per stage: glomerulus-trials with both samples (the loaders' glomeruli), pairs read and
    their range per fly, the median times of a1's samples on the trials it reads and of the entry's on the trials with
    two inside the pulse, and the share of those entry trials whose early sample comes before 0.5 s."""
    odors = set(_D().MEGAMAT_ODORS)
    out = {}
    for s in STAGES:
        f = fly_df[fly_df.stage == s]
        x = smp_df[(smp_df.stage == s) & smp_df.odor.isin(odors)]
        units = loader_units(s)
        x = x[[r in set(units.get(fl, [])) for fl, r in zip(x.fly, x.roi)]]
        rd, two = x[x.a1_read.astype(bool)], x[x.n_in_pulse >= N_IN_PULSE]

        def med(d, c):
            return float(np.nanmedian(d[c].to_numpy(dtype=float))) if c in d and d[c].notna().any() else None

        out[s] = dict(trials_both=int(x.a1_read.astype(bool).sum()), trials=int(len(x)),
                      pairs_read=int(f.a1_pairs_read.sum()), pairs=int(f.a1_pairs.sum()),
                      pairs_read_per_fly=[int(f.a1_pairs_read.min()), int(f.a1_pairs_read.max())] if len(f) else None,
                      flies_read=int(f.a1_readable.astype(bool).sum()), flies=int(len(f)),
                      median_t_early_a1=med(rd, 'a1_t_early'), median_t_late_a1=med(rd, 'a1_t_late'),
                      median_t_early_entry=med(two, 't_early'), median_t_late_entry=med(two, 't_late'),
                      entry_early_before_0_5=float((two.t_early < A1_EARLY_S[0]).mean()) if len(two) else None)
    return out


def summarize_inventory(rec_df: pd.DataFrame, smp_df: pd.DataFrame, fly_df: pd.DataFrame, verdict: Mapping) -> dict:
    """The inventory's summary for the lock draft and the report: per stage the acquisition settings seen, the
    pulse, the sample times' ranges for the early and late samples, the share of glomerulus-trials with two samples
    in the pulse, the lab's two volumes' agreement and the readable flies."""
    out = {}
    odors = set(_D().MEGAMAT_ODORS)
    for s in STAGES:
        r = rec_df[rec_df.stage == s]
        x = smp_df[(smp_df.stage == s) & smp_df.odor.isin(odors)]
        f = fly_df[fly_df.stage == s]

        def rng(c):
            v = x[c].to_numpy(dtype=float) if c in x else np.array([])
            v = v[np.isfinite(v)]
            return [float(v.min()), float(np.median(v)), float(v.max())] if len(v) else None

        def uniq(c):
            return sorted({str(v) for v in r[c].dropna()}) if c in r else []

        out[s] = dict(
            flies=list(f.fly), readable_flies=[str(v) for v in f.fly[f.readable.astype(bool)]],
            recordings=int(len(r)), recordings_with_error=int(r['error'].notna().sum()) if 'error' in r else 0,
            frame_rate=uniq('frame_rate'), planes=uniq('planes'), flyback=uniq('flyback'),
            volume_period_s=uniq('volume_period_s'), pulse_s=uniq('pulse_s'), pre_s=uniq('pre_s'),
            valve_open_s=[float(r.valve_open_min_s.min()), float(r.valve_open_max_s.max())]
            if 'valve_open_min_s' in r and r.valve_open_min_s.notna().any() else None,
            times_known=int(r.known_known.astype(bool).sum()) if 'known_known' in r else 0,
            t_early=rng('t_early'), t_late=rng('t_late'), late_margin_s=rng('late_margin_s'),
            share_two_in_pulse=float((x.n_in_pulse >= N_IN_PULSE).mean()) if len(x) else None,
            share_whole_frames=float((x.n_whole_frame >= N_IN_PULSE).mean()) if len(x) else None,
            share_lab_volumes=float(x.lab_volumes.astype(bool).mean()) if 'lab_volumes' in x and len(x) else None,
            by_plane={int(z): dict(entries=int(len(g)), two_in_pulse=float((g.n_in_pulse >= N_IN_PULSE).mean()))
                      for z, g in x.groupby('plane')} if len(x) else {})
    out['verdict'] = dict(verdict)
    return out



# ---------------------------------------------------------------------------
# step 0, beside: the odor's arrival at the fly from ThorSync's PID line (a stimulus measurement, read on hal's
# follow-up of 2026-12-21; no imaging response value) and readability re-counted with the pulse timed by the odor

PID_DATASET = 'pid'                     # ThorSync's AI/pid, hong2p's normalized name
PID_BASELINE_S: Tuple[float, float] = (-2.0, -0.1)   # the pre-valve baseline window, s from the valve's rise
PID_SMOOTH_S = 0.010                    # the boxcar the crossings are read on
PID_RISE_WINDOW_S = 1.0                 # the rise's amplitude is read over [valve rise, valve fall + this]
PID_RISE_PCT = 95.0                     # the amplitude: this percentile of the smoothed PID in that window, less the base
PID_FRACTIONS: Tuple[float, ...] = (0.1, 0.5)
PID_MIN_RISE_V = 0.010                  # a rise under 10 mV is flat (the valve's own step into the line is ~1 mV)
PID_SATURATION_V = 4.0                  # the raw PID at or above this in the window: saturated (its ceiling ~4.04 V)
PID_SEARCH_S = 5.0                      # crossings are searched up to this long after the valve's edge
PID_EDGE_S = 0.005                      # a 10 % crossing within this of the valve's rise: a step at the edge, not odor
LAG_FRACTION = 0.5                      # the re-count uses each fly's median lags at this fraction
LAG_COLUMNS: Tuple[str, ...] = ('onset_10', 'onset_50', 'offset_50', 'offset_10')


def boxcar(x: np.ndarray, n: int) -> np.ndarray:
    """The centered running mean of `x` over `n` samples (`n` >= 1; the ends over the samples there are)."""
    x = np.asarray(x, dtype=float)
    n = max(int(n), 1)
    c = np.concatenate([[0.0], np.cumsum(x)])
    i = np.arange(len(x))
    lo, hi = np.clip(i - n // 2, 0, len(x)), np.clip(i - n // 2 + n, 0, len(x))
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)


def pid_pulse(t: np.ndarray, pid: np.ndarray, onset: float, offset: float) -> dict:
    """One valve pulse's PID: the baseline (median over PID_BASELINE_S from the rise) and its noise (the smoothed
    PID's SD there), the rise (the PID_RISE_PCT percentile of the smoothed PID over [rise, fall + PID_RISE_WINDOW_S]
    less the baseline), the raw maximum, and the lags: from the valve's rise to the smoothed PID's first crossing up
    through base + f rise ('onset_10', 'onset_50'), from its fall to the first crossing down through base + f rise
    ('offset_50', 'offset_10'), each searched over PID_SEARCH_S.

    'status': 'ok'; 'flat' (rise under PID_MIN_RISE_V); 'saturated' (raw at or above PID_SATURATION_V in the window);
    'edge' (the 10 % crossing within PID_EDGE_S of the rise: a step at the valve's edge); 'no_baseline'. A lag not
    found (no crossing, or the PID already below the level at the fall: 'offset_note') is NaN."""
    t, pid = np.asarray(t, dtype=float), np.asarray(pid, dtype=float)
    dt = float(np.median(np.diff(t[:1000]))) if len(t) > 1 else np.nan
    out = dict(onset_s=float(onset), offset_s=float(offset), open_s=float(offset - onset),
               **{c: np.nan for c in LAG_COLUMNS}, offset_note='')
    i0, i1 = np.searchsorted(t, [onset + PID_BASELINE_S[0], onset + PID_BASELINE_S[1]])
    j0, j1 = np.searchsorted(t, [onset - 0.5, offset + PID_SEARCH_S])
    if i1 - i0 < 10 or j1 <= j0:
        return dict(out, status='no_baseline', baseline_v=np.nan, noise_v=np.nan, rise_v=np.nan, raw_max_v=np.nan)
    n = int(round(PID_SMOOTH_S / dt))
    ts, s = t[j0:j1], boxcar(pid[j0:j1], n)
    base = float(np.median(pid[i0:i1]))
    noise = float(np.std(boxcar(pid[i0:i1], n)))
    win = (ts >= onset) & (ts <= offset + PID_RISE_WINDOW_S)
    rise = float(np.percentile(s[win], PID_RISE_PCT) - base)
    raw = pid[j0:j1][win]
    out.update(baseline_v=base, noise_v=noise, rise_v=rise, raw_max_v=float(raw.max()))
    if out['raw_max_v'] >= PID_SATURATION_V:
        return dict(out, status='saturated')
    if rise < PID_MIN_RISE_V:
        return dict(out, status='flat')
    up = (ts >= onset) & (ts <= onset + PID_SEARCH_S)
    for f in PID_FRACTIONS:
        k = np.flatnonzero(up & (s >= base + f * rise))
        out[f'onset_{int(round(f * 100))}'] = float(ts[k[0]] - onset) if len(k) else np.nan
    dn = ts >= offset
    for f in PID_FRACTIONS:
        lvl = base + f * rise
        i = int(np.searchsorted(ts, offset))
        if i < len(s) and s[i] <= lvl:
            out['offset_note'] += f'below {int(round(f * 100))} % at the fall; '
            continue
        k = np.flatnonzero(dn & (s <= lvl))
        out[f'offset_{int(round(f * 100))}'] = float(ts[k[0]] - offset) if len(k) else np.nan
    if np.isfinite(out['onset_10']) and out['onset_10'] < PID_EDGE_S:
        return dict(out, status='edge')
    return dict(out, status='ok')


def lag_summary(pulses: pd.DataFrame, by: Sequence[str]) -> pd.DataFrame:
    """Per group of `by`: the pulses, their statuses' counts and, over the 'ok' pulses, each lag's median, minimum
    and maximum and its count."""
    rows = []
    for k, g in pulses.groupby(list(by), sort=True):
        k = k if isinstance(k, tuple) else (k,)
        ok = g[g.status == 'ok']
        r = dict(zip(by, k), n_pulses=int(len(g)), n_ok=int(len(ok)),
                 **{f'n_{s}': int((g.status == s).sum()) for s in ('flat', 'saturated', 'edge', 'no_baseline',
                                                                   'no_pid', 'error')},
                 rise_v_median=float(g.rise_v.median()) if g.rise_v.notna().any() else np.nan,
                 raw_max_v=float(g.raw_max_v.max()) if g.raw_max_v.notna().any() else np.nan)
        for c in LAG_COLUMNS:
            v = ok[c].to_numpy(dtype=float)
            v = v[np.isfinite(v)]
            r.update({f'{c}_median': float(np.median(v)) if len(v) else np.nan,
                      f'{c}_min': float(v.min()) if len(v) else np.nan,
                      f'{c}_max': float(v.max()) if len(v) else np.nan, f'{c}_n': int(len(v))})
        rows.append(r)
    return pd.DataFrame(rows)


def recording_pid(fly: str, rec: str, log=print, refresh: bool = False) -> pd.DataFrame:
    """A recording's pulses read on ThorSync's PID line (`pid_pulse`, cached beside the timing): one row per valve
    pulse of the timing cache, with its trial and odor; 'no_pid' rows where the file has no PID line. Reads the
    clock, the valve line and the PID line only."""
    cp = local_dir('timing') / f"{fly.replace('/', '_')}_{rec}_pid.json"
    if cp.exists() and not refresh:
        return pd.DataFrame(_read_json(cp)['pulses'])
    from hong2p import thor
    tm = recording_timing(fly, rec, log=log)
    sdir = nas_2p() / tm['thorsync'].replace('<2p_data>/', '')
    trials = cached_trials(analysis_dir(fly, rec))
    on, off = list(tm['valve']['onset_s']), list(tm['valve']['offset_s'])
    odors = list(trials.odor) if len(on) == len(trials) else [None] * len(on)
    names = thor.load_thorsync_hdf5(sdir, return_dataset_names_only=True)
    t0 = time.time()
    if not any(str(n).strip('/').lower() == 'ai/pid' for n in names):
        rows = [dict(trial=i, odor=odors[i], onset_s=a, offset_s=b, status='no_pid') for i, (a, b) in
                enumerate(zip(on, off))]
    else:
        df = thor.load_thorsync_hdf5(sdir, datasets=['gctr', 'olf_disp_pin', PID_DATASET])
        t, pid = df['time_s'].to_numpy(), df[PID_DATASET].to_numpy(dtype=float)
        check = valve_pulses(t, df['olf_disp_pin'].to_numpy(), tm['block_s'][0], tm['block_s'][1])
        del df
        if not np.allclose(check.onset_s.to_numpy(), on):
            raise RuntimeError(f'{fly} {rec}: the valve line read with the PID is not the timing cache\'s')
        rows = [dict(trial=i, odor=odors[i], **pid_pulse(t, pid, a, b)) for i, (a, b) in enumerate(zip(on, off))]
        del t, pid
    _write_json(cp, dict(fly=fly, recording=rec, thorsync=tm['thorsync'], pulses=rows, host=_host(), time=_now(),
                         seconds=round(time.time() - t0, 1)))
    p = pd.DataFrame(rows)
    log(f"{fly} {rec}: PID {dict(p.status.value_counts())}, {round(time.time() - t0, 1)} s")
    return p


def fly_lags(pulses: pd.DataFrame, fraction: float = LAG_FRACTION) -> dict:
    """A fly's lags for the re-count: the medians over its 'ok' pulses of the onset and offset lags at `fraction`;
    'measured' False (and no lag) where either has no pulse."""
    ok = pulses[pulses.status == 'ok'] if 'status' in pulses else pulses.iloc[:0]
    f = int(round(fraction * 100))
    a = ok[f'onset_{f}'].dropna() if len(ok) else pd.Series([], dtype=float)
    b = ok[f'offset_{f}'].dropna() if len(ok) else pd.Series([], dtype=float)
    m = bool(len(a) and len(b))
    return dict(measured=m, onset_s=float(a.median()) if m else np.nan, offset_s=float(b.median()) if m else np.nan,
                n_onset=int(len(a)), n_offset=int(len(b)))


def odor_timed(onsets: Sequence[float], open_s: Sequence[float], lag_on: float, lag_off: float
               ) -> Tuple[List[float], List[float]]:
    """The odor's presence at the fly per trial (OPEN_POINTS 'odor_lag'): from the valve's rise plus `lag_on` to its
    fall plus `lag_off`, as (onsets, durations) for `sample_rows`."""
    return ([float(a) + lag_on for a in onsets], [float(b) - lag_on + lag_off for b in open_s])


def recording_rois(ad: Path) -> pd.DataFrame:
    """The recording's ROI masks' planes (`roi_planes`) in the trace file's column order, matched by name."""
    tr = trace_index(ad / TRACE_FILE)
    rois = roi_planes(ad / ROI_FILE)
    if sorted(rois.roi) != sorted(tr['rois']) or rois.roi.duplicated().any():
        raise RuntimeError(f"{ad}: the ROI masks' names are not the trace file's columns")
    return rois.set_index('roi').loc[list(tr['rois'])].reset_index()


def part_odor_lag(log=print, refresh: bool = False) -> dict:
    """Step 0, beside: the PID's lags per pulse, recording and fly (inventory_odor_lag_pulses.csv,
    inventory_odor_lag.csv), and readability re-counted with each fly's pulse timed by the odor's presence at the fly
    (its median lags at LAG_FRACTION; `odor_timed`), strictly and per pair (inventory_samples_odor.csv,
    inventory_flies_odor.csv, inventory_odor.json). The valve-timed inventory is left as it is; a fly whose lags are
    not measured is named and not counted readable."""
    t0 = time.time()
    odors = list(_D().MEGAMAT_ODORS)
    inv = pd.read_csv(results_dir() / 'inventory_recordings.csv')
    pulses, samples, fly_rows, used = [], [], [], {}
    for stage in STAGES:
        units = loader_units(stage)
        for fly in loader_flies(stage):
            recs = recordings(fly)
            fp = []
            for rec in recs:
                try:
                    p = recording_pid(fly, rec, log=log, refresh=refresh)
                except Exception as e:  # named, never guessed
                    log(f'{stage} {fly} {rec}: PID not read: {type(e).__name__}: {e}')
                    p = pd.DataFrame([dict(status='error', error=f'{type(e).__name__}: {e}'[:300])])
                fp.append(p.assign(stage=stage, fly=fly, recording=rec))
            fpul = pd.concat(fp, ignore_index=True)
            pulses.append(fpul)
            lag = fly_lags(fpul)
            used[fly] = dict(stage=stage, **lag)
            known, smp_f = {}, []
            for rec in recs:
                r = inv[(inv.fly == fly) & (inv.recording == rec)]
                known[rec] = bool(len(r) and bool(r.known_known.iloc[0]))
                if not lag['measured']:
                    continue
                ad = analysis_dir(fly, rec)
                acq = acquisition(raw_dir(fly, rec) / 'Experiment.xml')
                tm = recording_timing(fly, rec, log=log)
                trials = cached_trials(ad)
                if len(tm['valve']['onset_s']) != len(trials):
                    continue
                on, op = odor_timed(tm['valve']['onset_s'], tm['valve']['open_s'], lag['onset_s'], lag['offset_s'])
                pt = plane_sample_times(np.asarray(tm['volume_times']), tm['frame_period_s'], acq['planes'],
                                        acq['flyback'])
                smp = sample_rows(fly, stage, rec, trials, on, op, pt, tm['frame_period_s'], recording_rois(ad))
                smp['known'] = known[rec]
                smp_f.append(smp)
            if lag['measured']:
                sf = pd.concat(smp_f, ignore_index=True)
                samples.append(sf)
                fr = fly_readable(sf, units.get(fly, []), odors, known)
            else:
                fr = dict(readable=False, readable_per_pair=False, entries=0, entries_ok=0, share=np.nan, pairs=0,
                          pairs_ok=0, min_trials_ok=0, failing=[], missing=[], odors_not_found=[])
            fly_rows.append(dict(stage=stage, fly=fly, recordings='|'.join(recs), lags_measured=lag['measured'],
                                 lag_onset_s=lag['onset_s'], lag_offset_s=lag['offset_s'],
                                 readable=fr['readable'], entries=fr['entries'], entries_ok=fr['entries_ok'],
                                 share=fr['share'], readable_per_pair=fr['readable_per_pair'], pairs=fr['pairs'],
                                 pairs_ok=fr['pairs_ok'], min_trials_ok=fr['min_trials_ok'],
                                 failing='|'.join(fr['failing']), missing='|'.join(fr['missing'])))
            log(f"{stage} {fly} odor-timed: lags {'measured' if lag['measured'] else 'NOT measured'} (on "
                f"{lag['onset_s']:.3f} s, off {lag['offset_s']:.3f} s); "
                f"{'readable' if fr['readable'] else 'not readable'} ({fr['entries_ok']} of {fr['entries']}); per pair "
                f"{fr['pairs_ok']} of {fr['pairs']}")
    pul = pd.concat(pulses, ignore_index=True)
    fly_df = pd.DataFrame(fly_rows)
    summ = pd.concat([lag_summary(pul, ['stage', 'fly', 'recording']).assign(level='recording'),
                      lag_summary(pul, ['stage', 'fly']).assign(level='fly'),
                      lag_summary(pul, ['stage']).assign(level='stage')], ignore_index=True)
    verdict = readable(fly_df)
    verdict['flies_not_measured'] = {s: [f for f, v in used.items() if v['stage'] == s and not v['measured']]
                                     for s in STAGES}
    files = {}
    for name, df in (('inventory_odor_lag_pulses.csv', pul), ('inventory_odor_lag.csv', summ),
                     ('inventory_flies_odor.csv', fly_df)):
        files[name] = _rel(_write_csv(df, name))
    if samples:
        files['inventory_samples_odor.csv'] = _rel(_write_csv(pd.concat(samples, ignore_index=True),
                                                              'inventory_samples_odor.csv'))
    rec = dict(experiment=EXPERIMENT, step='inventory, odor-timed', script=SCRIPT, files=files, verdict=verdict,
               lags_used=used, statuses=dict(pul.status.value_counts()),
               thresholds=dict(dataset=PID_DATASET, baseline_s=PID_BASELINE_S, smooth_s=PID_SMOOTH_S,
                               rise_window_s=PID_RISE_WINDOW_S, rise_percentile=PID_RISE_PCT,
                               fractions=PID_FRACTIONS, min_rise_v=PID_MIN_RISE_V, saturation_v=PID_SATURATION_V,
                               search_s=PID_SEARCH_S, edge_s=PID_EDGE_S, lag_fraction=LAG_FRACTION),
               commits=_commits(), host=_host(), time=_now(), seconds=round(time.time() - t0, 1),
               limit=("ThorSync's clock, valve and PID lines (a stimulus measurement) and step 0's files; no imaging "
                      "response value"))
    _write_json(results_dir() / 'inventory_odor.json', rec)
    log(f"odor-timed: statuses {rec['statuses']}; readable flies {verdict['readable_flies']}, per pair "
        f"{verdict.get('readable_flies_per_pair')}; not measured {verdict['flies_not_measured']}")
    return rec


# ---------------------------------------------------------------------------
# the gate on the traces: no part below reads a trace until the lock is final

class TracesNotAllowed(PermissionError):
    """A part that reads response values ran before the committed lock allows it."""


def lock_sha(rec: Mapping) -> str:
    """E168's rule: the sha256 of the JSON (sorted keys) without 'sha256', 'time' and 'host'."""
    body = {k: v for k, v in rec.items() if k not in ('sha256', 'time', 'host')}
    return hashlib.sha256(json.dumps(_jsonable(body), sort_keys=True).encode()).hexdigest()


def _committed(path: Path) -> bool:
    """Whether `path` is tracked by this repository's git with no uncommitted change."""
    import subprocess
    r = subprocess.run(['git', 'status', '--porcelain', '--', str(path)], cwd=H.HERE, capture_output=True, text=True)
    t = subprocess.run(['git', 'ls-files', '--error-unmatch', str(path)], cwd=H.HERE, capture_output=True, text=True)
    return r.returncode == 0 and not r.stdout.strip() and t.returncode == 0


def require_traces_allowed(lock: Optional[Mapping] = None) -> dict:
    """The committed lock, final ('status' 'locked', its sha256 its contents', committed and the same bytes as the
    shared copy results/.../lock.json) and with 'traces_allowed' true (Tom's word that the queue may read his megamat
    ORN and PN-dendrite traces, recorded with its words and time). TracesNotAllowed otherwise: part I, step 1 and step
    2's input tables read response values. A lock given as a mapping is checked for its status, sha256 and word
    only."""
    given = lock is not None
    lock = _read_json(LOCK_COPY) if lock is None else dict(lock)
    if lock.get('status') != 'locked':
        raise TracesNotAllowed(f"{LOCK_COPY.name} is a draft (status {lock.get('status')!r}): its open points await a "
                               "planner's ruling, and no response value is read before the lock")
    if lock.get('sha256') != lock_sha(lock):
        raise TracesNotAllowed('the lock\'s sha256 does not match its contents')
    if not given:
        if not _committed(LOCK_COPY):
            raise TracesNotAllowed(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
        shared = results_dir() / LOCK_NAME
        if not shared.exists() or shared.read_bytes() != LOCK_COPY.read_bytes():
            raise TracesNotAllowed(f'{shared} differs from the committed {LOCK_COPY.name}')
    if not (lock.get('traces_allowed') or {}).get('allowed'):
        raise TracesNotAllowed("the lock does not record Tom's word that the queue may read his megamat ORN and "
                               "PN-dendrite traces")
    return lock


# ---------------------------------------------------------------------------
# part I: the identity (the lab's own window on the traces returns the loaders' per-trial tables)

# the loaders' per-trial tables and the window that made each (al_analysis's response_calc_params): the stage
# populations' sources are al_analysis's data/sent_to_remy/2023-10-29 tables, made with the mean over the first two
# volumes (al_analysis switched to sign_preserving_maxabs on 2025-11-12, its 92c30b0); the model's megamat ORN input is
# estimated from pyolfsysm's data/internal/for_dff_to_spiking_fn/ij_certain-roi_stats.p, whose response_calc_params.json
# names sign_preserving_maxabs over two volumes
IDENTITY_TABLES: Dict[str, dict] = {
    'orn_population': dict(stage='orn', source="data/stage_populations/sources/gh146/pebbled_ij_certain-roi_stats.p "
                                               "(al_analysis's sent_to_remy/2023-10-29)", kind='pebbled', stat='mean'),
    'pn_dendrite_population': dict(stage='pn_dendrite', kind='GH146', stat='mean',
                                   source="data/stage_populations/sources/gh146/GH146_ij_certain-roi_stats.p "
                                          "(al_analysis's sent_to_remy/2023-10-29)"),
    'orn_model_input': dict(stage='orn', kind='model_input', stat='maxabs',
                            source="pyolfsysm's data/internal/for_dff_to_spiking_fn/ij_certain-roi_stats.p (megamat)"),
}
IDENTITY_TOL = 1e-6                     # dF/F, absolute: 'exact' (the rulings' identity_tolerance)
NEAR_R = 0.99                           # 'near': Pearson r of 0.99 or more over the fly's entries
NEAR_SLOPE: Tuple[float, float] = (0.95, 1.05)  # and the slope through the origin (ours on theirs) within these
POPULATION_TABLE: Dict[str, str] = {'orn': 'orn_population', 'pn_dendrite': 'pn_dendrite_population'}
READ_TIERS: Tuple[str, ...] = ('exact', 'near')


def trial_dff(F: np.ndarray, bounding: Sequence[Tuple[int, int, int]]) -> List[Tuple[np.ndarray, np.ndarray]]:
    """Each trial's dF/F as al_analysis's delta_f_over_f makes it with the lab's settings (n_volumes_for_baseline None,
    the mean, the last pre-odor volume kept, one baseline per trial): the baseline the mean of the volumes start to
    first_odor - 1; (pre, post), the pre-odor volumes' and the volumes first_odor to end's (F - baseline) / baseline
    (volumes x ROIs)."""
    F = np.asarray(F, dtype=float)
    out = []
    for s, o, e in bounding:
        base = F[s:o].mean(axis=0)
        out.append(((F[s:o] - base) / base, (F[o:e + 1] - base) / base))
    return out


def maxabs(x: np.ndarray) -> np.ndarray:
    """al_analysis's sign_preserving_maxabs on volumes x ROIs: per ROI the value of largest absolute value, the first
    on a tie (pandas' idxmax), NaN where the ROI has none."""
    x = np.asarray(x, dtype=float)
    a = np.where(np.isfinite(x), np.abs(x), -np.inf)
    i = np.argmax(a, axis=0)
    v = np.take_along_axis(x, i[None], axis=0)[0]
    return np.where(np.isfinite(a).any(axis=0) & np.isfinite(v), v, np.nan)


def lab_window(trace: np.ndarray, bounding: Sequence[Tuple[int, int, int]], n_volumes: int = LAB_N_VOLUMES,
               stat: str = 'mean') -> np.ndarray:
    """The lab's own response window (al_analysis's compute_trial_stats on `trial_dff`): per trial and ROI the mean
    ('mean') or the signed largest value ('maxabs') of the first `n_volumes` volumes from the first odor volume:
    trials x ROIs."""
    rows = []
    for _, post in trial_dff(trace, bounding):
        w = post[:n_volumes]
        rows.append(w.mean(axis=0) if stat == 'mean' else maxabs(w))
    return np.vstack(rows)


def repeats_of(odors: Sequence[Optional[str]]) -> List[int]:
    """Each trial's repeat: its place among the recording's trials of the same odor (0, 1, 2), as al_analysis numbers
    them."""
    seen: Dict[str, int] = {}
    out = []
    for o in odors:
        k = str(o)
        out.append(seen.get(k, 0))
        seen[k] = seen.get(k, 0) + 1
    return out


def load_trace(fly: str, rec: str, lock: Optional[Mapping] = None) -> pd.DataFrame:
    """The recording's best-plane traces (volumes x ROIs). Reads response values: refused before the lock allows it
    (`require_traces_allowed`)."""
    require_traces_allowed(lock)
    return pd.read_parquet(analysis_dir(fly, rec) / TRACE_FILE)


def lab_long(fly: str, rec: str, F: pd.DataFrame, trials: pd.DataFrame, bounding: Sequence[Tuple[int, int, int]],
             stat: str) -> pd.DataFrame:
    """The lab's window of one recording as long rows fly, unit (ROI), odor, repeat, value (dF/F); trials off the
    megamat panel left out."""
    W = lab_window(F.to_numpy(dtype=float), bounding, stat=stat)
    reps = repeats_of(list(trials.odor))
    rows = []
    for i, tr in enumerate(trials.itertuples()):
        if tr.odor is None or (isinstance(tr.odor, float) and np.isnan(tr.odor)):
            continue
        rows.append(pd.DataFrame(dict(fly=fly, unit=list(F.columns.astype(str)), odor=tr.odor, repeat=reps[i],
                                      value=W[i])))
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=['fly', 'unit', 'odor', 'repeat',
                                                                                 'value'])


def loader_long(name: str) -> pd.DataFrame:
    """A loader's per-trial table (IDENTITY_TABLES) as long rows fly, unit, odor, repeat, value (dF/F): the stage
    populations' sources by data_prep's `al_trials_long`, the model input's dF/F from pyolfsysm's data (megamat, odor2
    'solvent')."""
    t = IDENTITY_TABLES[name]
    if t['kind'] in ('pebbled', 'GH146'):
        return _D().al_trials_long(t['kind'])
    from pyolfsysm import mb_model as MB
    df = pd.read_pickle(Path(MB.remypaper_dff2spiking_data_dir) / 'ij_certain-roi_stats.p')
    m = df[df.index.get_level_values('panel') == 'megamat']
    if 'odor2' in m.index.names:
        m = m[m.index.get_level_values('odor2') == 'solvent']
    s = m.stack(level=list(range(m.columns.nlevels)), future_stack=True).dropna()
    s.name = 'value'
    s = s.reset_index()
    s['odor'] = [o.split(' @ ')[0] for o in s['odor1']]
    s['fly'] = [_D()._fly_label(a, b) for a, b in zip(s['date'], s['fly_num'])]
    s['unit'] = s['roi'].astype(str)
    return s[s.odor.isin(_D().MEGAMAT_ODORS)][['fly', 'unit', 'odor', 'repeat', 'value']].reset_index(drop=True)


def identity_compare(ours: pd.DataFrame, theirs: pd.DataFrame, tol: float = IDENTITY_TOL) -> dict:
    """The loader's entries against ours (long rows fly, unit, odor, repeat, value): every one of theirs found in ours
    and within `tol`; 'exact' then. Returns the counts, the largest difference, the entries not found (a few) and the
    flies."""
    key = ['fly', 'unit', 'odor', 'repeat']
    m = theirs.merge(ours, on=key, how='left', suffixes=('_theirs', '_ours'))
    found = m.value_ours.notna() & m.value_theirs.notna()
    d = np.abs(m.value_ours[found].to_numpy(dtype=float) - m.value_theirs[found].to_numpy(dtype=float))
    miss = m[~found]
    dmax = float(d.max()) if len(d) else np.nan
    return dict(n_theirs=int(len(theirs)), n_found=int(found.sum()), n_missing=int(len(miss)),
                missing=[f'{r.fly} {r.unit} {r.odor} {r.repeat}' for r in miss.head(10).itertuples()],
                max_abs_diff=dmax, n_over_tol=int((d > tol).sum()), tol=float(tol),
                exact=bool(len(theirs) > 0 and not len(miss) and np.isfinite(dmax) and dmax <= tol))


def identity_tiers(ours: pd.DataFrame, theirs: pd.DataFrame, tol: float = IDENTITY_TOL) -> pd.DataFrame:
    """Per fly of the loader's table, the identity's tier (the rulings' identity_tolerance, fixed before any identity
    is read): 'exact' where every entry of the loader's is found among ours and within `tol`; 'near' where every one is
    found, Pearson r is NEAR_R or more and the slope through the origin of ours on theirs lies in NEAR_SLOPE; 'not
    read' otherwise (an entry not found leaves the fly not read). Rows: fly, n, n_found, max_abs_diff, r, slope,
    tier."""
    key = ['fly', 'unit', 'odor', 'repeat']
    m = theirs.merge(ours, on=key, how='left', suffixes=('_theirs', '_ours'))
    rows = []
    for fly, g in m.groupby('fly', sort=True):
        found = g.value_ours.notna() & g.value_theirs.notna()
        x, y = g.value_theirs[found].to_numpy(dtype=float), g.value_ours[found].to_numpy(dtype=float)
        d = np.abs(y - x)
        r = float(np.corrcoef(x, y)[0, 1]) if len(x) > 2 and x.std() > 0 and y.std() > 0 else np.nan
        slope = float((x * y).sum() / (x * x).sum()) if len(x) and (x * x).sum() > 0 else np.nan
        all_found = bool(found.all() and len(g))
        if all_found and len(d) and float(d.max()) <= tol:
            tier = 'exact'
        elif all_found and np.isfinite(r) and r >= NEAR_R and NEAR_SLOPE[0] <= slope <= NEAR_SLOPE[1]:
            tier = 'near'
        else:
            tier = 'not read'
        rows.append(dict(fly=str(fly), n=int(len(g)), n_found=int(found.sum()),
                         max_abs_diff=float(d.max()) if len(d) else np.nan, r=r, slope=slope, tier=tier))
    return pd.DataFrame(rows, columns=['fly', 'n', 'n_found', 'max_abs_diff', 'r', 'slope', 'tier'])


def identity_z(tiers: Mapping[str, pd.DataFrame], flies_read: Mapping[str, Sequence[str]],
               min_flies: Mapping[str, int] = MIN_READABLE_FLIES) -> dict:
    """(z) by the identity (the rulings' identity_tolerance): the flies read under a1 whose tier on their stage's
    population table is 'exact' or 'near'; (z) where fewer than six ORN or five dendrite flies remain. The model input's
    table gates step 2's input alone."""
    left = {}
    for s in STAGES:
        t = tiers.get(POPULATION_TABLE[s])
        ok = set(t[t.tier.isin(READ_TIERS)].fly) if t is not None and len(t) else set()
        left[s] = sorted(f for f in flies_read.get(s, []) if f in ok)
    per = {s: bool(len(left[s]) >= int(min_flies[s])) for s in STAGES}
    return dict(flies_left=left, by_stage=per, z=not all(per.values()), min_flies=dict(min_flies))


def part_identity(log=print) -> dict:
    """Part I: the lab's window on the traces against the loaders' per-trial tables (IDENTITY_TABLES): per fly and
    table the tier (`identity_tiers`), and (z) from the count of flies left (`identity_z`); identity.json. Refused
    before the lock allows the traces."""
    lock = require_traces_allowed()
    t0 = time.time()
    longs: Dict[Tuple[str, str], List[pd.DataFrame]] = {}
    for stage in STAGES:
        for fly in loader_flies(stage):
            for rec in recordings(fly):
                ad = analysis_dir(fly, rec)
                F = load_trace(fly, rec, lock)
                trials, bounding = cached_trials(ad), cached_bounding(ad)
                for stat in ('mean', 'maxabs'):
                    longs.setdefault((stage, stat), []).append(lab_long(fly, rec, F, trials, bounding, stat))
    out, tiers = {}, {}
    for name, t in IDENTITY_TABLES.items():
        ours = pd.concat(longs[(t['stage'], t['stat'])], ignore_index=True)
        theirs = loader_long(name)
        rec = identity_compare(ours, theirs)
        tiers[name] = identity_tiers(ours, theirs)
        out[name] = dict(rec, stat=t['stat'], source=t['source'], tiers=tiers[name].to_dict(orient='records'))
        log(f"identity {name}: {rec['n_found']} of {rec['n_theirs']} found, largest difference {rec['max_abs_diff']:.3g}"
            f"; tiers {dict(tiers[name].tier.value_counts())}")
    fl = pd.read_csv(results_dir() / 'inventory_flies.csv')
    read_a1 = {s: list(fl[(fl.stage == s) & fl.a1_readable.astype(bool)].fly.astype(str)) for s in STAGES}
    z = identity_z(tiers, read_a1)
    res = dict(lock_sha256=lock.get('sha256'), tables=out, exact=bool(all(v['exact'] for v in out.values())),
               z=z['z'], flies_left=z['flies_left'],
               model_input_flies=sorted(tiers['orn_model_input'].query('tier in @READ_TIERS').fly)
               if len(tiers['orn_model_input']) else [],
               host=_host(), time=_now(), seconds=round(time.time() - t0, 1), commits=_commits())
    _write_json(results_dir() / 'identity.json', res)
    return res


# ---------------------------------------------------------------------------
# step 1: the windows (early and late samples), their noise unit and the readers

CRITERION = 2.0                         # the stage lock's criterion at the ORNs and the dendrites (2.0, strictly above)
KEPT_MADE = 0.84                        # "responders kept is 0.84 or less (half the boutons' fall)"
KEPT_NOT_BEFORE = 0.90                  # "the dendrites keep 0.90 or more of their responders"
HALF_SEED = 0
BOOT_SEED = 0
N_BOOT = 1000
CI = 0.9
N_PLANT_DRAWS = 20
PLANT_NAMED_MIN = 18
PLANT_SEED = 0
PLANT_FORMS: Tuple[str, ...] = ('scaling', 'compression', 'subtraction')
# the planted check's target (OPEN_POINTS_LOCK 'planted_size'): the boutons' responders kept of record (E173's
# part_change_summary.csv, criterion 'stage'), which identity 1 of E179 returns
PLANT_TARGET = 0.6782519427728274
# the flies' intervals of record downstream (E173's part_change_summary.csv, criterion 'stage': late over early and its
# 90 % interval over resampled flies), the step-2 classes' targets
DOWNSTREAM: Dict[str, Dict[str, float]] = {
    'pn_bouton': dict(late_over_early=0.6782519427728274, lo=0.6249540530143217, hi=0.7319847573071634),
    'kc_claw': dict(late_over_early=0.5048988170272599, lo=0.45636379276248984, hi=0.5780048788396354)}
WINDOWS_DATA = 'megamat_orn_pn_windows'


def _E179():
    from experiments import E179_fall_form as E179
    return E179


def sample_windows(trace: np.ndarray, bounding: Sequence[Tuple[int, int, int]], early_volume: np.ndarray,
                   late_volume: np.ndarray) -> Dict[str, np.ndarray]:
    """Per trial and ROI the early and late samples' dF/F (`trial_dff`'s, against the trial's pre-odor mean), from the
    volumes the inventory names (trials x ROIs; -1 for none, NaN then), and the pre-odor volumes' sums of squares
    about each trial's pre-odor mean with their degrees of freedom (per ROI, over the trials), for the noise unit.

    Returns 'early', 'late' (trials x ROIs), 'pre_ss', 'pre_dof' (ROIs)."""
    F = np.asarray(trace, dtype=float)
    ev, lv = np.asarray(early_volume, dtype=int), np.asarray(late_volume, dtype=int)
    n_t, n_r = len(bounding), F.shape[1]
    E, L = np.full((n_t, n_r), np.nan), np.full((n_t, n_r), np.nan)
    ss, dof = np.zeros(n_r), np.zeros(n_r)
    for i, (s, o, e) in enumerate(bounding):
        base = F[s:o].mean(axis=0)
        pre = (F[s:o] - base) / base
        ss += np.nansum((pre - np.nanmean(pre, axis=0)) ** 2, axis=0)
        dof += np.isfinite(pre).sum(axis=0) - 1
        for j in range(n_r):
            if ev[i, j] >= 0:
                E[i, j] = (F[ev[i, j], j] - base[j]) / base[j]
            if lv[i, j] >= 0:
                L[i, j] = (F[lv[i, j], j] - base[j]) / base[j]
    return dict(early=E, late=L, pre_ss=ss, pre_dof=dof)


def noise_sd(pre_ss: np.ndarray, pre_dof: np.ndarray) -> np.ndarray:
    """The noise unit per ROI (OPEN_POINTS_LOCK 'noise_unit'): the single-volume SD of the pre-odor dF/F about each
    trial's pre-odor mean, pooled over the recording's trials (sqrt(ss / dof)); NaN where dof is 0."""
    ss, dof = np.asarray(pre_ss, dtype=float), np.asarray(pre_dof, dtype=float)
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(dof > 0, np.sqrt(ss / dof), np.nan)


def fly_arrays(long: pd.DataFrame, units: Sequence[str], odors: Sequence[str], n_repeats: int = 3) -> dict:
    """One fly's early and late responses in noise units as E179's reader takes them (repeats x units x odors; NaN
    where missing), from long rows unit, odor, repeat, early, late."""
    ui = {u: i for i, u in enumerate(units)}
    oi = {o: i for i, o in enumerate(odors)}
    E = np.full((n_repeats, len(units), len(odors)), np.nan)
    L = np.full_like(E, np.nan)
    x = long[long.unit.isin(list(units)) & long.odor.isin(list(odors)) & (long.repeat < n_repeats)]
    r, u, o = x.repeat.to_numpy(dtype=int), x.unit.map(ui).to_numpy(dtype=int), x.odor.map(oi).to_numpy(dtype=int)
    E[r, u, o] = x.early.to_numpy(dtype=float)
    L[r, u, o] = x.late.to_numpy(dtype=float)
    return dict(early=E, late=L, rois=np.asarray(units))


def boot_draws(n_by_stage: Mapping[str, int], n_boot: int = N_BOOT, seed: int = BOOT_SEED) -> Dict[str, np.ndarray]:
    """Resamples of flies (E173's rule, E179's `boot_draws` for this experiment's stages): one generator,
    default_rng(seed), drawing n_boot x n indices for each stage in STAGES' order."""
    rng = np.random.default_rng(seed)
    return {s: rng.integers(0, int(n_by_stage[s]), size=(n_boot, int(n_by_stage[s]))) for s in STAGES}


def stage_halves(flies: Sequence[str]) -> Dict[str, List[str]]:
    """E136's halves of a stage's flies (E179's `stage_halves`: kcq.population_fit.split_halves(n, 1, 0), the fit half
    first), in the flies' order (sorted)."""
    return _E179().stage_halves(list(flies), HALF_SEED)


def kept(wins: Mapping[str, Mapping[str, np.ndarray]], flies: Sequence[str], draws: Optional[np.ndarray] = None
         ) -> dict:
    """Responders kept late over early (E179's `fly_rate` and `rate_fall`, E173's): per fly the response rate of each
    window's trial means at the criterion, the mean over flies of the late rates over that of the early rates; with
    `draws` (indices into `flies`) its 90 % interval and the flies' own range. NaN where the early rate is 0."""
    E179 = _E179()
    re = np.array([E179.fly_rate(wins[f]['early'], CRITERION) for f in flies], dtype=float)
    rl = np.array([E179.fly_rate(wins[f]['late'], CRITERION) for f in flies], dtype=float)
    if draws is not None and re.mean() > 0:
        return dict(E179.rate_fall(re, rl, draws, CI), rates_early=re.tolist(), rates_late=rl.tolist())
    val = float(rl.mean() / re.mean()) if re.mean() > 0 else np.nan
    return dict(rate_early=float(re.mean()), rate_late=float(rl.mean()), late_over_early=val,
                rates_early=re.tolist(), rates_late=rl.tolist())


def form_reading(wins: Mapping[str, Mapping[str, np.ndarray]], flies: Sequence[str], draws: Optional[np.ndarray],
                 halves: Mapping[str, Sequence[str]]) -> dict:
    """The form index (E179's reader, unchanged: `per_fly_thirds`, `stage_reading`): over the flies with its interval
    over `draws`, on each half, E179's class beside, the three thirds' falls."""
    E179 = _E179()
    sub = {f: wins[f] for f in flies}
    _, thirds = E179.per_fly_thirds(sub, CRITERION)
    return E179.stage_reading(thirds, list(flies), draws, halves)


def odor_pooled(long: pd.DataFrame, odors: Sequence[str]) -> pd.DataFrame:
    """Each odor's late over early on the flies pooled (the rulings' measures, beside; strength by odor by window is
    not read): over every read pair of every fly for the odor (`long`'s pair_read rows; trial means over the read
    repeats, noise units), the share whose early mean is above the criterion and the share whose late one is, late
    over early, and the fly-pairs; beside, the boutons' and claws' strength-by-odor entries late over early (E173's
    part_flies_entries.csv, criterion 'stage', part 'rate': each odor's response rate as a multiple of the panel's mean
    in each window, so their ratio is relative to the window's mean, not a response rate's; `odor_relative` puts this
    stage's ratios in the same terms)."""
    x = long[long.pair_read.astype(bool)]
    tm = x.groupby(['fly', 'unit', 'odor']).agg(early=('early', 'mean'), late=('late', 'mean')).reset_index()
    rows = []
    for o in odors:
        g = tm[tm.odor == o]
        re, rl = (float((g.early > CRITERION).mean()), float((g.late > CRITERION).mean())) if len(g) else (np.nan,
                                                                                                          np.nan)
        rows.append(dict(odor=o, fly_pairs=int(len(g)), flies=int(g.fly.nunique()), rate_early=re, rate_late=rl,
                         late_over_early=(rl / re) if re and np.isfinite(re) and re > 0 else np.nan))
    out = pd.DataFrame(rows)
    p = H.shared_dir() / 'results' / 'E173_stage_windows' / 'part_flies_entries.csv'
    if p.exists():
        e = pd.read_csv(p)
        e = e[(e.criterion == 'stage') & (e.part == 'rate')]
        for st in ('pn_bouton', 'kc_claw'):
            xx = e[e.stage == st].pivot_table(index='odor', columns='window', values='mean')
            if {'early', 'late'} <= set(xx.columns):
                out[f'{st}_late_over_early'] = out.odor.map((xx['late'] / xx['early']).to_dict())
    return out


def pooled_course(samples: pd.DataFrame, bin_s: float = POOL_BIN_S, lo: float = -2.0, hi: float = 6.0) -> pd.DataFrame:
    """The time course pooled over glomeruli by sample time (beside): long rows of samples (stage, set, fly, t, value;
    the rulings' course_and_decay: every sample of every loader glomerulus by its time, set 'all' in noise units and
    set 'responders' each a multiple of its pair's own lab-window response); per stage, set and bin of `bin_s` s, the
    mean over flies of each fly's mean value in the bin, the samples and the flies."""
    edges_ = np.arange(lo, hi + bin_s / 2, bin_s)
    rows = []
    for (st, which), g in samples.groupby(['stage', 'set'], sort=False):
        b = np.digitize(g.t.to_numpy(dtype=float), edges_) - 1
        g = g.assign(bin=b)
        g = g[(g.bin >= 0) & (g.bin < len(edges_) - 1)]
        per = g.groupby(['bin', 'fly']).value.mean().reset_index()
        agg = per.groupby('bin').agg(mean=('value', 'mean'), n_flies=('fly', 'nunique'))
        n = g.groupby('bin').size()
        for k in range(len(edges_) - 1):
            rows.append(dict(stage=st, set=which, bin_lo=float(edges_[k]), bin_hi=float(edges_[k + 1]),
                             mean=float(agg['mean'].get(k, np.nan)), n_flies=int(agg['n_flies'].get(k, 0)),
                             n_samples=int(n.get(k, 0))))
    return pd.DataFrame(rows)


RISE_GUARD_FIRST_S: Tuple[float, float] = (0.5, 0.75)
RISE_GUARD_SECOND_S: Tuple[float, float] = (0.75, 1.25)
RISE_GUARD_MIN = 0.9


def rise_guard(samples: pd.DataFrame) -> dict:
    """The rise guard (the rulings' classes): on the responders' pooled course of one stage (rows fly, t, value, each a
    multiple of its pair's lab-window response), the mean over flies of each fly's mean over RISE_GUARD_FIRST_S and
    over RISE_GUARD_SECOND_S; 'ok' where the first is RISE_GUARD_MIN or more of the second. Where it is not (or cannot
    be read), "not before the calyx" is not given at the stage."""
    def part(lo_hi):
        x = samples[(samples.t >= lo_hi[0]) & (samples.t < lo_hi[1])]
        per = x.groupby('fly').value.mean()
        return per
    a, b = part(RISE_GUARD_FIRST_S), part(RISE_GUARD_SECOND_S)
    flies = sorted(set(a.index) & set(b.index))
    if not flies:
        return dict(first=np.nan, second=np.nan, ratio=np.nan, ok=False, flies=0, status='not read')
    fa, fb = float(a[flies].mean()), float(b[flies].mean())
    ratio = fa / fb if fb > 0 else np.nan
    ok = bool(np.isfinite(ratio) and ratio >= RISE_GUARD_MIN)
    return dict(first=fa, second=fb, ratio=ratio, ok=ok, flies=len(flies), status='read')


def decay_tau(t_after_end: np.ndarray, values: np.ndarray, fit: Tuple[float, float] = (0.0, 3.0),
              bin_s: float = POOL_BIN_S) -> float:
    """The indicator's decay after the odor's end (OPEN_POINTS_LOCK 'decay'): the samples' values (responders, noise
    units) binned by time after the valve's fall (bins of `bin_s` s over `fit`), tau from a least-squares fit through
    the origin of log(binned / the first bin's) on the bins' centers minus the first's, over the bins whose mean is
    positive; NaN where fewer than two such bins or the slope is not negative."""
    t, y = np.asarray(t_after_end, dtype=float), np.asarray(values, dtype=float)
    edges_ = np.arange(fit[0], fit[1] + bin_s / 2, bin_s)
    b = np.digitize(t, edges_) - 1
    c, m = [], []
    for k in range(len(edges_) - 1):
        sel = (b == k) & np.isfinite(y)
        if sel.any():
            c.append((edges_[k] + edges_[k + 1]) / 2)
            m.append(float(y[sel].mean()))
    c, m = np.asarray(c), np.asarray(m)
    if len(m) < 2 or not m[0] > 0:
        return np.nan
    ok = m > 0
    x, z = c[ok] - c[0], np.log(m[ok] / m[0])
    if (x * x).sum() == 0:
        return np.nan
    slope = float((x * z).sum() / (x * x).sum())
    return -1.0 / slope if slope < 0 else np.nan


def carry_share(early: np.ndarray, late: np.ndarray, t_early: np.ndarray, t_late: np.ndarray, tau: float) -> float:
    """How much of the late window the decay of the early response could carry (beside): over the pairs, the mean early
    response times exp(-(t_late - t_early) / tau), over the mean late response."""
    e, l_ = np.asarray(early, dtype=float), np.asarray(late, dtype=float)
    dt = np.asarray(t_late, dtype=float) - np.asarray(t_early, dtype=float)
    ok = np.isfinite(e) & np.isfinite(l_) & np.isfinite(dt)
    if not ok.any() or not np.isfinite(tau) or l_[ok].mean() == 0:
        return np.nan
    return float((e[ok] * np.exp(-dt[ok] / tau)).mean() / l_[ok].mean())


def stage_reading(wins: Mapping[str, Mapping[str, np.ndarray]], long: pd.DataFrame, odors: Sequence[str],
                  draws: Optional[np.ndarray] = None,
                  wins_entry: Optional[Mapping[str, Mapping[str, np.ndarray]]] = None) -> dict:
    """One stage's measures under amendment a1 on all its flies and on each half: responders kept (with its interval
    over `draws`) and the form index (E179's reader), on a1's windows; each odor's late over early on the flies pooled
    (`odor_pooled`); beside, the same two on the entry's windows (`wins_entry`), which turn nothing."""
    flies = sorted(wins)
    halves = stage_halves(flies)
    out = dict(flies=flies, halves=halves, kept=kept(wins, flies, draws),
               kept_halves={h: kept(wins, halves[h])['late_over_early'] for h in halves},
               form=form_reading(wins, flies, draws, halves),
               odors=odor_pooled(long, odors).to_dict(orient='records'))
    out['index_halves'] = dict(out['form']['halves'])
    if wins_entry is not None:
        fe = sorted(wins_entry)
        he = stage_halves(fe)
        out['entry_windows'] = dict(kept=kept(wins_entry, fe),
                                    kept_halves={h: kept(wins_entry, he[h])['late_over_early'] for h in he},
                                    form=form_reading(wins_entry, fe, None, he),
                                    note="the entry's first and second samples inside the pulse, on pairs with two "
                                         "inside on two or more repeats: beside, turns nothing")
    return out


# ---------------------------------------------------------------------------
# step 1: the planted check, through these recordings' sample times and noise

def plant_weight(t: np.ndarray, open_s: np.ndarray) -> np.ndarray:
    """How far into its form a planted response is at sample time t (OPEN_POINTS_LOCK 'planted_time'): t over the
    valve-open time, clipped to [0, 1] (0 at the onset, 1 at the pulse's end)."""
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.clip(np.asarray(t, dtype=float) / np.asarray(open_s, dtype=float), 0.0, 1.0)


def planted_values(x: np.ndarray, form: str, size: float, w: np.ndarray) -> np.ndarray:
    """A planted response at weight w: (1 - w) x + w form(x) (E179's `plant`)."""
    x = np.asarray(x, dtype=float)
    return (1.0 - w) * x + w * _E179().plant(x, form, size)


def planted_fall_timed(truths: Sequence[np.ndarray], w_early: Sequence[np.ndarray], w_late: Sequence[np.ndarray],
                       form: str, size: float, criterion: float = CRITERION) -> float:
    """The overall fall of a planted form at the samples' own times: per fly (truths: units x odors; weights repeats x
    units x odors) over the pairs whose truth is above the criterion, the mean late planted value over the mean early
    one; the mean over flies of the late means over that of the early means."""
    e, l_ = [], []
    for x, we, wl in zip(truths, w_early, w_late):
        x = np.asarray(x, dtype=float)
        m = np.isfinite(x) & (x > criterion)
        if not m.any():
            continue
        xe = planted_values(x[None], form, size, np.asarray(we))
        xl = planted_values(x[None], form, size, np.asarray(wl))
        mm = np.broadcast_to(m, xe.shape) & np.isfinite(xe) & np.isfinite(xl)
        e.append(float(xe[mm].mean()))
        l_.append(float(xl[mm].mean()))
    return float(np.mean(l_) / np.mean(e)) if e else np.nan


def solve_size_timed(truths: Sequence[np.ndarray], w_early: Sequence[np.ndarray], w_late: Sequence[np.ndarray],
                     form: str, target: float, steps: int = 200) -> float:
    """The size at which a form's fall at the samples' own times (`planted_fall_timed`) is `target`, by bisection as
    E179's `solve_size` (a scaling's factor on [0, 1], a compression's K geometrically, a subtraction's d on [0, the
    largest truth]). NaN where the target is out of the form's reach."""
    f = lambda s: planted_fall_timed(truths, w_early, w_late, form, s)
    if form == 'scaling':
        lo, hi, geo, rising = 0.0, 1.0, False, True
    elif form == 'compression':
        lo, hi, geo, rising = 1e-9, 1e12, True, True
    elif form == 'subtraction':
        lo, hi, geo, rising = 0.0, float(max(np.nanmax(np.asarray(x, dtype=float)) for x in truths)), False, False
    else:
        raise ValueError(f'{form=}')
    fl, fh = f(lo), f(hi)
    if not (min(fl, fh) <= target <= max(fl, fh)):
        return np.nan
    for _ in range(steps):
        mid = np.sqrt(lo * hi) if geo else (lo + hi) / 2
        below = f(mid) < target
        lo, hi = ((mid, hi) if below else (lo, mid)) if rising else ((lo, mid) if below else (mid, hi))
    return float(np.sqrt(lo * hi) if geo else (lo + hi) / 2)


def planted_draw(truths: Mapping[str, np.ndarray], w_early: Mapping[str, np.ndarray], w_late: Mapping[str, np.ndarray],
                 form: str, size: float, sd: Mapping[str, float], rng: np.random.Generator) -> Dict[str, dict]:
    """One draw's planted windows per fly (repeats x units x odors): each sample's planted value at its own weight plus
    Gaussian noise at the window's SD (the flies' own single-sample residual, E179's `residual_sd`)."""
    out = {}
    for f, x in truths.items():
        we, wl = np.asarray(w_early[f]), np.asarray(w_late[f])
        ze, zl = rng.standard_normal(we.shape), rng.standard_normal(wl.shape)
        e = planted_values(np.asarray(x)[None], form, size, we) + float(sd['early']) * ze
        l_ = planted_values(np.asarray(x)[None], form, size, wl) + float(sd['late']) * zl
        out[f] = dict(early=e, late=l_)
    return out


def planted_check(stage: str, wins: Mapping[str, Mapping[str, np.ndarray]], w_early: Mapping[str, np.ndarray],
                  w_late: Mapping[str, np.ndarray], target: float = PLANT_TARGET, n_draws: int = N_PLANT_DRAWS,
                  seed: int = PLANT_SEED, draws: Optional[np.ndarray] = None) -> Tuple[pd.DataFrame, dict]:
    """The planted check at one stage (OPEN_POINTS_LOCK 'planted_*'): the flies' own trial-mean early responses as the
    truth, each form at the size whose fall at these samples' times is `target`, through each sample's own time and
    the flies' noise; per form and draw the index, its interval, its halves and E179's class (`form_reading`); a form
    named where its class is the form on PLANT_NAMED_MIN of the draws. Returns (rows, summary: sizes, SDs, named)."""
    E179 = _E179()
    flies = sorted(wins)
    halves = stage_halves(flies)
    truth = {f: E179._nanmean(np.asarray(wins[f]['early'], dtype=float), axis=0) for f in flies}
    sd = {w: E179.residual_sd([wins[f][w] for f in flies]) for w in ('early', 'late')}
    sizes = {form: solve_size_timed([truth[f] for f in flies], [w_early[f] for f in flies],
                                    [w_late[f] for f in flies], form, target) for form in PLANT_FORMS}
    rows = []
    for d in range(n_draws):
        rng = np.random.default_rng([seed, STAGES.index(stage), d])
        for form in PLANT_FORMS:
            if not np.isfinite(sizes[form]):
                continue
            w = planted_draw(truth, w_early, w_late, form, sizes[form], sd, rng)
            rd = form_reading(w, flies, draws, halves)
            rows.append(dict(stage=stage, form=form, draw=d, index=rd['index'], lo=rd['lo'], hi=rd['hi'],
                             half_fit=rd['halves'].get('fit'), half_held=rd['halves'].get('held'),
                             cls=rd['cls']['cls'], named=rd['cls']['cls'] == form,
                             kept=kept(w, flies)['late_over_early']))
    tab = pd.DataFrame(rows)
    named = {form: dict(named_draws=int(tab[tab.form == form].named.sum()) if len(tab) else 0,
                        draws=int((tab.form == form).sum()) if len(tab) else 0) for form in PLANT_FORMS}
    for v in named.values():
        v['named'] = bool(v['draws'] and v['named_draws'] >= PLANT_NAMED_MIN)
    return tab, dict(stage=stage, target=target, sizes=sizes, sd=sd, named=named)


# ---------------------------------------------------------------------------
# step 1: the classes and the letter (pure)

CLASS_WORDS: Dict[str, str] = {
    'made': "made before the calyx at this stage: on both halves the form index over 1, named by its plant, and "
            "responders kept 0.84 or less",
    'not_before': "not before the calyx: on both halves 0.90 or more of the responders kept",
    'other_form': "a fall of another form: on both halves responders kept 0.84 or less, with the index under 1 on "
                  "both, or over 1 on both and not named by its plant",
    'near_tie': "a near-tie: the halves disagree, or responders kept lies between 0.84 and 0.90; named, turns no letter",
    'not_read': "not read: a half's reading is not finite",
}
OUTCOMES: Dict[str, str] = {
    'z': 'Not readable, or the identity fails. It stops.',
    'a': 'The fall and its form are at the PN dendrites.',
    'b': 'They are at the ORN terminals already.',
    'c': 'Not before the calyx.',
    'd': 'A fall of another form before the calyx.',
    'e': 'The window inputs make the fall, or a part of it.',
}
CHANCES: Dict[str, str] = {'z': '1 in 4', 'a': '1 in 4', 'b': '1 in 8', 'c': '1 in 4', 'd': '1 in 4',
                           'e': '1 in 2 if step 2 runs'}


def stage_class(kept_halves: Mapping[str, float], index_halves: Mapping[str, float], named_over_1: bool,
                rise_ok: bool = True, named_under_1: Optional[bool] = None) -> dict:
    """A stage's class under amendment a1 (the rulings' classes), from responders kept and the form index on each half,
    whether the planted check names the subtraction (the form whose index is over 1) and the compression (under 1) at
    the stage, and the rise guard (`rise_guard`): "not before the calyx" is not given where the guard fails (a
    near-tie then); "another form" is written with its case, "a fall before the calyx whose form these samples cannot
    name" where its plant is not named.

    Returns 'cls' (CLASS_WORDS' keys), 'case', 'written' (with "under amendment a1") and the halves' values."""
    k = [float(kept_halves[h]) for h in sorted(kept_halves)]
    ix = [float(index_halves[h]) for h in sorted(index_halves)]
    rec = dict(kept_halves=dict(kept_halves), index_halves=dict(index_halves), named_over_1=bool(named_over_1),
               named_under_1=named_under_1, rise_ok=bool(rise_ok))
    case = None
    if not k or not ix or not all(np.isfinite(k + ix)):
        cls = 'not_read'
    elif all(v <= KEPT_MADE for v in k) and all(v > 1 for v in ix) and named_over_1:
        cls = 'made'
    elif all(v >= KEPT_NOT_BEFORE for v in k):
        cls, case = ('not_before', None) if rise_ok else ('near_tie', 'the rise guard fails')
    elif all(v <= KEPT_MADE for v in k) and all(v < 1 for v in ix):
        cls, case = 'other_form', 'index under 1' + ('' if named_under_1 else ', not named')
    elif all(v <= KEPT_MADE for v in k) and all(v > 1 for v in ix) and not named_over_1:
        cls, case = 'other_form', 'index over 1, not named'
    else:
        cls = 'near_tie'
    words = CLASS_WORDS[cls]
    if cls == 'other_form' and case and case.endswith('not named'):
        words = OTHER_FORM_NOT_NAMED
    if case == 'the rise guard fails':
        words += ' (the rise guard fails: "not before the calyx" is not given)'
    return dict(rec, cls=cls, case=case, written=f'under amendment a1: {words}')


OTHER_FORM_NOT_NAMED = 'a fall before the calyx whose form these samples cannot name'
ENTRY_RULE_WORDS = ("under the entry's own stop rule the entry ended at (z): two samples inside the valve's 3 s on "
                    "every glomerulus-trial in 8 of 9 ORN flies (6 needed) and 0 of 7 dendrite flies (5 needed)")


def outcome(identity_ok: bool, readable_ok: bool, classes: Mapping[str, Mapping],
            step2: Optional[Mapping] = None) -> dict:
    """The letter under amendment a1 (the rulings' letter): (z) where a1's count of flies read or the identity's count
    of flies left falls short; else the dendrites' class gives (a) 'made', (c) 'not_before' or (d) 'other_form'; a
    near-tie or an unread class at the dendrites gives no letter (named); (b) beside where the ORN terminals' class is
    'made'; (e) beside where step 2's class says the window inputs make the fall or a part of it. Every text says
    "under amendment a1", with the entry's (z) beside ('entry_rule')."""
    if not readable_ok or not identity_ok:
        why = 'too few flies read under a1' if not readable_ok else "too few flies left by the identity"
        return dict(letter='z', text=f"Under amendment a1: {OUTCOMES['z']} ({why})", beside=[], why=why,
                    under='amendment a1', entry_rule=ENTRY_RULE_WORDS)
    d = (classes.get('pn_dendrite') or {}).get('cls')
    o = (classes.get('orn') or {}).get('cls')
    letter = {'made': 'a', 'not_before': 'c', 'other_form': 'd'}.get(d)
    beside = []
    if o == 'made':
        beside.append('b')
    if step2 is not None and step2.get('cls') in ('makes', 'part'):
        beside.append('e')
    text = OUTCOMES[letter] if letter else f"no letter: the dendrites' class is {d}"
    if letter == 'd' and (classes.get('pn_dendrite') or {}).get('case', '').endswith('not named'):
        text = f'{text} ({OTHER_FORM_NOT_NAMED})'
    return dict(letter=letter, text=f'Under amendment a1: {text}', beside=beside,
                beside_text=[OUTCOMES[b] for b in beside], dendrites=d, orn=o, under='amendment a1',
                entry_rule=ENTRY_RULE_WORDS)


def follows(letter: Optional[str], beside: Sequence[str], dendrite_falls: bool, orn_falls: bool) -> dict:
    """What step 1's letter opens (the entry's 'What closes'): step 2 runs with (a) or (b); E142's imposed arm beside
    it where the dendrites fall and the ORN terminals do not."""
    run2 = letter == 'a' or 'b' in beside
    return dict(step2=bool(run2), imposed=bool(run2 and dendrite_falls and not orn_falls))


# ---------------------------------------------------------------------------
# step 1: the parts (refused before the lock allows the traces)

# which reading of "two samples in the pulse for every glomerulus" picks the flies step 1 reads (OPEN_POINTS
# 'every_glomerulus', OPEN_POINTS_LOCK 'flies_read'): inventory_flies.csv's 'readable' (strict) or 'readable_per_pair'
READABLE_COLUMN = 'a1_readable'


def read_flies(stage: str, column: Optional[str] = None, identity: Optional[Mapping] = None) -> List[str]:
    """The flies step 1 reads at a stage (the rulings' flies_read): the loader's flies that step 0 reads under a1
    (inventory_flies.csv's `column`, default READABLE_COLUMN) and, once part I has run (identity.json, or `identity`),
    whose identity on the stage's population table is 'exact' or 'near'; sorted."""
    f = pd.read_csv(results_dir() / 'inventory_flies.csv')
    col = READABLE_COLUMN if column is None else column
    flies = sorted(f[(f.stage == stage) & f[col].astype(bool)].fly.astype(str))
    if identity is None and (results_dir() / 'identity.json').exists():
        identity = _read_json(results_dir() / 'identity.json')
    if identity:
        left = set((identity.get('flies_left') or {}).get(stage, []))
        flies = [x for x in flies if x in left]
    return flies


def pair_masks(long: pd.DataFrame) -> pd.DataFrame:
    """Marks a1's reads on long sample rows (fly, unit, odor, repeat, a1_read, entry_two): 'repeat_read' (the repeat
    holds both a1 samples), 'pair_read' (A1_MIN_REPEATS or more of the pair's repeats read), and the entry's beside:
    'entry_pair' (two samples inside the pulse on A1_MIN_REPEATS or more repeats); then a1's values and times are NaN
    in both windows wherever the repeat or the pair is not read, and the entry's wherever its repeat or pair is not."""
    x = long.copy()
    x['repeat_read'] = x.a1_read.astype(bool)
    n = x.groupby(['fly', 'unit', 'odor']).repeat_read.transform('sum')
    x['pair_read'] = n >= A1_MIN_REPEATS
    ok = x.repeat_read & x.pair_read
    for c in ('early', 'late', 'early_dff', 'late_dff', 't_early', 't_late'):
        if c in x:
            x.loc[~ok, c] = np.nan
    e2 = x.entry_two.astype(bool)
    ne = e2.groupby([x.fly, x.unit, x.odor]).transform('sum')
    x['entry_pair'] = ne >= A1_MIN_REPEATS
    eok = e2 & x.entry_pair
    for c in ('entry_early', 'entry_late', 'entry_t_early', 'entry_t_late'):
        if c in x:
            x.loc[~eok, c] = np.nan
    return x


def trial_course(F: np.ndarray, bounding: Sequence[Tuple[int, int, int]], plane_times: np.ndarray,
                 planes: Sequence[int], onsets: Sequence[float]) -> Tuple[np.ndarray, np.ndarray]:
    """Every sample of every ROI on every trial, by its time (the rulings' course_and_decay): per trial, volumes start
    to end, the ROI's plane's time after the valve's rise and its dF/F against the trial's pre-odor mean. Returns
    (t, dff), each trials x volumes-in-trial x ROIs (ragged trials padded with NaN)."""
    F = np.asarray(F, dtype=float)
    z = np.asarray(planes, dtype=int)
    n = max(e - s + 1 for s, _, e in bounding)
    T = np.full((len(bounding), n, F.shape[1]), np.nan)
    V = np.full_like(T, np.nan)
    for i, (s, o, e) in enumerate(bounding):
        base = F[s:o].mean(axis=0)
        vols = np.arange(s, e + 1)
        V[i, :len(vols)] = (F[vols] - base) / base
        T[i, :len(vols)] = plane_times[vols][:, np.where(z >= 0, z, 0)] - float(onsets[i])
        T[i, :len(vols), z < 0] = np.nan
    return T, V


def stage_windows(stage: str, lock: Mapping, inv: Optional[pd.DataFrame] = None) -> dict:
    """A stage's windows from each recording's traces. Reads response values.

    Returns 'wins' (a1's, per fly in noise units, `fly_arrays`, unread repeats and pairs NaN), 'wins_entry' (the
    entry's first and second samples inside the pulse, on pairs with two inside on two or more repeats: beside),
    'long' (sample rows: a1's and the entry's samples in dF/F and noise units, their times, the lab's window, the
    noise SD, the reads, 'responder': the pair's lab-window trial mean above the criterion) and 'course' (every sample
    of every loader glomerulus: stage, fly, unit, odor, t, t_after_end, value_noise, value_rel (a responder's dF/F as
    a multiple of its pair's mean lab-window dF/F), responder)."""
    require_traces_allowed(lock)
    inv = pd.read_csv(results_dir() / 'inventory_samples.csv') if inv is None else inv
    odors = list(_D().MEGAMAT_ODORS)
    units = loader_units(stage)
    wins, wins_entry, longs, courses = {}, {}, [], []
    for fly in read_flies(stage):
        parts, cparts = [], []
        for rec in recordings(fly):
            ad = analysis_dir(fly, rec)
            F = load_trace(fly, rec, lock)
            trials, bounding = cached_trials(ad), cached_bounding(ad)
            iv = inv[(inv.fly == fly) & (inv.recording == rec)]
            rois = list(F.columns.astype(str))
            ri = {r: j for j, r in enumerate(rois)}
            shape = (len(trials), len(rois))
            cols = dict(a1_early_volume=-1, a1_late_volume=-1, early_volume=-1, late_volume=-1)
            vol = {c: np.full(shape, d, dtype=int) for c, d in cols.items()}
            tcols = ('a1_t_early', 'a1_t_late', 't_early', 't_late', 'open_s')
            tim = {c: np.full(shape, np.nan) for c in tcols}
            a1r, two = np.zeros(shape, dtype=bool), np.zeros(shape, dtype=bool)
            for r in iv.itertuples():
                if r.roi not in ri:
                    continue
                j = ri[r.roi]
                for c in cols:
                    v = getattr(r, c)
                    vol[c][r.trial, j] = int(v) if np.isfinite(v) else -1
                for c in tcols:
                    tim[c][r.trial, j] = getattr(r, c)
                a1r[r.trial, j] = bool(r.a1_read)
                two[r.trial, j] = int(r.n_in_pulse) >= N_IN_PULSE
            X = F.to_numpy(dtype=float)
            sw = sample_windows(X, bounding, vol['a1_early_volume'], vol['a1_late_volume'])
            se = sample_windows(X, bounding, vol['early_volume'], vol['late_volume'])
            sd = noise_sd(sw['pre_ss'], sw['pre_dof'])
            lab = lab_window(X, bounding, stat='mean')
            reps = repeats_of(list(trials.odor))
            tm = recording_timing(fly, rec)
            acq = acquisition(raw_dir(fly, rec) / 'Experiment.xml')
            pt = plane_sample_times(np.asarray(tm['volume_times']), tm['frame_period_s'], acq['planes'],
                                    acq['flyback'])
            rz = recording_rois(ad).set_index('roi').z.reindex(rois).fillna(-1).astype(int).to_numpy()
            T, V = trial_course(X, bounding, pt, rz, tm['valve']['onset_s'])
            for i, tr in enumerate(trials.itertuples()):
                if tr.odor is None or (isinstance(tr.odor, float) and np.isnan(tr.odor)):
                    continue
                parts.append(pd.DataFrame(dict(
                    stage=stage, fly=fly, recording=rec, trial=i, unit=rois, odor=tr.odor, repeat=reps[i],
                    early_dff=sw['early'][i], late_dff=sw['late'][i], early=sw['early'][i] / sd,
                    late=sw['late'][i] / sd, t_early=tim['a1_t_early'][i], t_late=tim['a1_t_late'][i],
                    entry_early=se['early'][i] / sd, entry_late=se['late'][i] / sd, entry_t_early=tim['t_early'][i],
                    entry_t_late=tim['t_late'][i], open_s=tim['open_s'][i], a1_read=a1r[i], entry_two=two[i],
                    lab_dff=lab[i], lab=lab[i] / sd, noise_sd=sd)))
                nv = T.shape[1]
                cparts.append(pd.DataFrame(dict(
                    stage=stage, fly=fly, unit=np.tile(rois, nv), odor=tr.odor, t=T[i].ravel(),
                    t_after_end=T[i].ravel() - float(tm['valve']['open_s'][i]), dff=V[i].ravel(),
                    noise_sd=np.tile(sd, nv))))
        long = pd.concat(parts, ignore_index=True)
        long = long[long.unit.isin(units[fly])]
        pair_lab = long.groupby(['unit', 'odor']).agg(lab=('lab', 'mean'), lab_dff=('lab_dff', 'mean'))
        long['responder'] = long.set_index(['unit', 'odor']).index.map(pair_lab.lab.to_dict()).to_numpy() > CRITERION
        long = pair_masks(long)
        course = pd.concat(cparts, ignore_index=True).dropna(subset=['t', 'dff'])
        course = course[course.unit.isin(units[fly])]
        key = course.set_index(['unit', 'odor']).index
        course['responder'] = key.map(pair_lab.lab.to_dict()).to_numpy() > CRITERION
        course['value_noise'] = course.dff / course.noise_sd
        course['value_rel'] = np.where(course.responder, course.dff / key.map(pair_lab.lab_dff.to_dict()).to_numpy(),
                                       np.nan)
        longs.append(long)
        courses.append(course.drop(columns=['dff', 'noise_sd']))
        wins[fly] = fly_arrays(long, units[fly], odors)
        wins_entry[fly] = fly_arrays(long.assign(early=long.entry_early, late=long.entry_late), units[fly], odors)
    return dict(wins=wins, wins_entry=wins_entry, long=pd.concat(longs, ignore_index=True),
                course=pd.concat(courses, ignore_index=True))


def weights_of(long: pd.DataFrame, units: Sequence[str], odors: Sequence[str], n_repeats: int = 3
               ) -> Dict[str, np.ndarray]:
    """The planted check's weights (`plant_weight`) of one fly's a1 samples at their own times and their trials'
    valve-open times (long rows' t_early, t_late, open_s; NaN where a1 reads no sample), as repeats x units x odors."""
    x = long.assign(early=plant_weight(long.t_early, long.open_s), late=plant_weight(long.t_late, long.open_s))
    a = fly_arrays(x, units, odors, n_repeats)
    return dict(early=a['early'], late=a['late'])


def course_sets(course: pd.DataFrame) -> pd.DataFrame:
    """The pooled course's rows (`pooled_course`): set 'all' every sample in noise units, set 'responders' the
    responders' samples as multiples of their pair's lab-window response."""
    a = course.assign(set='all', value=course.value_noise)
    r = course[course.responder.astype(bool)].assign(set='responders', value=lambda d: d.value_rel)
    return pd.concat([a, r], ignore_index=True)[['stage', 'set', 'fly', 't', 'value']]


def part_windows(log=print) -> dict:
    """Step 1's readings under amendment a1: per stage responders kept and the form index on all flies and on each
    half, the entry's windows beside, each odor's late over early on the flies pooled, the rise guard, the decay and
    the carry share (windows.json, windows_odors.csv); the window tables (per fly, glomerulus and odor: a1's trial
    means over read repeats on read pairs, the entry's beside) in data/megamat_orn_pn_windows/; the pooled course
    (windows_course.csv). Refused before the lock allows the traces."""
    lock = require_traces_allowed()
    t0 = time.time()
    odors = list(_D().MEGAMAT_ODORS)
    out, orows, tabs, course_rows = {}, [], [], []
    for stage in STAGES:
        sw = stage_windows(stage, lock)
        wins, long, course = sw['wins'], sw['long'], sw['course']
        draws = boot_draws({s: len(read_flies(s)) for s in STAGES})[stage]
        rd = stage_reading(wins, long, odors, draws, sw['wins_entry'])
        orows += [dict(r, stage=stage) for r in rd.pop('odors')]
        resp = course[course.responder.astype(bool)]
        rd['rise_guard'] = rise_guard(resp.assign(value=resp.value_rel))
        after = resp[(resp.t_after_end >= 0)]
        tau = decay_tau(after.t_after_end.to_numpy(), after.value_rel.to_numpy())
        rr = long[long.pair_read & long.responder]
        rd['decay_tau_s'] = tau
        rd['carry_share'] = carry_share(rr.early, rr.late, rr.t_early, rr.t_late, tau)
        rd['pairs_read'] = int(long[long.pair_read][['fly', 'unit', 'odor']].drop_duplicates().shape[0])
        out[stage] = rd
        g = long.groupby(['fly', 'unit', 'odor'])
        tabs.append(g.agg(early_dff=('early_dff', 'mean'), late_dff=('late_dff', 'mean'), lab_dff=('lab_dff', 'mean'),
                          early=('early', 'mean'), late=('late', 'mean'), lab=('lab', 'mean'),
                          entry_early=('entry_early', 'mean'), entry_late=('entry_late', 'mean'),
                          t_early=('t_early', 'mean'), t_late=('t_late', 'mean'), repeats_read=('early', 'count'),
                          pair_read=('pair_read', 'first'), entry_pair=('entry_pair', 'first'))
                    .reset_index().assign(stage=stage))
        course_rows.append(course_sets(course))
        log(f"{stage} (under a1): kept {rd['kept'].get('late_over_early'):.3f}, halves {rd['kept_halves']}, index "
            f"{rd['form']['index']:.3f}, halves {rd['index_halves']}, rise guard {rd['rise_guard']}")
    dd = H.shared_dir() / 'data' / WINDOWS_DATA
    dd.mkdir(parents=True, exist_ok=True)
    _write_csv(pd.concat(tabs, ignore_index=True), 'window_tables.csv', dd)
    _write_csv(pd.DataFrame(orows), 'windows_odors.csv')
    _write_csv(pooled_course(pd.concat(course_rows, ignore_index=True)), 'windows_course.csv')
    _write_json(results_dir() / 'windows.json', dict(lock_sha256=lock.get('sha256'), under='amendment a1',
                                                     stages=out, host=_host(), time=_now(),
                                                     seconds=round(time.time() - t0, 1), commits=_commits()))
    return out


def part_planted(log=print) -> dict:
    """Step 1's planted check at both stages on a1's samples, read pairs and times (planted.csv,
    planted_summary.json). Refused before the lock allows the traces."""
    lock = require_traces_allowed()
    odors = list(_D().MEGAMAT_ODORS)
    rows, summ = [], {}
    for stage in STAGES:
        sw = stage_windows(stage, lock)
        wins, long = sw['wins'], sw['long']
        units = loader_units(stage)
        we, wl = {}, {}
        for f in wins:
            w = weights_of(long[long.fly == f], units[f], odors)
            we[f], wl[f] = w['early'], w['late']
        draws = boot_draws({s: len(read_flies(s)) for s in STAGES})[stage]
        tab, s = planted_check(stage, wins, we, wl, draws=draws)
        rows.append(tab)
        summ[stage] = s
        log(f"planted {stage}: sizes {s['sizes']}, named {s['named']}")
    _write_csv(pd.concat(rows, ignore_index=True), 'planted.csv')
    _write_json(results_dir() / 'planted_summary.json', dict(lock_sha256=lock.get('sha256'), stages=summ,
                                                             host=_host(), time=_now()))
    return summ


def part_score(log=print) -> dict:
    """The classes and the letter under amendment a1 (classes.json) from identity.json, inventory.json (a1's verdict),
    windows.json (with the rise guard) and planted_summary.json; the entry's (z) beside."""
    lock = require_traces_allowed()
    inv, ident = _read_json(results_dir() / 'inventory.json'), _read_json(results_dir() / 'identity.json')
    win, pl = _read_json(results_dir() / 'windows.json'), _read_json(results_dir() / 'planted_summary.json')
    classes = {}
    for s in STAGES:
        w = win['stages'][s]
        nm = pl['stages'][s]['named']
        classes[s] = stage_class(w['kept_halves'], w['index_halves'], bool(nm['subtraction']['named']),
                                 rise_ok=bool((w.get('rise_guard') or {}).get('ok')),
                                 named_under_1=bool(nm['compression']['named']))
    oc = outcome(not bool(ident.get('z', True)), bool((inv.get('verdict_a1') or {}).get('readable')), classes)
    fall = {s: all(v <= KEPT_MADE for v in win['stages'][s]['kept_halves'].values()) for s in STAGES}
    rec = dict(lock_sha256=lock.get('sha256'), under='amendment a1', classes=classes, outcome=oc,
               entry_rule=ENTRY_RULE_WORDS,
               follows=follows(oc['letter'], oc['beside'], fall['pn_dendrite'], fall['orn']), host=_host(),
               time=_now())
    _write_json(results_dir() / 'classes.json', rec)
    log(f"E196 letter {oc['letter']} {oc['beside']}: {oc['text']}")
    return rec


# ---------------------------------------------------------------------------
# step 2 (gated): the saved models on each window's measured input

BASES: Tuple[str, ...] = ('A1', 'F')            # E195's: the fitted model, the unrefitted family
BASE_WORDS: Dict[str, str] = {'F': 'the unrefitted family (E171\'s base F)',
                              'A1': "the fitted model (E136's A1 at its fitted point, E171's base A1)"}
STEP2_WIRINGS: Tuple[str, ...] = ('real', 'M1')  # the hemibrain's wiring and M1 (Tom, 2026-12-20 10:11)
INPUTS: Tuple[str, ...] = ('record', 'early', 'late')
IMPOSED_BASE = 'A1'
IMPOSED_KEY = 'A1_imposed'                      # the imposed arm's key in step 2's readings and step2.json
E142_ARM = 'a1stage_imposed'                    # E142's amended main arm: the dendrites imposed on A1's own PN stage
IMPOSED_LEAD = ("E142's arm on the windows' dendrite tables, ranked onto A1's own PN rates: a lead beside, which gives "
                "no (e) alone (the rulings' imposed: 59 of the dendrites' 493 pairs are read in no fly and 127 in one)")
READ_CAP = 24
EXIT_RESTART = 75
DEFAULT_MAX_RSS_GB = 16.0


def read_tag(base: str, window: str, wiring: str, imposed: bool = False) -> str:
    """'<base>_<imposed_|><window>_megamat_<wiring>'."""
    return f"{base}_{'imposed_' if imposed else ''}{window}_megamat_{wiring}"


def planned_rows(imposed: bool = False) -> List[dict]:
    """Step 2's reads in order: per wiring and base the identity (the input of record, no hold: must return the base's
    saved run exactly), then the early and the late window's input (8 reads and 4 identities); with `imposed`, E142's
    arm on the fitted model (the record's dendrite table imposed, then the early and the late window's: 6 more)."""
    rows = []
    for w in STEP2_WIRINGS:
        for b in BASES:
            for win in INPUTS:
                rows.append(dict(tag=read_tag(b, win, w), base=b, window=win, wiring=w, panel=PANEL, imposed=False,
                                 kind='identity' if win == 'record' else 'read'))
    if imposed:
        for w in STEP2_WIRINGS:
            for win in INPUTS:
                rows.append(dict(tag=read_tag(IMPOSED_BASE, win, w, True), base=IMPOSED_BASE, window=win, wiring=w,
                                 panel=PANEL, imposed=True, kind='identity' if win == 'record' else 'read'))
    for i, r in enumerate(rows):
        r['order'] = i
    if len(rows) > READ_CAP:
        raise RuntimeError(f'{len(rows)} reads planned, the budget is {READ_CAP}')
    return rows


def record_fly_means(df: pd.DataFrame) -> pd.DataFrame:
    """The model input's dF/F of record (pyolfsysm's for_dff_to_spiking_fn table: trials as rows with 'panel' and
    'odor1' among the index levels, (date, fly_num, roi) columns) averaged as the lab's path averages it
    (`scale_dff_to_est_spike_deltas_using_hallem`: per panel and odor1 the mean over the other rows); long rows fly,
    panel, odor (the abbreviation), odor1, unit, value, NaN dropped."""
    m = df.groupby(['panel', 'odor1'], sort=False).mean()
    s = m.stack(level=list(range(m.columns.nlevels)), future_stack=True).dropna()
    s.name = 'value'
    s = s.reset_index()
    s['odor'] = [str(o).split(' @ ')[0] for o in s['odor1']]
    s['fly'] = [_D()._fly_label(a, b) for a, b in zip(s['date'], s['fly_num'])]
    s['unit'] = s['roi'].astype(str)
    return s[['fly', 'panel', 'odor', 'odor1', 'unit', 'value']]


def record_scales(record: pd.DataFrame, avg_flymax: float) -> pd.Series:
    """Each fly's scale of record (the rulings' input_scale, as drafted): 'to-avg-max', avg_flymax over the largest
    absolute value of the fly's own means of record over every panel (`record_fly_means`' rows), applied unchanged to
    both windows."""
    mx = record.assign(a=record.value.abs()).groupby('fly').a.max()
    return (float(avg_flymax) / mx).rename('scale')


def lab_path(fly_means: pd.DataFrame, scales: Mapping[str, float], coef: float, record_input: pd.DataFrame
             ) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """The lab's path from per-fly dF/F to the model's input (the rulings' input_path): each fly's mean over a pair's
    read repeats (`fly_means`' long rows fly, unit, odor, value) times the fly's scale of record and the dF/F-to-spike
    model's one coefficient (no constant, no separate inhibitory model, as cached), then the mean over the flies that
    read the pair; a pair no fly reads keeps `record_input`'s value (glomeruli x (panel, 'odor @ conc') columns). Flies
    without a scale are left out. Returns (the table in `record_input`'s layout, the pairs with the flies averaged)."""
    x = fly_means.dropna(subset=['value'])
    x = x[x.fly.isin(list(scales))]
    x = x.assign(est=float(coef) * x.fly.map(dict(scales)).astype(float) * x.value)
    m = x.groupby(['unit', 'odor']).agg(est=('est', 'mean'), flies=('fly', 'nunique')).reset_index()
    out = record_input.copy().astype(float)
    col = {str(c[1] if isinstance(c, tuple) else c).split(' @ ')[0]: c for c in out.columns}
    for r in m.itertuples():
        if r.unit in out.index and r.odor in col:
            out.loc[r.unit, col[r.odor]] = r.est
    return out, m


def dff2spiking_model() -> dict:
    """pyolfsysm's cached dF/F-to-spike-delta model (its data's internal/: the choices and the model refitted from its
    saved input): 'avg_flymax' and the one coefficient. Raises where the choices are not 'to-avg-max' with no constant
    and no separate inhibitory model, which `lab_path` assumes."""
    from pyolfsysm import mb_model as MB
    model_dir = Path(MB.data_root) / 'internal'
    ch = MB.read_dff_to_spiking_model_choices(model_dir).to_dict()
    if str(ch.get('scaling_method')) != 'to-avg-max' or str(ch.get('add_constant')) not in ('False', 'false', '0') \
            or str(ch.get('separate_inh_model')) not in ('False', 'false', '0'):
        raise NotImplementedError(f'the cached dF/F-to-spike choices {ch} are not the ones lab_path follows')
    model, inh = MB.load_data_and_refit_dff2spiking_model(model_dir, verbose=False)
    if inh is not None or len(model.params) != 1:
        raise NotImplementedError('the cached dF/F-to-spike model has a constant or a separate inhibitory model')
    return dict(avg_flymax=float(ch['avg_flymax']), coef=float(model.params.iloc[0]), model_dir=_rel(model_dir))


def window_fly_means(wt: pd.DataFrame, stage: str, window: str, flies: Optional[Sequence[str]] = None,
                     unit: str = 'dff') -> pd.DataFrame:
    """A window's per-fly means over the read repeats of the read pairs (step 1's window tables, data/
    megamat_orn_pn_windows/window_tables.csv), long rows fly, unit, odor, value; `unit` 'dff' (dF/F) or 'noise'
    (noise units); `flies` restricts the flies."""
    x = wt[(wt.stage == stage) & wt.pair_read.astype(bool)]
    if flies is not None:
        x = x[x.fly.astype(str).isin(list(flies))]
    c = f'{window}_dff' if unit == 'dff' else window
    return x.assign(fly=x.fly.astype(str), unit=x.unit.astype(str), value=x[c])[['fly', 'unit', 'odor', 'value']]


def window_input(window: str, lock: Optional[Mapping] = None, check: bool = True) -> pd.DataFrame:
    """A megamat ORN input table (the model input's 36 glomeruli x megamat odors) by the lab's own path from the
    window's dF/F (the rulings' input_path, `lab_path`): the ORN flies of step 1's window tables whose identity on the
    model input's table is 'exact' or 'near' (identity.json's model_input_flies), each fly's mean over a pair's read
    repeats, at the fly's scale of record, through the cached dF/F-to-spike model, averaged over the flies that read
    the pair; a pair no fly reads keeps the record's value in both windows. With `check`, the path applied to the
    record's own megamat means first returns the input of record (else RuntimeError). Reads response values: refused
    before the lock allows the traces."""
    lock = require_traces_allowed(lock)
    if window not in ('early', 'late'):
        raise ValueError(f'{window=}')
    from experiments import E134_population_baseline as B
    from pyolfsysm import mb_model as MB
    ident = _read_json(results_dir() / 'identity.json')
    flies = list(ident.get('model_input_flies') or [])
    rec_in = B.panel_input(PANEL)
    record = record_fly_means(pd.read_pickle(Path(MB.remypaper_dff2spiking_data_dir) / 'ij_certain-roi_stats.p'))
    mdl = dff2spiking_model()
    sc = record_scales(record, mdl['avg_flymax'])
    if check:
        own = record[record.panel == PANEL][['fly', 'unit', 'odor', 'value']]
        got, _ = lab_path(own, sc.to_dict(), mdl['coef'], rec_in * np.nan)
        if not np.allclose(got.to_numpy(dtype=float), rec_in.to_numpy(dtype=float), rtol=1e-9, atol=1e-9,
                           equal_nan=False):
            raise RuntimeError("the lab path on the record's own megamat means does not return the input of record")
    wt = pd.read_csv(H.shared_dir() / 'data' / WINDOWS_DATA / 'window_tables.csv')
    fm = window_fly_means(wt, 'orn', window, flies)
    out, _ = lab_path(fm, {f: v for f, v in sc.items() if f in set(flies)}, mdl['coef'], rec_in)
    return out


def window_dendrite_table(window: str, lock: Optional[Mapping] = None) -> pd.DataFrame:
    """The imposed arm's dendrite table for a window (the rulings' imposed: its tables by the same rule; a lead): per
    loader glomerulus and odor the mean over the dendrite flies that read the pair of each fly's mean over its read
    repeats (noise units), a pair no fly reads keeping the record's value in the same unit (the flies' mean of the
    lab's window); glomeruli x odors. Reads response values: refused before the lock allows the traces."""
    require_traces_allowed(lock)
    wt = pd.read_csv(H.shared_dir() / 'data' / WINDOWS_DATA / 'window_tables.csv')
    return dendrite_table(wt, window)


def dendrite_table(wt: pd.DataFrame, window: str) -> pd.DataFrame:
    """`window_dendrite_table`'s rule on window tables `wt` (no gate): the read pairs' flies' mean, the lab window's
    flies' mean where no fly reads a pair; glomeruli x odors."""
    d = wt[wt.stage == 'pn_dendrite']
    rec = d.groupby(['unit', 'odor']).lab.mean().unstack('odor')
    win = window_fly_means(wt, 'pn_dendrite', window, unit='noise').groupby(['unit', 'odor']).value.mean()
    out = rec.copy()
    for (u, o), v in win.items():
        out.loc[u, o] = v
    return out


def _E142():
    from experiments import E142_imposed_calyx_runs as E142
    return E142


def e142_arm():
    """E142's amended main arm on megamat (E142_ARM in its AMENDED_ARMS: the recorded dendrites imposed on A1's own PN
    stage, A1's classed point whole). RuntimeError unless there is exactly one, on A1's PN stage, built as E135's
    'imposed' table."""
    E142 = _E142()
    arms = [a for a in E142.AMENDED_ARMS if a.panel == PANEL and a.name == E142_ARM]
    if len(arms) != 1 or arms[0].pn_stage != 'A1' or arms[0].table != 'imposed':
        raise RuntimeError(f"E142's {E142_ARM} on {PANEL} is not one A1-stage 'imposed' arm: {arms}")
    return arms[0]


def e142_saved(wiring: str):
    """E142's saved run of its main arm on megamat on `wiring` (megamat_a1stage_imposed_<wiring>, held as A1's reads
    were on 2026-11-26), from E142's step-1 folders (outputs/E142_dendrite_bouton_step/step1/, then the archive's
    data/model_outputs/E142_dendrite_bouton_step/step1/). FileNotFoundError if it is in neither."""
    from kcq import stage_readings as R
    E142 = _E142()
    return R.load_step3_run(E142.tag_of(e142_arm(), wiring), dirs=E142.step1_dirs())


def e142_saved_table(tag: str) -> pd.DataFrame:
    """E142's saved table of PN rates of a run (<tag>_pn_table.parquet in its step-1 folders: the clipped table, the
    stage's labels, 'preset' reading). FileNotFoundError if absent."""
    E142 = _E142()
    for d in E142.step1_dirs():
        p = Path(d) / f'{tag}_pn_table.parquet'
        if p.exists():
            return pd.read_parquet(p)
    raise FileNotFoundError(f'{tag}_pn_table.parquet not in {[str(d) for d in E142.step1_dirs()]}')


# The imposed identity's table check: E142's M1 run was made on viki, and its A1 PN rates differ from hal's in the last
# digits (6 entries, at most 1.4e-14 Hz, 2026-12-22); the run's spike counts and responses are still compared exactly.
IMPOSED_TABLE_TOL_HZ = 1e-9


def table_max_abs_diff(a: pd.DataFrame, b: pd.DataFrame) -> float:
    """The largest absolute difference between two tables of PN rates with the same labels (`b` put in `a`'s order;
    NaN against NaN counts 0, NaN against a number inf); nan where their labels differ."""
    if table_differ(a, b) == -1:
        return float('nan')
    a = a.copy()
    b = b.copy()
    for t in (a, b):
        t.index = [str(i) for i in t.index]
        t.columns = [str(c) for c in t.columns]
    x = a.to_numpy(dtype=float)
    y = b.loc[list(a.index), list(a.columns)].to_numpy(dtype=float)
    d = np.where(np.isnan(x) & np.isnan(y), 0.0, np.abs(x - y))
    d = np.where(np.isnan(d), np.inf, d)
    return float(d.max()) if d.size else 0.0


def table_differ(a: pd.DataFrame, b: pd.DataFrame, tol: float = 0.0) -> int:
    """How many entries of two tables of PN rates differ by more than `tol` (labels compared as strings, `b` put in
    `a`'s order; NaN equal to NaN, and unequal to any number), -1 where their labels differ."""
    a = a.copy()
    b = b.copy()
    for t in (a, b):
        t.index = [str(i) for i in t.index]
        t.columns = [str(c) for c in t.columns]
    if set(a.index) != set(b.index) or set(a.columns) != set(b.columns) or a.shape != b.shape:
        return -1
    x = a.to_numpy(dtype=float)
    y = b.loc[list(a.index), list(a.columns)].to_numpy(dtype=float)
    same = (x == y) | (np.isnan(x) & np.isnan(y))
    if tol > 0:
        with np.errstate(invalid='ignore'):
            same = same | (np.abs(x - y) <= tol)
    return int((~same).sum())


def imposed_dendrites(window: str, lock: Optional[Mapping] = None, wt: Optional[pd.DataFrame] = None) -> pd.DataFrame:
    """The dendrite table the imposed arm ranks onto A1's own PN rates, in E135's `dendrite_means` layout (E135's 28
    shared glomeruli, its lock's, x megamat's 17 odors, E135's MEGAMAT_ODORS): 'record' E135's `dendrite_means` in its
    fit units (the flies' mean of the loader's dendrite table in trial-noise units, E142's own table: the identity
    row's); 'early' or 'late' the window's (`window_dendrite_table`, the rulings' imposed: the read pairs' flies' mean
    in single-sample noise units, the record's lab-window value in that unit where no fly reads a pair), or
    `dendrite_table`'s on window tables `wt` (no gate; for tests). RuntimeError where an entry is missing: E135's rank
    for rank needs every entry."""
    E135 = _E142()._e135()
    gl = [str(g) for g in E135.read_lock()['glomeruli']]
    if window == 'record':
        return E135.dendrite_means(E135.FIT_UNITS, gl)
    if window not in ('early', 'late'):
        raise ValueError(f'{window=}')
    t = window_dendrite_table(window, lock) if wt is None else dendrite_table(wt, window)
    t = t.copy()
    t.index = [str(i) for i in t.index]
    t.columns = [str(c) for c in t.columns]
    out = t.reindex(index=gl, columns=list(E135.MEGAMAT_ODORS)).astype(float)
    miss = [(g, o) for g in out.index for o in out.columns if not np.isfinite(out.loc[g, o])]
    if miss:
        raise RuntimeError(f"the {window} window's dendrite table lacks {len(miss)} of E135's entries: {miss[:5]}")
    return out


def imposed_kws(wiring: str, point: Mapping, extra: Mapping) -> dict:
    """A1's model kwargs at a point (`point`: E142's a1_point, coordinates 'z' and normalization 'pn_kws'), assembled as
    E136's `hold_at` assembles them for E142's A1-stage arms (E136's `arm_kws` of A1, then `a1_kws` at the point's
    coordinates, then `extra`, route 1's pn_rates, last), under E142's measure. RuntimeError unless the kwargs carry the
    point's normalization exactly and pn_rates (E142's `run_point1` check)."""
    from experiments import E136_stage_population_fit as F
    E142 = _E142()
    old = F.MEASURE
    F.set_measure(E142.E136_MEASURE)
    try:
        kws = dict(F.arm_kws(IMPOSED_BASE))
        kws.update(F.a1_kws(wiring, PANEL, None, dict(point['z'])))
    finally:
        F.set_measure(old)
    kws.update(dict(extra))
    off = {k: kws.get(k) for k in point['pn_kws'] if float(kws.get(k, np.nan)) != float(point['pn_kws'][k])}
    if off or 'pn_rates' not in kws:
        raise RuntimeError(f"A1's kwargs are not the point's normalization with the table: {off}")
    return kws


def _same_point(a: Mapping, b: Mapping) -> bool:
    """Whether two of E142's a1_point records have the same coordinates and normalization (to 1e-12, relative)."""
    def same(x: Mapping, y: Mapping) -> bool:
        return set(x) == set(y) and all(np.isclose(float(x[k]), float(y[k]), rtol=1e-12, atol=0.0) for k in x)
    return same(a['z'], b['z']) and same(a['pn_kws'], b['pn_kws'])


def run_imposed(row: Mapping, lock: Optional[Mapping] = None) -> dict:
    """A step-2 row of E142's imposed arm (the lock's 'imposed', the rulings' imposed; a lead): E142's main arm on A1's
    own PN stage (`e142_arm`) on the row's wiring at the parameters of E142's saved run there (`e142_saved`: its params
    and params_off, APL on and off; no new hold), on the megamat input of record, its PN stage given the row's dendrite
    table (`imposed_dendrites`: 'record' E135's, 'early' or 'late' the window's) by E142's path (E142's `point_table`
    with the row's dendrites: E135's `arm_table` 'imposed', rank for rank onto A1's own PN rates on the 28 glomeruli,
    clipped; route 1's pn_rates, `arm_input` and `input_columns`; A1's normalization, `imposed_kws`), built and run with
    every stage (E135's `_build` and `_run`, E134's `build_point` and `run_stages`), its PN rates checked against the
    table (E135's `run_pn_check`, strict, and `imposed_run_check`). A1's point is E142's saved run's (RuntimeError where
    E136's classed point of A1, `a1_point`, has moved since). Simulates: refused before the lock allows the traces.

    The identity row (window 'record') must return E142's saved run megamat_a1stage_imposed_<wiring> exactly: its table
    equal entry for entry to E142's saved <tag>_pn_table.parquet within IMPOSED_TABLE_TOL_HZ (checked before any
    simulation; E142's M1 run was made on viki, its rates differ from hal's in the last digits), and both conditions'
    spike counts and responses equal to the saved run's (E142's `_n_differ`, 0 entries); RuntimeError otherwise. A
    window row's table and run differ from E142's by the window's arrangement alone: the table holds A1's own PN rates
    rank for rank in the window's arrangement, so a fall common to every pair of a window does not enter the model, only
    the change of arrangement between the windows (E142's rule, kept)."""
    from experiments.E77_input_screen import frame_sha256
    from experiments import E195_apl_drive_stages as E195
    require_traces_allowed(lock)
    E142 = _E142()
    E135 = E142._e135()
    t0 = time.time()
    base, wiring, window = str(row['base']), str(row['wiring']), str(row['window'])
    if base != IMPOSED_BASE:
        raise ValueError(f"the imposed arm is {IMPOSED_BASE}'s, not {base}'s")
    arm = e142_arm()
    # the saved run and table (parquet) are read before the dendrite tables: an ad-hoc check that read E135's
    # dendrite means first and a parquet file after hung in a futex wait before opening the file (2026-12-22)
    saved = e142_saved(wiring)
    info = dict(saved.info or {})
    pt = dict(info['a1_point'])
    if not _same_point(pt, E142.a1_point()):
        raise RuntimeError(f"A1's classed point is no longer the one of E142's {saved.tag}: {pt['z']}")
    saved_table = e142_saved_table(saved.tag)
    ctx = E142.Step1(f'E196-{_host()}', a1=dict(info['a1']), identity=False, a1pt=pt)
    stage, srec = ctx.stage(arm.panel, wiring, arm.pn_stage)
    den = imposed_dendrites(window, lock)
    table, set_gl, trec = E135.arm_table(E135.Arm(arm.panel, arm.table), stage, den, ctx.glomeruli,
                                         seed=E135.arm_seed(wiring))
    tdiff = table_differ(table, saved_table, tol=IMPOSED_TABLE_TOL_HZ)
    tmax = table_max_abs_diff(table, saved_table)
    if window == 'record' and tdiff != 0:
        raise RuntimeError(f"{row['tag']}: the record's dendrite table does not rebuild E142's table of {saved.tag} "
                           f"({tdiff} entries differ by more than {IMPOSED_TABLE_TOL_HZ:g} Hz)")
    set_od = list(trec['set_odors'])
    kw, _ = E135.arm_input(stage, table, set_gl, 1, set_odors=set_od)
    orn = E135.panel_orn(arm.panel)
    kws = imposed_kws(wiring, pt, dict(pn_rates=E135.input_columns(kw['extra_kws']['pn_rates'], orn)))
    params = {k: float(v) for k, v in info['params'].items()}
    params_off = {k: float(v) for k, v in info['params_off'].items()}
    built = E135._build(arm.panel, wiring, params, None, kws)
    out = E135._run(arm.panel, wiring, built, params, params_off)
    pn = E135.run_pn_check(built, stage, table, set_gl, set_od, tol=E135.ROUTE1_TOL_HZ, strict=True)
    imp = E135.imposed_run_check(table, E135.e134_pn_rates(out['on']), set_gl, set_od)
    differ = {}
    for c in ('on', 'off'):
        d = [E142._n_differ(out[c][k], saved.conditions[c][k]) for k in ('spike_counts', 'responses')]
        differ[c] = -1 if min(d) < 0 else int(sum(d))
    if row['kind'] == 'identity' and any(differ.values()):
        raise RuntimeError(f"{row['tag']}: the record's dendrite table at E142's saved parameters differs from "
                           f"{saved.tag} {differ}")
    clip = trec.get('clip', {})
    rec = dict(e142_run=saved.tag, window=window,
               dendrites=("E135's dendrite_means (the record)" if window == 'record' else
                          f"window_dendrite_table('{window}')"), dendrites_sha256=frame_sha256(den),
               table_sha256=frame_sha256(table), e142_table_sha256=info.get('table_sha256'),
               table_differ_from_e142=tdiff, table_max_abs_diff_from_e142=tmax,
               table_tol_hz=IMPOSED_TABLE_TOL_HZ, set_glomeruli=list(set_gl), set_odors=set_od,
               n_mapped=trec.get('n_mapped'), clip_n_set=clip.get('n_set'), clip_n_clipped=clip.get('n_clipped'),
               clip_named=clip.get('named'), pn_check=pn, imposed_check=imp, a1_point=pt,
               pn_inhadd=srec.get('pn_inhadd'), pn_inhsc=srec.get('pn_inhsc'), port_identity=srec.get('port'))
    return dict(out=out, built=built, params=params, params_off=params_off, start_run=saved, differ_from_start=differ,
                table=table, imposed=rec, seconds=round(time.time() - t0, 1),
                peak_rss_gb=E195.M._e187()._peak_rss_gb())


class _PatchedInput:
    """A context in which E134's `build_family` builds megamat on `orn` where it is given no input (E183's build_with,
    through E191's build_context, then builds the window's input with every other part of E195's read path as it is);
    the base's kwargs (E171's base_kws) keep the input of record."""

    def __init__(self, orn: Optional[pd.DataFrame]):
        self.orn = orn

    def __enter__(self):
        from experiments import E134_population_baseline as B
        self.B, self.orig = B, B.build_family
        if self.orn is None:
            return self
        orig, window_orn = self.orig, self.orn

        def build_family(label, panel, params=None, orn=None, extra_kws=None):
            if orn is None and panel == PANEL:
                orn = window_orn
            return orig(label, panel, params, orn=orn, extra_kws=extra_kws)

        B.build_family = build_family
        return self

    def __exit__(self, *exc):
        self.B.build_family = self.orig
        return False


def run_read(row: Mapping, orn: Optional[pd.DataFrame], lock: Optional[Mapping] = None) -> dict:
    """A step-2 read with no new hold (E195's read path, `hold_and_run_drive`, without its hold): the base's start on
    megamat and the wiring (E195's `start_of`), E191's `build_context` under one APL with the base's four unscaled APL
    weights (E183's `base_weights`) on `orn` (None: the input of record), both conditions run at the start's APL-on
    parameters and its APL-off ones (the start run's, else E161's APL_OFF on them) with every stage saved (E134's
    `run_stages`). An identity row (the input of record) must return the start run's responses and spike counts
    exactly. A row of E142's imposed arm is `run_imposed`'s (on the input of record: `orn` must be None; `lock` passed
    on). Simulates: never run before the gate opens."""
    from experiments import E134_population_baseline as B
    from experiments import E195_apl_drive_stages as E195
    M = E195.M
    if bool(row.get('imposed')):
        if orn is not None:
            raise ValueError(f"{row['tag']}: the imposed arm keeps the ORN input of record")
        return run_imposed(row, lock)
    t0 = time.time()
    base, wiring = str(row['base']), str(row['wiring'])
    with M._family_module():
        p_base, start = E195.start_of(base, wiring, PANEL)
    poff = dict((start.info or {}).get('params_off') or dict(p_base, **M._e161().APL_OFF))
    bw, W = M._e183().base_weights(base, wiring)
    with _PatchedInput(orn):
        built, _, _ = E195.N.build_context(base, wiring, PANEL, p_base, bw, W)
    out = B.run_stages(B.Point(PANEL, 'held', wiring), built, p_base, poff)
    differ = {c: int(B._differ(out[c]['spike_counts'], start.conditions[c]['spike_counts']) +
                     B._differ(out[c]['responses'], start.conditions[c]['responses'])) for c in ('on', 'off')}
    if row['kind'] == 'identity' and any(differ.values()):
        raise RuntimeError(f"{row['tag']}: the input of record with no hold differs from the base's saved run {differ}")
    return dict(out=out, built=built, params=p_base, params_off=poff, start_run=start, differ_from_start=differ,
                seconds=round(time.time() - t0, 1), peak_rss_gb=M._e187()._peak_rss_gb())


def step2_class(model: Mapping[str, Mapping[str, Mapping[str, float]]],
                flies: Mapping[str, Mapping[str, float]] = DOWNSTREAM, base_value: float = 1.0) -> dict:
    """Step 2's class (OPEN_POINTS_LOCK 'step2_class'): `model` per wiring and stage ('pn_bouton', 'kc_claw') the
    model's responders kept late over early ('kept') and its form index ('index'). 'makes' where on both wirings at
    both stages the kept lies inside the flies' interval with the index over 1; 'part' where on both wirings at both
    stages the kept has gone a third of the way or more from the base's own value (`base_value`: 1, the record's input
    in both windows) to the flies'; 'near_tie' where the wirings disagree on either; else 'none'."""
    per = {}
    for w, by in model.items():
        inside, third = [], []
        for st, f in flies.items():
            k, ix = float(by[st]['kept']), float(by[st].get('index', np.nan))
            inside.append(bool(np.isfinite(k) and f['lo'] <= k <= f['hi'] and np.isfinite(ix) and ix > 1))
            gap = base_value - f['late_over_early']
            third.append(bool(np.isfinite(k) and gap != 0 and (base_value - k) / gap >= 1 / 3))
        per[w] = dict(makes=all(inside), part=all(third))
    ws = list(per)
    if ws and all(per[w]['makes'] for w in ws):
        cls = 'makes'
    elif ws and all(per[w]['part'] for w in ws):
        cls = 'part'
    elif len({per[w]['makes'] for w in ws}) > 1 or len({per[w]['part'] for w in ws}) > 1:
        cls = 'near_tie'
    else:
        cls = 'none'
    return dict(cls=cls, per_wiring=per, base_value=base_value)


def combined_run(record, early, late):
    """A saved run whose boutons' and claws' 'early_win' and 'late_win' are the early and late inputs' runs' windows of
    record, beside the record run's own, so that E179's `model_windows` reads the two inputs as the two windows
    unchanged (the curve set on the record's window against the flies; the pre-odor state is the same in the three
    runs, whose inputs differ only during the odor)."""
    import dataclasses
    conds = {}
    for c, st in record.conditions.items():
        st2 = dict(st)
        for s in ('bouton', 'claw'):
            st2[f'{s}_early_win'] = early.conditions[c][f'{s}_win']
            st2[f'{s}_late_win'] = late.conditions[c][f'{s}_win']
        conds[c] = st2
    return dataclasses.replace(record, conditions=conds, info=dict(record.info or {}, e196_inputs=[
        record.tag, early.tag, late.tag]))


def out_root() -> Path:
    return results_dir()


def read_dirs() -> List[Path]:
    if 'local' in DIRS:
        return [local_dir('read')]
    return [local_dir('read'), H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT / 'read']


def reads_table() -> pd.DataFrame:
    fs = sorted(results_dir().glob('reads_*.csv'))
    return pd.concat([pd.read_csv(f) for f in fs], ignore_index=True) if fs else pd.DataFrame(columns=['tag'])


def read_list() -> pd.DataFrame:
    p = results_dir() / 'read_list.csv'
    return pd.read_csv(p) if p.exists() else pd.DataFrame(columns=['tag', 'order'])


def part_plan(log=print, imposed: bool = False) -> pd.DataFrame:
    """Writes read_list.csv from step 1's classes (no simulation): the reads only where classes.json's follows say step
    2 runs, E142's arm only where they say it too. Refused before the lock allows the traces."""
    require_traces_allowed()
    cl = _read_json(results_dir() / 'classes.json')
    fo = cl.get('follows') or {}
    if not fo.get('step2'):
        raise PermissionError(f"step 1's letter does not open step 2 ({cl.get('outcome')})")
    rl = pd.DataFrame(planned_rows(imposed=bool(fo.get('imposed')) or imposed))
    _write_csv(rl, 'read_list.csv')
    log(f'E196 read list: {len(rl)} reads')
    return rl


def part_list(log=print) -> pd.DataFrame:
    """Every listed read with its state (done, claimed, open)."""
    rl = read_list()
    done = set(reads_table()['tag'].astype(str))
    cl = results_dir() / 'claims'
    rl['state'] = ['done' if t in done else 'claimed' if (cl / str(t)).exists() else 'open' for t in rl.tag]
    log(rl[['order', 'tag', 'kind', 'state']].to_string(index=False))
    return rl


def save_read(row: Mapping, rr: Mapping, lane: str, orn: Optional[pd.DataFrame]) -> dict:
    """A read's run in read_dirs (E134's step-3 layout, kcq.stage_readings' save_step3_run; an imposed row's with its
    table of PN rates, E135's `save_point`), its row in reads_<host>_<lane>.csv and its provenance
    (H.model_provenance, and an imposed row's `run_imposed` record) in provenance_read_<host>_<lane>.json."""
    from experiments import E136_stage_population_fit as F
    from kcq import stage_readings as R
    tag = str(row['tag'])
    built = rr['built']
    imposed = bool(row.get('imposed'))
    imp = rr.get('imposed') if imposed else None
    hold = (f"none: the parameters of E142's saved run {rr['start_run'].tag}" if imposed else
            'none: the base\'s saved megamat parameters')
    info = _jsonable(dict(model=str(row['base']), reading='read', experiment=EXPERIMENT, tag=tag, wiring=row['wiring'],
                          panel=PANEL, window=row['window'], imposed=imposed, params=rr['params'],
                          params_off=rr['params_off'], start_run=rr['start_run'].tag, host=_host(), lane=lane,
                          time=_now(), hold=hold, **({'imposed_arm': imp} if imposed else {})))
    if imposed:
        _E142()._e135().save_point(tag, rr['out'], built, info, rr['table'], dirs=read_dirs())
    else:
        R.save_step3_run(tag, rr['out'], built.meta, built.orn, info, read_dirs())
    rec = dict(tag=tag, base=row['base'], window=row['window'], wiring=row['wiring'], kind=row['kind'],
               imposed=imposed, **{f'differ_{c}': v for c, v in rr['differ_from_start'].items()},
               **{f'rate_{c}': float((rr['out'][c]['responses'].to_numpy(dtype=float) > 0.5).mean())
                  for c in ('on', 'off')},
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'], host=_host(), lane=lane, time=_now(),
               input_given=orn is not None,
               **({'table_differ_from_e142': imp['table_differ_from_e142'], 'table_sha256': imp['table_sha256'],
                   'clip_n_clipped': imp['clip_n_clipped']} if imposed else {}),
               **_commits())
    F._append_row(results_dir() / f'reads_{_host()}_{lane}.csv', rec)
    pp = results_dir() / f'provenance_read_{_host()}_{lane}.json'
    prov = _read_json(pp) or dict(part='read', lane=lane, script=SCRIPT, points={})
    prov['points'][tag] = dict(params=rr['params'], params_off=rr['params_off'],
                               model=H.model_provenance(orn_deltas=built.orn),
                               **({'imposed_arm': _jsonable(imp)} if imposed else {}))
    _write_json(pp, prov)
    return rec


def part_read(lane: str, reverse: bool = False, reclaim: bool = False,
              max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, log=print) -> int:
    """A lane of the read list in its order (E195's pattern: claims by mkdir of results/.../claims/<tag>/, skipping what
    is done or claimed elsewhere; `reverse` from the other end; exit EXIT_RESTART once the memory passes `max_rss_gb`
    after a read). The identities of a base and wiring run before its window reads; a failed identity stops the lane
    (outcome (z) for step 2). An imposed row keeps the ORN input of record (its window enters as its dendrite table,
    `run_imposed`). Refused before the lock allows the traces."""
    import gc
    import sys
    from experiments import E134_population_baseline as B
    from experiments import E195_apl_drive_stages as E195
    lock = require_traces_allowed()
    n, tried = 0, set()
    while True:
        rl = read_list().sort_values('order')
        done = set(reads_table()['tag'].astype(str))
        rows = [r for r in rl.to_dict('records') if str(r['tag']) not in done]
        if reverse:
            rows = rows[::-1]
        ready = [r for r in rows if str(r['tag']) not in tried and (r['kind'] == 'identity' or
                 read_tag(r['base'], 'record', r['wiring'], bool(r.get('imposed'))) in done)]
        if not ready:
            break
        row = ready[0]
        tried.add(str(row['tag']))
        if not B.claim(str(row['tag']), lane, reclaim, root=results_dir()):
            log(f"E196 {row['tag']}: claimed by another process, skipped")
            continue
        try:
            orn = (None if row['window'] == 'record' or bool(row.get('imposed')) else
                   window_input(str(row['window']), lock))
            rr = run_read(row, orn, lock)
            out = save_read(row, rr, lane, orn)
            log(f"E196 {row['tag']}: {out['seconds']:.0f} s, rate on {out['rate_on']:.4f} / off {out['rate_off']:.4f}")
            del rr
            gc.collect()
            n += 1
        except BaseException:
            B.release(str(row['tag']), root=results_dir())
            raise
        if max_rss_gb and E195.M.rss_gb() > float(max_rss_gb):
            log(f'E196 lane {lane}: memory above {max_rss_gb} GB: exit {EXIT_RESTART} to be restarted')
            sys.exit(EXIT_RESTART)
    log(f'E196 lane {lane}: {n} reads made, {_now()}')
    return n


def step2_letter(classes: Mapping[str, Mapping]) -> dict:
    """(e) beside (OPEN_POINTS_LOCK 'step2_bases'): where either base's class is 'makes' or 'part', with the bases
    named; a near-tie named; 'cls' the strongest of the bases' classes. Only BASES' classes count (any other key, such
    as IMPOSED_KEY, is left out): the imposed arm's is a lead beside and gives no (e) alone (the rulings' imposed)."""
    order = ('makes', 'part', 'near_tie', 'none')
    classes = {b: c for b, c in classes.items() if b in BASES}
    cls = min((c['cls'] for c in classes.values()), key=order.index) if classes else 'none'
    return dict(cls=cls, bases={b: c['cls'] for b, c in classes.items()},
                e=bool(cls in ('makes', 'part')), named=[b for b, c in classes.items() if c['cls'] == cls])


def imposed_listed() -> bool:
    """Whether the read list holds E142's imposed arm (classes.json's follows opened it, `part_plan`)."""
    rl = read_list()
    return bool('imposed' in rl and rl['imposed'].astype(str).str.lower().isin(['true', '1']).any())


def part_step2(log=print) -> dict:
    """Step 2's reading: per base and wiring, the boutons' and claws' responders kept and form index by E179's
    `model_windows` and `model_index` on `combined_run` of the record, early and late reads; the classes
    (`step2_class`) and (e) (`step2_letter`); where the read list holds E142's imposed arm (`imposed_listed`), the same
    reading of its three reads per wiring (the record's dendrite table, the early and the late window's) and its class
    beside, under 'imposed' (IMPOSED_KEY in step2.csv): a lead, which gives no (e) alone (the rulings' imposed; its base
    value 1, the record's table in both windows). step2.csv and step2.json. Refused before the lock allows the
    traces."""
    from kcq import stage_readings as R
    lock = require_traces_allowed()
    E179 = _E179()
    flies = R.FlyCache()
    arms = [(b, b, False) for b in BASES] + ([(IMPOSED_KEY, IMPOSED_BASE, True)] if imposed_listed() else [])
    rows, model = [], {k: {} for k, _, _ in arms}
    for w in STEP2_WIRINGS:
        wi = E179.WIRINGS.index(w)
        for key, b, imp in arms:
            runs = {win: R.load_step3_run(read_tag(b, win, w, imp), dirs=read_dirs()) for win in INPUTS}
            run = combined_run(runs['record'], runs['early'], runs['late'])
            for st in DOWNSTREAM:
                mw = E179.model_windows(run, st, wi, flies)
                mi = E179.model_index(mw) if mw['regions_same'] else dict(index=np.nan, status='not read')
                model[key].setdefault(w, {})[st] = dict(kept=float(mw['ratio']), index=float(mi['index']))
                rows.append(dict(base=key, imposed=imp, wiring=w, stage=st, early=mw['rate'][E179.EARLY],
                                 late=mw['rate'][E179.LATE], kept=mw['ratio'], index=mi['index'],
                                 status=mi.get('status'), regions_same=mw['regions_same']))
            del runs, run
    classes = {b: step2_class(model[b]) for b in BASES}
    letter = step2_letter(classes)
    lead = (dict(step2_class(model[IMPOSED_KEY]), lead=True, gives_e=False, words=IMPOSED_LEAD,
                 reads=[read_tag(IMPOSED_BASE, win, w, True) for w in STEP2_WIRINGS for win in INPUTS])
            if IMPOSED_KEY in model else None)
    _write_csv(pd.DataFrame(rows), 'step2.csv')
    rec = dict(lock_sha256=lock.get('sha256'), classes=classes, e=letter, imposed=lead, host=_host(), time=_now(),
               commits=_commits())
    _write_json(results_dir() / 'step2.json', rec)
    log(f"E196 step 2: {letter['bases']} ((e) {'beside' if letter['e'] else 'not'})"
        + (f"; the imposed arm (a lead, no (e) alone): {lead['cls']}" if lead else ''))
    return rec


# ---------------------------------------------------------------------------
# the write-up's tables and the archive's parameters (from saved results and runs: no trace read, no simulation)

def windows_dir() -> Path:
    """<shared>/data/megamat_orn_pn_windows/ (step 1's window tables; DIRS['data'] replaces it in tests)."""
    return Path(DIRS['data']) if 'data' in DIRS else H.shared_dir() / 'data' / WINDOWS_DATA


def odor_relative(odors: pd.DataFrame) -> pd.DataFrame:
    """Each odor's late over early in the terms of E173's strength-by-odor entries (`odor_pooled`'s rows, one or more
    stages): per stage the odor's late over early over the stage's ratio of the odors' mean response rates, late over
    early ('stage_ratio_of_means'), which is the odor's rate as a multiple of the odors' mean, late over the same early
    ('relative'); the boutons' and claws' entry ratios beside are in these terms (E173's are means over flies of each
    fly's entries, these the flies pooled)."""
    out = []
    for _, g in odors.groupby('stage', sort=False):
        g = g.copy()
        e, l_ = float(g.rate_early.mean()), float(g.rate_late.mean())
        m = l_ / e if e > 0 else np.nan
        out.append(g.assign(stage_ratio_of_means=m, relative=g.late_over_early / m))
    return pd.concat(out, ignore_index=True) if out else odors.assign(stage_ratio_of_means=np.nan, relative=np.nan)


def odor_agreement(rel: pd.DataFrame) -> dict:
    """Per stage, how the odors' relative late over early (`odor_relative`) follows the boutons' and the claws' entry
    ratios (a description; a single odor's reading is a lead): over the odors with both values, Pearson r (NaN where
    either is constant) and the number on the same side of 1."""
    out = {}
    for st, g in rel.groupby('stage', sort=False):
        d = {}
        for ds in DOWNSTREAM:
            c = f'{ds}_late_over_early'
            if c not in g:
                continue
            x = g[['relative', c]].dropna()
            sd = len(x) > 2 and x.relative.std() > 0 and x[c].std() > 0
            r = float(np.corrcoef(x.relative, x[c])[0, 1]) if sd else np.nan
            d[ds] = dict(n_odors=int(len(x)), pearson_r=r, same_side=int(((x.relative - 1) * (x[c] - 1) > 0).sum()))
        out[str(st)] = d
    return out


def step2_shares(step2: pd.DataFrame, flies: Mapping[str, Mapping[str, float]] = DOWNSTREAM,
                 base_value: float = 1.0) -> pd.DataFrame:
    """step2.csv's rows with the flies' responders kept and its interval at the stage (`flies`), whether the model's
    lies inside it, whether the index is over 1, and the share of the way from the base's own value to the flies'
    ((base_value - kept) / (base_value - the flies'); `step2_class`'s 'a part' asks a third or more)."""
    s = step2.copy()
    s['flies_kept'] = s.stage.map({k: v['late_over_early'] for k, v in flies.items()})
    s['flies_lo'] = s.stage.map({k: v['lo'] for k, v in flies.items()})
    s['flies_hi'] = s.stage.map({k: v['hi'] for k, v in flies.items()})
    s['inside'] = (s.kept >= s.flies_lo) & (s.kept <= s.flies_hi)
    s['index_over_1'] = s['index'] > 1
    s['share'] = (base_value - s.kept) / (base_value - s.flies_kept)
    s['third'] = s.share >= 1 / 3
    return s


def input_summary(read_dir: Path, wiring: str = 'real') -> dict:
    """The inputs step 2 read, from the saved runs (beside): per window the mean of the megamat ORN input table (est.
    spike deltas, glomeruli x odors; the fitted model's read on `wiring`) and its entries that differ from the record's;
    per window the mean of the imposed arm's table of PN rates (Hz), which holds A1's own rates rank for rank."""
    rd = Path(read_dir)
    orn = {w: pd.read_parquet(rd / f"{read_tag('A1', w, wiring)}_orn.parquet") for w in INPUTS}
    rec = orn['record'].to_numpy(dtype=float)
    out = dict(wiring=wiring, orn={w: dict(mean=float(np.nanmean(t.to_numpy(dtype=float))),
                                          differ_from_record=int((~np.isclose(t.to_numpy(dtype=float), rec)).sum()),
                                          entries=int(rec.size)) for w, t in orn.items()})
    m = {w: out['orn'][w]['mean'] for w in INPUTS}
    out['orn_late_over_early_of_means'] = m['late'] / m['early']
    tabs = {w: rd / f"{read_tag(IMPOSED_BASE, w, wiring, True)}_pn_table.parquet" for w in INPUTS}
    if all(p.exists() for p in tabs.values()):
        out['imposed_pn_table_mean_hz'] = {w: float(np.nanmean(pd.read_parquet(p).to_numpy(dtype=float)))
                                           for w, p in tabs.items()}
    return out


def part_writeup(log=print) -> dict:
    """The write-up's tables from step 1's and step 2's results and the saved runs' inputs (no trace read, no
    simulation): writeup_odors.csv (`odor_relative` of windows_odors.csv), writeup_step2.csv (`step2_shares` of
    step2.csv) and writeup.json (`odor_agreement`; per arm the ranges of responders kept, the index and the share over
    the wirings and stages; `input_summary`)."""
    res = results_dir()
    rel = odor_relative(pd.read_csv(res / 'windows_odors.csv'))
    _write_csv(rel, 'writeup_odors.csv')
    sh = step2_shares(pd.read_csv(res / 'step2.csv'))
    _write_csv(sh, 'writeup_step2.csv')
    arms = {}
    for b, g in sh.groupby('base', sort=False):
        arms[str(b)] = {c: [float(g[c].min()), float(g[c].max())] for c in ('kept', 'index', 'share')}
        arms[str(b)].update(inside=int(g.inside.sum()), third=int(g.third.sum()), rows=int(len(g)))
    rec = dict(odors=odor_agreement(rel), step2=arms, inputs=input_summary(local_dir('read')), host=_host(),
               time=_now(), commits=_commits())
    _write_json(res / 'writeup.json', rec)
    log(f"E196 writeup: {len(rel)} odor rows, {len(sh)} step-2 rows; {rec['odors']}")
    return rec


VARIANT_PARAMS: Tuple[str, ...] = ('fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale',
                                   'wKCKC_scale')


def base_kwargs(base: str, wirings: Sequence[str] = STEP2_WIRINGS) -> dict:
    """A base's model kwargs beside the family's in its reads (E171's `base_kws` on megamat, which E183's `build_with`
    passes): A1's PN normalization (pn_inhadd, pn_inhsc), {} for F (the family's, olfsysm's defaults). RuntimeError
    where they differ between the wirings."""
    from experiments import E171_oracle_coresponders_stages as E171
    ks = [dict(E171.base_kws(base, w, PANEL) or {}) for w in wirings]
    if any(k != ks[0] for k in ks[1:]):
        raise RuntimeError(f"{base}'s kwargs differ between the wirings {list(wirings)}: {ks}")
    return _jsonable(ks[0])


def input_words(window: str, imposed: bool, dendrites: Optional[str] = None) -> str:
    """What a read was given (variants.csv's 'input')."""
    if imposed:
        return (f"the megamat ORN input of record; A1's PN stage given {dendrites or 'a dendrite table'}, ranked onto "
                "A1's own PN rates on E135's 28 glomeruli (E142's rule)")
    if window == 'record':
        return "the megamat ORN input of record (E134's panel_input)"
    return (f"the {window} window's megamat ORN input by the lab's path (`window_input`: amendment a1's read pairs of "
            f"data/{WINDOWS_DATA}/window_tables.csv, the record's value where no fly reads a pair)")


def variant_rows(read_dir: Path, reads: pd.DataFrame, rl: pd.DataFrame,
                 kwargs_by_base: Mapping[str, Mapping]) -> pd.DataFrame:
    """One row per saved read (read_dir's <tag>_run.json) for the model-output archive's params.csv: its listed read
    (base, window, wiring, kind, imposed), the saved run whose parameters it used, every parameter as an absolute value
    with APL on and off (off_), the base's PN normalization (`kwargs_by_base`; an imposed read's from its record, which
    must agree), its input and the input table's sha256, its response rates, spike counts' maxima and entries that
    differ from the saved run, and the reads table's host, lane, time and commits. ValueError for a run with no row in
    the reads or the list."""
    from experiments.E77_input_screen import frame_sha256
    rd = Path(read_dir)
    reads = reads.assign(tag=reads.tag.astype(str)).set_index('tag')
    rl = rl.assign(tag=rl.tag.astype(str)).set_index('tag')
    rows, unread = [], []
    for q in sorted(rd.glob('*_run.json')):
        d = json.loads(q.read_text())
        tag = str(d.get('tag') or q.name[:-len('_run.json')])
        if tag not in reads.index or tag not in rl.index:
            unread.append(tag)
            continue
        row, lr = reads.loc[tag], rl.loc[tag]
        base, window, imposed = str(lr['base']), str(lr['window']), bool(d.get('imposed'))
        kw = dict(kwargs_by_base.get(base) or {})
        imp = d.get('imposed_arm') or {}
        if imposed:
            got = dict(pn_inhadd=imp.get('pn_inhadd'), pn_inhsc=imp.get('pn_inhsc'))
            if kw and not all(np.isclose(float(got[k]), float(kw[k]), rtol=1e-12, atol=0) for k in got):
                raise ValueError(f"{tag}: the imposed record's normalization {got} is not {base}'s {kw}")
            kw = got
        p, poff = d['params'], d['params_off']
        orn = rd / f'{tag}_orn.parquet'
        mx = {c: int(np.nanmax(pd.read_parquet(rd / f'{tag}_{f}_spike_counts.parquet').to_numpy(dtype=float)))
              for c, f in (('on', 'on'), ('off', 'acute_off'))}
        r = dict(tag=tag, variant=tag, base=base, model=d.get('model'), step='step2', kind=lr['kind'], window=window,
                 imposed=imposed, panel=d.get('panel', PANEL), wiring=str(lr['wiring']), start=base,
                 start_run=d.get('start_run'), hold=d.get('hold'), subdir='read', reading=d.get('reading', 'read'),
                 input=input_words(window, imposed, imp.get('dendrites')),
                 input_sha256=frame_sha256(pd.read_parquet(orn)) if orn.exists() else None,
                 **{c: float(p[c]) for c in VARIANT_PARAMS}, **{f'off_{c}': float(poff[c]) for c in VARIANT_PARAMS},
                 pn_inhadd=kw.get('pn_inhadd'), pn_inhsc=kw.get('pn_inhsc'),
                 rate_on=float(row['rate_on']), rate_off=float(row['rate_off']), max_count_on=mx['on'],
                 max_count_off=mx['off'], differ_on=int(row['differ_on']), differ_off=int(row['differ_off']))
        if imposed:
            r.update(table_arm='imposed', route=1, pn_stage='A1', dendrites=imp.get('dendrites'),
                     table_sha256=imp.get('table_sha256'), table_differ_from_e142=imp.get('table_differ_from_e142'),
                     clip_n_clipped=imp.get('clip_n_clipped'))
        arm = "E142's imposed arm, " if imposed else ''
        what = 'the identity' if lr['kind'] == 'identity' else f'the {window} window'
        r['kind_words'] = (f"{BASE_WORDS[base]}, {arm}{what}: {r['input']}; at {d.get('start_run')}'s parameters, "
                           "no new hold")
        r.update({k: row.get(k) for k in ('host', 'lane', 'time', 'queue_commit', 'pyolfsysm_commit')})
        rows.append(r)
    if unread:
        raise ValueError(f'{len(unread)} saved runs have no row in the reads or the list: {sorted(unread)[:5]}')
    if not rows:
        raise FileNotFoundError(f'no <tag>_run.json under {rd}')
    return pd.DataFrame(rows)


def provenance_record(variants: pd.DataFrame, kwargs_by_base: Mapping[str, Mapping]) -> dict:
    """provenance.json for the archive: the script, the lock (sha256 before and after Tom's word, his word, amendment
    a1), each part's record (host, time, lock, commits) from its JSON, the bases' kwargs (`bases`, by name, which
    archive_tools/migrate_model_output_params.py reads), the reads' commits, the window tables' sha256, how the inputs
    were made and how to regenerate."""
    res = results_dir()
    lock = _read_json(res / LOCK_NAME)
    parts = {}
    for name in ('inventory.json', 'identity.json', 'windows.json', 'planted_summary.json', 'classes.json',
                 'step2.json', 'writeup.json'):
        rec = _read_json(res / name)
        parts[name] = {k: rec.get(k) for k in ('host', 'time', 'lock_sha256', 'commits', 'seconds') if k in rec}
    wt = windows_dir() / 'window_tables.csv'
    commits = variants[['queue_commit', 'pyolfsysm_commit']].drop_duplicates().to_dict(orient='records')
    return dict(
        experiment=EXPERIMENT, script=SCRIPT, canonical_name=CANONICAL_NAME, entry=ENTRY, spec_note=SPEC_NOTE,
        rulings='notes/E196_rulings.md',
        lock=dict(path=f'results/{EXPERIMENT}/{LOCK_NAME}', copy=f'experiments/{LOCK_COPY.name}',
                  status=lock.get('status'), sha256=lock.get('sha256'),
                  sha256_before_traces=lock.get('sha256_before_traces'), traces_allowed=lock.get('traces_allowed'),
                  amendment_a1=lock.get('amendment_a1')),
        parts=parts, bases={str(b): dict(kw) for b, kw in kwargs_by_base.items()}, base_words=BASE_WORDS,
        reads=dict(n=int(len(variants)), list=f'results/{EXPERIMENT}/read_list.csv', commits=commits,
                   tables=sorted(p.name for p in res.glob('reads_*.csv'))),
        window_tables=dict(path=f'data/{WINDOWS_DATA}/window_tables.csv',
                           sha256=_sha256_file(wt) if wt.exists() else None),
        inputs=dict(record=input_words('record', False), early=input_words('early', False),
                    late=input_words('late', False), imposed=IMPOSED_LEAD, input_path=open_point_lock('input_path'),
                    input_scale=open_point_lock('input_scale'), no_hold=open_point_lock('no_hold')),
        imposed_table_tol_hz=IMPOSED_TABLE_TOL_HZ,
        regenerate=(f"./venv/bin/python -u -m experiments.{EXPERIMENT} --part read --lane <host>-<n> at the read's "
                    "queue_commit (variants.csv), under the lock, after --part plan; the window inputs need step 1's "
                    "window tables and identity.json"),
        written=_now(), host=_host(), **{f'written_{k}': v for k, v in _commits().items()})


def open_point_lock(pid: str) -> str:
    """The reading OPEN_POINTS_LOCK chose for a point."""
    return next(p['chosen'] for p in OPEN_POINTS_LOCK if p['id'] == pid)


def windows_readme(path: Path, windows: Mapping) -> str:
    """The README of data/megamat_orn_pn_windows/ (written by `part_variants`): what window_tables.csv holds, from
    which recordings and commit (windows.json's), its rows and sha256."""
    p = Path(path)
    n = len(pd.read_csv(p)) if p.exists() else 0
    c = windows.get('commits') or {}
    return '\n'.join([
        '# megamat_orn_pn_windows: the megamat ORN terminals and PN dendrites by window (E196)', '',
        f"Written by {SCRIPT} (`--part windows`, step 1) on {windows.get('host')} at {windows.get('time')}, queue "
        f"{c.get('queue_commit', '?')[:7]}; this README by `--part variants`. Read from Tom's own megamat recordings "
        "(Tom/2p_data/analysis_intermediates/<date>/<fly>/megamat*/best_plane_traces.parquet and the cached trial "
        "frames), with his word of 2026-12-22 about 16:53 (results/E196_input_pulse_windows/lock.json, traces_allowed). "
        'No trace or movie is copied: one row per fly, glomerulus and odor.', '',
        f"`window_tables.csv`: {n} rows, sha256 {_sha256_file(p) if p.exists() else '?'}.", '',
        "- `stage`: `orn` (the ORN terminals, pebbled > GCaMP6f; the 8 flies left by the identity) or `pn_dendrite` "
        "(the PN dendrites, GH146 > GCaMP6f; 7 flies). `fly` is `<date>/<fly_num>` as the loaders' tables name it, "
        "`unit` the glomerulus (the loader's ROI name), `odor` the megamat abbreviation (all at 10^-3).",
        "- `early_dff`, `late_dff`: amendment a1's samples, each one volume's sample of the glomerulus's plane, dF/F "
        "against the trial's pre-odor mean, the mean over the pair's read repeats. Early: frame mid-time 0.5 <= t < "
        "1.25 s after the valve's rise. Late: t >= 2.0 s with the whole frame before the valve's fall. Empty where the "
        "pair is not read.",
        "- `early`, `late`: the same in noise units (each ROI's single-volume SD of the pre-odor dF/F about each "
        "trial's pre-odor mean, pooled over the recording's trials). A response is above 2.",
        "- `lab_dff`, `lab`: the lab's response window (the mean of the first two volumes from the first odor volume, "
        "against the pre-odor mean), over all repeats, in dF/F and in the same noise units.",
        "- `entry_early`, `entry_late`: the entry's first and second samples inside the valve's 3 s (noise units), on "
        "pairs with two inside on two or more repeats; beside, they turn nothing.",
        "- `t_early`, `t_late`: the a1 samples' mean times (s after the valve's rise).",
        "- `repeats_read`: the repeats that hold both a1 samples on a read pair; `pair_read`: a1's rule, two or more "
        "such repeats; `entry_pair`: the entry's rule beside.", '',
        "Each row holds a pair's mean over its read repeats, not each repeat's value. Responders kept can be read back "
        "from it; E179's form index cannot, since its folds take one repeat for a pair's strength and the others for "
        "its response.", '',
        "Hard to defend, as the entry named it: a window's dF/F is read as that window's firing, through an indicator "
        "that carries signal forward. Step 2 turns the ORN rows into the model's input by the lab's path "
        "(`window_input`), and the dendrite rows into the imposed arm's tables (`window_dendrite_table`).", ''])


def part_variants(log=print) -> pd.DataFrame:
    """The model-output archive's parameters of every saved read (no trace read, no simulation): variants.csv
    (`variant_rows` on outputs/<EXPERIMENT>/read/ with the reads tables, the read list and each base's kwargs,
    `base_kwargs`) and provenance.json (`provenance_record`) in results/<EXPERIMENT>/, and the window tables' README
    in data/megamat_orn_pn_windows/ (`windows_readme`)."""
    rl, reads = read_list(), reads_table()
    kw = {b: base_kwargs(b) for b in sorted(set(rl.base.astype(str)))}
    df = variant_rows(local_dir('read'), reads, rl, kw)
    _write_csv(df, 'variants.csv')
    _write_json(results_dir() / 'provenance.json', provenance_record(df, kw))
    dd = windows_dir()
    if (dd / 'window_tables.csv').exists():
        (dd / 'README.md').write_text(windows_readme(dd / 'window_tables.csv', _read_json(results_dir() /
                                                                                          'windows.json')))
    log(f'E196 variants: {len(df)} reads, variants.csv and provenance.json ({_now()})')
    return df


# ---------------------------------------------------------------------------
# the lock (a draft until a planner rules on its open points and Tom allows the traces)

OPEN_POINTS_LOCK: Tuple[dict, ...] = (
    dict(id='identity_tables',
         point="Part I: 'the lab's own window applied to the traces returns the loaders' per-trial tables'",
         chosen=("three tables: the ORN population's and the dendrites' sources (al_analysis's sent_to_remy/2023-10-29 "
                 "pebbled and GH146 tables, made with the mean of the first two volumes, before al_analysis's switch "
                 "to sign_preserving_maxabs on 2025-11-12) and the model input's dF/F (pyolfsysm's "
                 "for_dff_to_spiking_fn table, sign_preserving_maxabs over two volumes, as its response_calc_params "
                 "say); each by `lab_window` on best_plane_traces.parquet with the cached trial frames"),
         why=("the stage populations read the 2023-10-29 tables and the model input the other; the traces on the NAS "
              "were extracted again in 2026 (their files are dated 2026-07-23 and 2026-08-16), so an ROI drawn "
              "again since 2023 would show here")),
    dict(id='identity_tolerance',
         point="'within a tolerance fixed in the lock'",
         chosen=("every entry of each loader's table found among the lab's window's (fly, glomerulus, odor, repeat) "
                 "and within 1e-6 dF/F of it"),
         why="the tables hold float values of the same computation; a looser tolerance would hide a changed ROI"),
    dict(id='noise_unit',
         point="the unit of the early and late samples (E179's reader reads baseline-noise units at the criterion 2.0)",
         chosen=("each ROI's single-volume SD of the pre-odor dF/F about each trial's pre-odor mean, pooled over the "
                 "recording's trials (`noise_sd`), in both windows: E173's 'one pre-odor level and one noise unit in "
                 "every window'; the criterion the stage lock's 2.0; beside, the stage populations' trial-noise SD "
                 "(robust_trial_sd of the lab's window)"),
         why=("a single sample's noise is that of one volume; the stage lock's unit is the trial noise of a "
              "two-volume mean, which a single sample would exceed")),
    dict(id='windows',
         point="'early' and 'late' at the ORN terminals and the dendrites",
         chosen=("the first and the second sample inside the pulse of each glomerulus and trial (the inventory's "
                 "early_volume and late_volume), so that a glomerulus's early time lies anywhere in 0 to 1.5 s and "
                 "its late time 1.5 s later; the boutons' and claws' windows are 0.5 to 1 s and 2 to 3 s"),
         why=("the entry's definition; the recordings run continuously, so the onset falls at a different place in "
              "the volume on every trial, and each pair's two samples are 1.5 s apart wherever they fall")),
    dict(id='flies_read',
         point="which flies step 1 reads",
         chosen=("the loader's flies that step 0 finds readable, under the reading of 'every glomerulus' that the "
                 "planner rules (the strict one by default, READABLE_COLUMN); the halves and the resampled flies are "
                 "of those; under the per-pair reading a glomerulus's trials with one sample in the pulse are left "
                 "out of both windows"),
         why="the entry's readable flies; a fly that is not readable has samples that cannot be timed in the pulse"),
    dict(id='halves',
         point="'the halves of the ORN flies and of the dendrite flies'",
         chosen=("E136's halves (kcq.population_fit.split_halves(n, 1, 0), E179's `stage_halves`) of each stage's "
                 "flies read, in sorted order: with all of them, the ORNs' 4 and 5, the dendrites' 3 and 4"),
         why="E179's and E173's halves"),
    dict(id='resampling',
         point="the intervals over resampled flies",
         chosen=("1000 resamples of flies with replacement, numpy default_rng(0): the ORNs' 1000 x 9 draws, then the "
                 "dendrites' 1000 x 7 (E179's rule); the 90 % interval the 5th and 95th percentiles"),
         why="E173's and E179's rule; the classes rest on the halves, the intervals go beside"),
    dict(id='classes',
         point="the classes' edges",
         chosen=("'made' where on both halves the index is over 1 (strictly), responders kept is 0.84 or less, and the "
                 "planted check names the subtraction (the form whose index is over 1) at the stage; 'not before' "
                 "where both halves keep 0.90 or more; 'another form' where both halves keep 0.84 or less with the "
                 "index under 1 on both, or over 1 on both and the subtraction not named; otherwise a near-tie "
                 "(kept between 0.84 and 0.90 on a half, or the halves on different sides)"),
         why="the entry's classes, read on the halves as it says; a near-tie is named and turns no letter"),
    dict(id='letter',
         point="'the first of (z), (a), (c), (d) that applies; (b) and (e) beside'",
         chosen=("(z) where the recordings are not readable or an identity is not exact; else the dendrites' class "
                 "gives (a), (c) or (d); a near-tie at the dendrites gives no letter and is named; (b) beside where the "
                 "ORN terminals' class is 'made'; (e) beside from step 2's class"),
         why="the entry's order; the letters (a), (c) and (d) are the dendrites' classes"),
    dict(id='planted_time',
         point="'E179's planted scaling, compression and subtraction, through these recordings' own noise and sample "
               "times'",
         chosen=("each pair's planted response at a sample's time t is (1 - w) x + w form(x), with x the flies' "
                 "trial-mean early response and w = t over the valve-open time, clipped to [0, 1]: the form grows "
                 "through the pulse, and each sample is planted at its own time; Gaussian noise at the flies' own "
                 "single-sample residual SD of each window (E179's residual_sd); no saturating curve (E179's (f) "
                 "reading); 20 draws, default_rng([0, stage, draw]); a form named on 18 of 20"),
         why=("the samples fall anywhere in the pulse, so a plant that ignored their times would overstate what two "
              "samples 1.5 s apart can tell; the indicator's rise is not modelled (no measurement of it is read)")),
    dict(id='planted_size',
         point="the planted forms' size",
         chosen=("each form's size solved so that its fall at these samples' times (the mean over flies of the late "
                 "over the early planted values, pairs above the criterion) is the boutons' responders kept of "
                 "record, 0.678 (E173); beside, again at each stage's own fall once read (E179's planted_own)"),
         why="the stage's own fall is not known before the lock; the boutons' is the fall the classes compare with"),
    dict(id='course_and_decay',
         point="the pooled time course and 'the indicator's decay taken from the samples after the odor ends'",
         chosen=("the course: per stage the mean over flies of each fly's mean sample (noise units) in bins of 0.25 s "
                 "after the valve's onset, for all pairs and for the responders (a pair whose lab-window trial mean "
                 "is above 2.0); the decay: tau from a fit through the origin of log(binned mean / first bin's) over "
                 "0 to 3 s after the valve's fall, the responders' samples; the carry share the early response times "
                 "exp(-(t_late - t_early) / tau) over the late; both beside"),
         why="descriptions, in no class, as E179's decay"),
    dict(id='input_path',
         point="step 2's 'early and late megamat input table, made by the lab's own path from each window's dF/F'",
         chosen=("each window's per-trial dF/F (the early or the late sample, in the layout of the model input's dF/F "
                 "table: the nine flies, megamat trials) through pyolfsysm's scale_dff_to_est_spike_deltas_using_hallem "
                 "with its cached dF/F-to-spike-delta model, averaged over flies, on the 36 glomeruli of the input of "
                 "record; the identity row: the lab's own table through the same call returns "
                 "megamat_mean_est_spike_deltas.csv"),
         why="the lab's path from dF/F to the model's input, with nothing fitted downstream"),
    dict(id='input_scale',
         point="the lab path's scaling of each fly ('to-avg-max' sets each fly's scale from its own maximum)",
         chosen=("each fly's scale is the one its table of record gets (`record_scales`), applied unchanged to both "
                 "windows, and the call then made with scaling_method None"),
         why=("the path's own scaling, run on each window alone, would set each window's level again and remove a "
              "fall that is common to a fly's glomeruli")),
    dict(id='no_hold',
         point="'at their saved megamat factors with no new hold'",
         chosen=("each base's saved megamat parameters on the wiring (E195's start_of: E171's), APL on and off, the "
                 "model built by E195's path (E191's build_context, E183's build_with) on the window's input, its "
                 "base kwargs (A1's normalization) computed on the input of record; the identity: the input of record "
                 "with no hold returns the base's saved run exactly"),
         why="nothing re-held, so a window's input changes the responses only through the input"),
    dict(id='step2_class',
         point="'the model's responders kept lies inside the flies' intervals ... with the index over 1'; 'a third of "
               "the way or more from the base's own value to the flies''",
         chosen=("the model's boutons and claws read by E179's model_windows on a run whose early and late windows are "
                 "the early and late inputs' windows of record (`combined_run`), the curve set on the record input's "
                 "window; responders kept its rate ratio, the index E179's model_index; the base's own value 1 (the "
                 "input of record in both windows); E175's 0.86 to 0.96 at the flies' pulse beside"),
         why="E179's reader, unchanged; at the half-second pulse one input in both windows keeps every responder"),
    dict(id='step2_bases',
         point="'whether the models on the window inputs make the flies' fall' (two bases)",
         chosen=("a class for each base (the unrefitted family and the fitted model); (e) beside where either base's "
                 "class is 'makes' or 'part', the base named; a near-tie named and no (e)"),
         why="the entry reads both bases and names no rule between them"),
    dict(id='imposed',
         point="'the windows' dendrite tables imposed on the fitted model's PN stage as well (E142's arm): 6 more'",
         chosen=("E142's main arm on A1's own PN stage with each window's dendrite table (the flies' mean, per "
                 "glomerulus and odor) in place of the recorded dendrites, at the parameters of E142's saved run on "
                 "the wiring (no new hold), on the hemibrain's wiring and M1: the record's table (an identity against "
                 "E142's saved run) and the two windows'; its code is written when step 1 opens it"),
         why="the arm runs only where the dendrites fall and the ORN terminals do not"),
    dict(id='stop_z',
         point="step 0's verdict: whether outcome (z) stands",
         chosen=("not readable, outcome (z), under the draft's definitions (OPEN_POINTS 'in_pulse', "
                 "'every_glomerulus'): 8 of the 9 ORN flies are readable (volumes of 1.33 s and 1.50 s; need 6), none "
                 "of the 7 dendrite flies (need 5), under the strict reading and per pair alike. Every dendrite "
                 "recording (and the ninth ORN fly's, 2023-06-22/1) has 9 planes and a flyback at 6.016 frames a "
                 "second, a volume of 1.662 s, so 26 % of the dendrites' glomerulus-trials (2621 of 9894) have one "
                 "sample inside the valve's 3 s; "
                 "their second sample comes 0 to 0.33 s (median 0.17 s) after the valve's fall. The three repeats of "
                 "an odor sit at nearly the same phase of the volume, so a glomerulus that misses on one repeat "
                 "misses on all three (per pair: 712 of the dendrites' 3298 glomerulus-odor pairs have no repeat with "
                 "two)"),
         why=("the pulse is timed by the valve's command. A lag equal at the rise and the fall only shifts the 3 s "
              "window, and as many trials hold one sample; every trial holds two only where the odor's presence at "
              "the fly lasts two volumes (3.32 s), i.e. it leaves 0.33 s or more later after the valve's fall than "
              "it arrives after the rise. The PID's measurement is given here as information ('measured', from "
              "`part_odor_lag`). A planner rules whether (z) stands, or the pulse is timed by the odor's presence, "
              "or a late sample up to a set time after the valve's fall counts")),
    dict(id='traces',
         point="whether the queue may read Tom's megamat ORN and PN-dendrite traces (the planner's question 1)",
         chosen="asked of Tom by hal on 2026-12-21; until his word is recorded in the lock, no part past step 0 runs",
         why="hal's limit of 2026-12-21"),
)


def odor_lag_words(rec: Optional[Mapping] = None) -> Optional[str]:
    """The PID's measurement in words for the lock draft's 'odor_lag' and 'stop_z' (information; the points stay
    open), from inventory_odor.json and inventory_odor_lag.csv; None before `part_odor_lag` has run."""
    p = results_dir() / 'inventory_odor.json'
    rec = _read_json(p) if rec is None and p.exists() else rec
    if not rec:
        return None
    v = rec['verdict']
    sm = pd.read_csv(results_dir() / 'inventory_odor_lag.csv')
    st = sm[sm.level == 'stage'].set_index('stage')
    parts = [f"PID pulses by status {dict(rec['statuses'])}"]
    for s in STAGES:
        if s in st.index:
            r = st.loc[s]
            lags = ', '.join(f"{c} {r[f'{c}_median']:.3f} s [{r[f'{c}_min']:.3f}, {r[f'{c}_max']:.3f}]"
                             for c in LAG_COLUMNS if r[f'{c}_n'] > 0)
            parts.append(f"{s}: {int(r.n_ok)} of {int(r.n_pulses)} pulses read ({lags or 'no lag measured'}), "
                         f"median rise {r.rise_v_median * 1e3:.2f} mV, raw maximum in the pulses {r.raw_max_v:.3f} V")
    pp = results_dir() / 'inventory_odor_lag_pulses.csv'
    if pp.exists():
        pu = pd.read_csv(pp)
        by = pu.groupby('odor').rise_v.median() * 1e3
        if len(by):
            parts.append(f"the rise's median by odor {by.min():.2f} to {by.max():.2f} mV over {len(by)} odors")
    parts.append(f"flies whose lags are not measured {v.get('flies_not_measured')}")
    parts.append(f"odor-timed readable flies {v['readable_flies']} strictly, {v.get('readable_flies_per_pair')} per "
                 f"pair (need {v['min_flies']}): {'readable' if v['readable'] else 'not readable'} strictly, "
                 f"{'readable' if v.get('readable_per_pair') else 'not readable'} per pair")
    return '; '.join(parts)


def lock_draft(inv: Optional[Mapping] = None) -> dict:
    """The lock's draft: the definitions, the classes, the outcomes, step 0's inventory and verdict, the flies and
    their halves, the seeds, the identity tables and tolerance, the read list's budget and both sets of open points
    (step 0's OPEN_POINTS and the rest's OPEN_POINTS_LOCK). Status 'draft': no part past step 0 runs under it."""
    inv = _read_json(results_dir() / 'inventory.json') if inv is None else dict(inv)
    po = results_dir() / 'inventory_odor.json'
    odor = _read_json(po) if po.exists() else None
    words = odor_lag_words(odor)
    flies = {s: loader_flies(s) for s in STAGES}
    rec = dict(
        experiment=EXPERIMENT, status='draft', script=SCRIPT, canonical_name=CANONICAL_NAME, planner=PLANNER,
        entry=ENTRY, spec_note=SPEC_NOTE, traces_allowed=dict(allowed=False, words=None, when=None),
        definitions=dict(
            recordings=open_point('recordings'), sample_times=open_point('sample_time'),
            early_late=open_point('in_pulse'),
            readable=("two samples in the pulse for every glomerulus, with times known to 0.2 s, in at least six ORN "
                      "flies and five dendrite flies"),
            measures=("by E179's reader: responders kept late over early, the form index on thirds by early "
                      "response, strength by odor in each window, and each odor's late over early against the "
                      "boutons' and the claws' (E173); the indicator's decay from the samples after the odor ends"),
            pooled_course=f'a time course pooled over glomeruli by sample time, in bins of {POOL_BIN_S} s (beside)'),
        criterion=CRITERION, kept_made=KEPT_MADE, kept_not_before=KEPT_NOT_BEFORE, classes=CLASS_WORDS,
        outcomes=OUTCOMES, chances=CHANCES, outcome_order=['z', 'a', 'c', 'd'], beside=['b', 'e'],
        flies={s: dict(flies=flies[s], halves=stage_halves(flies[s])) for s in STAGES},
        seeds=dict(boot=BOOT_SEED, half=HALF_SEED, planted=PLANT_SEED, n_boot=N_BOOT, ci=CI),
        planted=dict(forms=list(PLANT_FORMS), n_draws=N_PLANT_DRAWS, named_min=PLANT_NAMED_MIN, target=PLANT_TARGET,
                     target_source='results/E173_stage_windows/part_change_summary.csv (criterion stage, pn_bouton)'),
        downstream=DOWNSTREAM, identity_tables=IDENTITY_TABLES, identity_tolerance=IDENTITY_TOL,
        step2=dict(bases=list(BASES), base_words=BASE_WORDS, wirings=list(STEP2_WIRINGS), inputs=list(INPUTS),
                   pulse="the half-second pulse (the bases' saved megamat runs)", budget=READ_CAP,
                   reads=planned_rows(imposed=True)),
        inventory=dict(files=inv.get('files'), verdict=inv.get('verdict'), summary=inv.get('summary'),
                       made=inv.get('time'), host=inv.get('host')),
        open_points_step0=[dict(p, **({'measured': words} if words and p['id'] == 'odor_lag' else {}))
                           for p in OPEN_POINTS],
        open_points=[dict(p, **({'measured': words} if words and p['id'] == 'stop_z' else {}))
                     for p in OPEN_POINTS_LOCK],
        inventory_odor_timed=(dict(files=odor.get('files'), verdict=odor.get('verdict'), lags_used=odor.get('lags_used'),
                                   statuses=odor.get('statuses'), thresholds=odor.get('thresholds'),
                                   made=odor.get('time')) if odor else None),
        holds=['no fit, no search, no input factor, no olfsysm change',
               'megamat at 10^-3 only; no number involves paa, euc or -aPine; no APL16 read',
               "only Tom's own megamat ORN and PN-dendrite recordings, read only; no trace or movie copied"],
        commits=_commits(), host=_host(), time=_now())
    return json.loads(json.dumps(_jsonable(rec)))


# amendment a1 (the rulings, notes/E196_rulings.md): the lock's final form

AMENDMENT_A1: Dict[str, str] = dict(
    id='a1', time='2026-12-21 11:59',
    planner='a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 11:42',
    applied='by hal 2026-12-21 11:59, as returned',
    note='notes/E196_rulings.md',
    in_view=("step 0's times and counts (the inventory at 16f2df4, the lock draft at 04a8463 and ab65108) and the PID "
             "line's flat reading (647f95f): times, counts and names only; no trace value and no response of these "
             "recordings read"),
    written="written from step 0's times and counts; no response value read",
    reason=("the stop fired on a count of sample times, not on a response: no trace value had been read and the lock "
            "was a draft; the rule guarded against samples that cannot be timed, and all 32 recordings are timed to "
            "0.2 s; it failed on the entry's guess of 1.5 s volumes (the dendrite flies' are 1.66 s)"),
    marking=("every letter and class is written 'under amendment a1', with '(z) under the entry's own stop rule' "
             "beside"))

A1_DEFINITIONS: Dict[str, str] = dict(
    early=("the sample whose frame mid-time t after the valve's rise is 0.5 <= t < 1.25 s (`a1_samples`); a trial "
           "holds at most one"),
    late=("the sample with t >= 2.0 s whose whole frame ends by the valve's fall (t + half a frame period <= the "
          "trial's valve-open time, as ThorSync's valve line measures it); none at or after the fall"),
    repeat="a repeat is read where it holds both samples and its recording's times are known to 0.2 s",
    pair="a fly's glomerulus-odor pair is read where two or more of its repeats are read",
    fly="a fly is read where all its recordings' times are known to 0.2 s and 100 or more of its pairs are read",
    readable="six ORN flies and five dendrite flies read (the entry's six and five)",
    unread="unread repeats and pairs are left out of both windows (NaN)",
    entry_beside=("the entry's first and second samples inside the pulse, on pairs with two inside on two or more "
                  "repeats: beside, turning nothing"),
    measures=("responders kept late over early and the form index (E179's reader) on a1's windows, all flies and each "
              "half; each odor's late over early on the flies pooled, beside; no strength by odor by window and no "
              "stage error by window"),
    course=("every sample of every loader glomerulus by its time after the valve's rise; each responder's samples as "
            "multiples of its pair's own lab-window response before binning"),
    rise_guard=("on the responders' pooled course, the mean over 0.5 to 0.75 s at least 0.9 of the mean over 0.75 to "
                "1.25 s, else 'not before the calyx' is not given at the stage (a near-tie)"),
    identity=("per fly and table: exact (every entry within 1e-6 dF/F), near (every entry found, Pearson r 0.99 or "
              "more and the slope through the origin of ours on theirs 0.95 to 1.05; read and named) or not read; "
              "(z) by the identity only where fewer than six ORN or five dendrite flies remain on their population "
              "tables; the model input's table gates step 2's input alone"),
    input_path=("each window's table from a1's read pairs: per fly the mean over a pair's read repeats, through the "
                "lab's path at the fly's scale of record, then the mean over the flies that read it; a pair no fly "
                "reads keeps the record's value in both windows"),
    imposed="E142's arm, its tables by the same rule (`window_dendrite_table`): a lead beside, no (e) alone")

_STANDS = 'stands as drafted'
RULINGS_A1: Tuple[dict, ...] = (
    dict(id='stop_z', group='section 1',
         ruling=("(z) is the verdict under the entry's own rule, and the entry does not end there: it goes on under "
                 "amendment a1. The rule asked two samples inside the valve's 3 s on every glomerulus-trial; 8 of 9 "
                 "ORN flies have them (6 needed) and 0 of 7 dendrite flies (5 needed). That verdict stays on record "
                 "beside every letter. Early is the sample at 0.5 to 1.25 s after the valve opens; late is the sample "
                 "from 2.0 s whose whole frame ends before the valve closes; a fly's glomerulus-odor pair is read "
                 "where two or more repeats hold both; no sample after the valve closes is read as late, and there "
                 "is no allowance. It gives no (e) from the imposed arm alone; no class or reading of record "
                 "changes.")),
    dict(id='windows', group='changed by a1',
         ruling=("Early: the sample with frame mid-time 0.5 <= t < 1.25 s after the valve's rise. Late: the sample "
                 "with t >= 2.0 s and t plus half a frame period <= the valve-open time. A trial holds at most one "
                 "of each. Both stages use the same windows. The entry's first and second samples go beside, on "
                 "pairs with two inside on two or more repeats, and turn nothing.")),
    dict(id='every_glomerulus', group='changed by a1',
         ruling=("A repeat is read where it holds both samples, and a pair where two or more repeats are read "
                 "(E179's folds need two). Unread repeats and pairs are left out of both windows. The entry's strict "
                 "and per-pair counts stay in the lock as its verdict.")),
    dict(id='flies_read', group='changed by a1',
         ruling=("A fly is read where its times are known to 0.2 s and 100 pairs or more are read. The floor was set "
                 "with the counts in view: the fewest are 144 (dendrites) and 201 (ORN). The entry's six and five "
                 "stand. If the code's count leaves fewer, (z) stands with no further ruling.")),
    dict(id='measures', group='changed by a1 (not a listed point)',
         ruling=("Strength by odor in each window, and megamat's stage error by window, are not read: a dendrite "
                 "fly's odor holds 2 to 20 read pairs, on glomeruli that differ by odor. Each odor's late over early "
                 "is read on the flies pooled, beside (46 to 82 fly-pairs an odor at the dendrites, 133 to 165 at "
                 "the ORN terminals).")),
    dict(id='in_pulse', group='made precise',
         ruling=("Stands for the entry's count. No sample at or after the valve's fall is read as early or late in "
                 "any reading. Those samples enter only the pooled course and the decay.")),
    dict(id='identity_tolerance', group='made precise',
         ruling=("Per fly and table, fixed before any identity is read, because the traces were extracted again in "
                 "2026. Exact: every entry within 1e-6. Near: Pearson r of 0.99 or more and a slope through the "
                 "origin of 0.95 to 1.05 over the fly's entries. A near fly is read and named. A fly that is neither "
                 "is not read. (z) by the identity only where fewer than six ORN or five dendrite flies remain on "
                 "their population tables. The model-input table gates step 2's input alone.")),
    dict(id='classes', group='made precise',
         ruling=("The edges stand at 0.84 and 0.90, on a1's windows. A rise guard: on the responders' pooled course, "
                 "the mean over 0.5 to 0.75 s must be 0.9 or more of the mean over 0.75 to 1.25 s; where it is not, "
                 "'not before the calyx' is not given at that stage and its class is a near-tie. 'Another form' is "
                 "written with its case; where the plant is not named, it reads 'a fall before the calyx whose form "
                 "these samples cannot name'.")),
    dict(id='letter', group='made precise',
         ruling=("As drafted, with (z) as a1 and the identity rule give it. Every letter and class is written "
                 "'under amendment a1', with '(z) under the entry's own rule' beside.")),
    dict(id='course_and_decay', group='made precise',
         ruling=("Beside. Every sample of every loader glomerulus enters by its time. Each responder's samples are "
                 "multiples of its own lab-window response before binning, since a bin holds only a few planes' "
                 "glomeruli at the dendrite flies.")),
    dict(id='input_path', group='made precise',
         ruling=("Each window's table comes from a1's read pairs: per fly the mean over a pair's read repeats, "
                 "through the lab's path, then the mean over the flies that read it. A pair no fly reads keeps the "
                 "record's value in both windows (11 of the ORN flies' 646; toward no difference).")),
    dict(id='imposed', group='made precise',
         ruling=("Stands as gated, its tables by the same rule. 59 of the dendrites' 493 pairs are read in no fly "
                 "and 127 in one, so its class is a lead beside and gives no (e) alone.")),
    *(dict(id=i, group=_STANDS, ruling='Stands as drafted.') for i in (
        'recordings', 'sample_time', 'known_to', 'identity_tables', 'noise_unit', 'resampling', 'planted_size',
        'input_scale', 'no_hold', 'step2_class', 'step2_bases')),
    dict(id='odor_lag', group=_STANDS,
         ruling="The valve times the pulse and no lag is assumed. The PID's flat reading stays as information."),
    dict(id='halves', group=_STANDS,
         ruling=("E136's halves of the flies read: the ORN flies' 4 and 5, the dendrites' 3 and 4, as the lock lists "
                 "them.")),
    dict(id='planted_time', group=_STANDS,
         ruling="On a1's samples: each plant at its own sample's time, through the read pairs and repeats."),
    dict(id='traces', group=_STANDS,
         ruling="Tom's word is recorded in the lock before any part past step 0 runs."),
    dict(id='downstream_a1', group='beside, new',
         ruling=("The boutons' and claws' responders kept in a1's windows (E173's frames at 0.6 to 1.2 s against its "
                 "late window), where E173's per-frame reader returns it unchanged. It is a description; the edges "
                 "stay."),
         code="not written in this script (no part reads it yet)"),
)


def rulings_a1() -> List[dict]:
    """The rulings in place of the open points: per point its group, the ruling and, where the draft had one, the
    drafted point and choice. Raises where a drafted open point has no ruling."""
    drafted = {p['id']: p for p in (*OPEN_POINTS, *OPEN_POINTS_LOCK)}
    ruled = {r['id'] for r in RULINGS_A1}
    missing = sorted(set(drafted) - ruled)
    if missing:
        raise RuntimeError(f'open points without a ruling: {missing}')
    out = []
    for r in RULINGS_A1:
        d = drafted.get(r['id'])
        out.append(dict(r, **({'drafted_point': d.get('point'), 'drafted': d.get('chosen')} if d else {})))
    return out


def lock_final(inv: Optional[Mapping] = None) -> dict:
    """The final lock under amendment a1: the draft's definitions, classes, seeds, identity tables and step 2, with
    status 'locked', the amendment's block, both rules with both verdicts (the entry's, under which the entry ends at
    (z), and a1's), the flies read under a1 with their halves, the rulings in place of the open points, a1's
    constants, 'traces_allowed' false (Tom's word is recorded later by `allow_traces`) and its sha256 (E168's rule,
    `lock_sha`)."""
    inv = _read_json(results_dir() / 'inventory.json') if inv is None else dict(inv)
    if 'verdict_a1' not in inv:
        raise RuntimeError("inventory.json has no a1 verdict: run --part inventory at this commit first")
    rec = lock_draft(inv)
    for k in ('open_points_step0', 'open_points'):
        rec.pop(k)
    fl = pd.read_csv(results_dir() / 'inventory_flies.csv')
    read = {s: sorted(fl[(fl.stage == s) & fl.a1_readable.astype(bool)].fly.astype(str)) for s in STAGES}
    rec.update(
        status='locked', amendment_a1=dict(AMENDMENT_A1),
        rules=dict(
            entry=dict(definition=rec['definitions']['readable'], early_late=rec['definitions']['early_late'],
                       verdict=inv['verdict'], words=ENTRY_RULE_WORDS,
                       outcome='z' if not inv['verdict'].get('readable') else None),
            a1=dict(definitions=A1_DEFINITIONS, verdict=inv['verdict_a1'], summary=(inv.get('summary') or {}).get('a1'),
                    outcome=None if inv['verdict_a1'].get('readable') else 'z')),
        a1=dict(early_s=list(A1_EARLY_S), late_from_s=A1_LATE_FROM_S, min_repeats=A1_MIN_REPEATS,
                min_pairs=A1_MIN_PAIRS, rise_guard=dict(first_s=list(RISE_GUARD_FIRST_S),
                                                        second_s=list(RISE_GUARD_SECOND_S), min=RISE_GUARD_MIN),
                identity=dict(exact_tol=IDENTITY_TOL, near_r=NEAR_R, near_slope=list(NEAR_SLOPE),
                              population_tables=POPULATION_TABLE, read_tiers=list(READ_TIERS)),
                other_form_not_named=OTHER_FORM_NOT_NAMED),
        flies_read_a1={s: dict(flies=read[s], halves=stage_halves(read[s])) for s in STAGES},
        rulings=rulings_a1(), under='amendment a1', time=_now(), host=_host())
    rec['definitions'] = dict(rec['definitions'], a1=A1_DEFINITIONS)
    rec = json.loads(json.dumps(_jsonable(rec)))
    rec['sha256'] = lock_sha(rec)
    return rec


def _write_lock(rec: Mapping) -> str:
    """Writes `rec` to experiments/E196_lock.json and results/.../lock.json, the same bytes."""
    txt = json.dumps(rec, indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    (results_dir() / LOCK_NAME).write_text(txt)
    return txt


def allow_traces(words: str, when: str, recorded_by: Optional[str] = None, log=print) -> dict:
    """Records Tom's word that the queue may read his megamat ORN and PN-dendrite traces in the final lock
    ('traces_allowed': allowed, his words, when, who recorded them), keeps the sha256 before it
    ('sha256_before_traces') and writes both copies with the new sha256. Refused on a draft, or with no words."""
    rec = _read_json(LOCK_COPY)
    if rec.get('status') != 'locked':
        raise PermissionError(f'{LOCK_COPY.name} is not final: the rulings come first')
    if not str(words).strip() or not str(when).strip():
        raise ValueError("Tom's words and their time are both needed")
    rec = dict(rec, sha256_before_traces=rec.get('sha256'),
               traces_allowed=dict(allowed=True, words=str(words), when=str(when),
                                   recorded_by=recorded_by or f'{_host()} {_now()}'))
    rec['sha256'] = lock_sha(rec)
    _write_lock(rec)
    log(f"recorded Tom's word in {LOCK_COPY.name} (sha256 {rec['sha256'][:12]}); commit it before any part past "
        "step 0 runs")
    return rec


def part_lock(log=print, final: bool = False) -> dict:
    """Writes the lock's draft to experiments/E196_lock.json and results/.../lock_draft.json (the same bytes), or with
    `final` the final lock under amendment a1 (`lock_final`) to experiments/E196_lock.json and results/.../lock.json.
    A final lock is not rewritten (Tom's word is added by `allow_traces`)."""
    old = _read_json(LOCK_COPY)
    if old.get('status') == 'locked':
        raise PermissionError(f'{LOCK_COPY.name} is final: it is not rewritten')
    if final:
        rec = lock_final()
        _write_lock(rec)
        log(f"wrote the final lock {LOCK_COPY} under amendment a1 ({len(rec['rulings'])} rulings, sha256 "
            f"{rec['sha256'][:12]}); traces_allowed false until Tom's word is recorded")
        return rec
    rec = lock_draft()
    txt = json.dumps(rec, indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    (results_dir() / 'lock_draft.json').write_text(txt)
    log(f'wrote the draft {LOCK_COPY} ({len(rec["open_points_step0"]) + len(rec["open_points"])} open points)')
    return rec


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('inventory', 'odor_lag', 'lock', 'allow_traces', 'identity', 'windows', 'planted',
                             'score', 'plan', 'list', 'read', 'step2', 'writeup', 'variants'))
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB)
    ap.add_argument('--final', action='store_true', help='with --part lock: the final lock under amendment a1')
    ap.add_argument('--words', default=None, help="with --part allow_traces: Tom's words, as he gave them")
    ap.add_argument('--when', default=None, help='with --part allow_traces: when he gave them')
    a = ap.parse_args(argv)
    log = lambda m: print(m, flush=True)
    if a.part == 'lock':
        part_lock(log=log, final=a.final)
        return
    if a.part == 'allow_traces':
        if not a.words or not a.when:
            raise SystemExit('--words and --when are required')
        allow_traces(a.words, a.when, log=log)
        return
    if a.part == 'read':
        if not a.lane:
            raise SystemExit('--lane is required')
        part_read(a.lane, a.reverse, a.reclaim, a.max_rss_gb or None, log=log)
        return
    fn = dict(inventory=part_inventory, odor_lag=part_odor_lag, lock=part_lock, identity=part_identity, windows=part_windows,
              planted=part_planted, score=part_score, plan=part_plan, list=part_list, step2=part_step2,
              writeup=part_writeup, variants=part_variants)[a.part]
    fn(log=log)


if __name__ == '__main__':
    main()
