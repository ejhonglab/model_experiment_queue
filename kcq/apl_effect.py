#!/usr/bin/env python3
"""The per-pair APL effect on odor-odor distances for every saved model variant, and the
distance-matrix figures the summary's best-models table opens from its buttons.

The main target since 2026-11-09 17:55 (Tom; CLAUDE.md "The main goal for new experiments"): for each
of the 120 odor pairs, the distance with APL on minus the distance with APL off; in the KC data the
control flies' cosine distance minus the distance with APL output blocked (TNT), each the mean over
recordings, in a model its APL-on minus its acute APL-off distance (cosine on spike counts). Scored
by `kcq.harness.apl_effect_stats` (the APL-effect loss, the root mean squared difference
from the data's per-pair effect over the 120 pairs, with its mean and pattern parts), and the pattern part's
amplitude and shape parts (`kcq.harness.apl_effect_spread_shape`; columns `..._apl_effect_amplitude`, `_shape`,
`_sd_model`, `_sd_data`, `_sd_ratio`).

Reads every <shared>/results/E<n>_*/model_pair_distances_long.csv (the spike-count cosine rows where
the table has a `variant` column; conditions `on` and `acute_off`), takes each variant's response
rates from the experiment's result tables (by tag or variant; else from the model-output archive's
response matrices), flags variants outside the realism bands (CLAUDE.md), and writes

    <shared>/results/apl_effect/by_variant.csv           one row per experiment folder x tag
    <shared>/results/apl_effect/best_by_experiment.csv   each experiment's lowest APL-effect loss,
                                                         among variants with no realism flag and the
                                                         lowest overall
    <shared>/results/apl_effect/matrices/<name>.png      for every `!button[...](results/apl_effect/
                                                         matrices/<name>.png)` in the summary templates (TEMPLATES):
                                                         `data` (the KC data's APL-on, APL-off and
                                                         difference matrices) or `<folder>__<tag>`
                                                         (the data's row above the model's)
    <shared>/results/apl_effect/provenance.json

The bands' response criterion (Tom, 2026-11-10 16:10): two or more spikes on the model's side; on the KC data's
side each KC's trial-mean response in units of its baseline noise, above the registry's noise_threshold (1.97),
which keeps the control flies at their rate under Yang's criterion. `realism_flag` / `realism` use it, with
`opk_<on|off>_tv` (the odors-per-KC distances, against the registry's noise_<ctrl|tnt>_odors_per_kc_*) and
`rate_rho_<on|off>` (the response rate ρ, the model's per-odor rates from the archived responses against the
noise_<ctrl|tnt>_frac_<odor> entries); `realism_flag_zcrit` / `realism_zcrit` keep the bands as they were until
then (the KC data in Yang's whole-recording z, above 1 z: `opk_<on|off>_tv_zcrit`, and the response rate ρ
of the experiment's own table, `spearman_rate_on_vs_data`), so that earlier write-ups can be checked.

The last columns (since 2026-11-17, E106) are ρ on odor-odor distances, `spike_counts_cosine__dist_rho_<on|off>_<subset>`:
the model's APL-on distances against the control flies' mean matrix and its APL-off distances against APL output blocked
(TNT)'s, over the 120 pairs and the subsets of `PAIR_SUBSETS`; NaN for the variants of `HELD_VARIANTS`, whose wirings were
built from connectome tables queue work does not use. Folders of withheld outputs (withheld_*) are never read.

build_summary.py runs it before the progress plot. Usage: ./venv/bin/python kcq/apl_effect.py
[--no-figures] [--only-figures]
"""
from __future__ import annotations

import argparse
import functools
import hashlib
import json
import re
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

RESULTS = H.shared_dir() / 'results'
OUT = RESULTS / 'apl_effect'
ARCHIVE = H.shared_dir() / 'data' / 'model_outputs'
# the templates whose matrix buttons make_figures draws: the Summary's and the APL16 Summary's
TEMPLATES = (H.HERE / 'reports' / 'summary_template.md', H.HERE / 'reports' / 'apl16_summary_template.md')
V = 'spike_counts_cosine'
STAT_KEYS = ('apl_effect_rmse', 'apl_effect_rmse_centered', 'apl_effect_mean', 'apl_effect_mean_error',
    'apl_effect_spearman', 'apl_effect_pearson', 'apl_effect_n_pairs',
    'apl_effect_amplitude', 'apl_effect_shape', 'apl_effect_sd_model', 'apl_effect_sd_data', 'apl_effect_sd_ratio')
# the realism bands (CLAUDE.md, "The main goal for new experiments"): APL-on response rate (the control
# flies' 0.068; models tuned at 0.05 or 0.068), the APL-off / APL-on response rate ratio (the data's 2.28 in
# baseline-noise units, 90 % interval 2.0-2.7 over recordings; 2.2 and 1.9-2.5 in Yang's z; a ratio band rather
# than an APL-off rate band, so that models tuned at 5 % are judged by the same proportion), and the APL-on
# response rate ρ no more than 0.10 below the reference model's
RATE_ON_BAND = (0.045, 0.085)
RATE_RATIO_BAND = (1.6, 2.9)
RATE_RHO_MIN = 0.47 - 0.10
# odors per KC (Tom, 2026-11-09 23:40): the total variation distance between the model's distribution of the number of
# odors each KC responds to (0, 1, 2-3, 4-7, 8 or more of the 16) and the flies' mean distribution, with APL on against
# the control flies and with APL off against APL output blocked (TNT), at most the most atypical recorded fly's distance
# from the other flies' mean (registry noise_ctrl_ / noise_tnt_odors_per_kc_tv_max; ctrl_ / tnt_odors_per_kc_tv_max in
# Yang's z)
OPK_BINS = ('0', '1', '2_3', '4_7', '8plus')
TABLE_GLOBS = ('stats_variants.csv', 'fits.csv', 'stage2_fits.csv', 'wkckc_controls.csv', 'E*_summary.csv', 'comparison.csv')
BUTTON = re.compile(r'!button\[([^\]]+)\]\(results/apl_effect/matrices/([^)\s]+)\.png\)')
# ρ on odor-odor distances (the gap read by what could close it, E106): APL on against the control flies' mean matrix and
# APL off against APL output blocked (TNT)'s, each over these subsets of the 120 pairs (columns
# `spike_counts_cosine__dist_rho_<on|off>_<subset>`): the 66 pairs of the 12 megamat odors, the 54 with one of the four
# validation2 odors (paa, -aPine, euc, B-myr; the three whose ORN input stands in at another concentration among them), the
# 91 without paa and B-myr
PAIR_SUBSETS = {
    'all120': lambda a, b: True,
    'megamat66': lambda a, b: a in H.MEGAMAT12 and b in H.MEGAMAT12,
    'v2odors54': lambda a, b: a in H.VALIDATION2_4 or b in H.VALIDATION2_4,
    'no_paa_bmyr91': lambda a, b: a not in ('paa', 'B-myr') and b not in ('paa', 'B-myr'),
}
# variants whose wirings were built from connectome tables that queue work does not use (CLAUDE.md, "Connectome data (Tom,
# 2026-11-17)"): E97's points of 2026-11-15 (claws moved to the proportions of Yang's own Claude's derived tables; their
# tables were moved to withheld_2026-11-15/ and are read by nothing, and the re-plan's points have other names: the male
# CNS's sides mcnsL / mcnsR, the two brains' mean mean2) and E4's two FAFB wirings. They keep the columns they had; columns
# added since 2026-11-17 (the ρ's on odor-odor distances) are NaN for them
E97_WITHHELD = re.compile(r'^(B[1-6]|C2)_(flywire_[LR]|malecns_[LR]|banc_[LR]|mean|permmean_s\d+|invmean'
                          r'|perm_(flywire|malecns|banc)_[LR]_s\d+|mean_d\d+|mean_x[0-9.]+|mean_F)_(real|P\d|M\d)$')
HELD_VARIANTS = (('E97_glomerulus_claw_shares', E97_WITHHELD), ('E4_substrate', re.compile(r'fafb')))
# folders below a results folder or the model-output archive that hold outputs withheld from queue work: never read
WITHHELD_DIR = re.compile(r'^withheld_')

# the family's eight wirings at their own fits (E83's `members`, from E77's and E72's): {wiring: (archive folder, run tag)}
FAMILY_RUNS = {'real': ('E67_apl_effect_fits', 'rate0.068_aplboth_k2_cap3'),
               **{f'P{n}': ('E72_wiring_population', f'wiring-claw_permutation_within_type-seed{n}_rate0.068_aplboth_k2_cap3')
                  for n in (1, 2, 3, 4)},
               **{f'M{n}': ('E72_wiring_population', f'wiring-curveball_within_type_matched-seed{n}_rate0.068_aplboth_k2_cap3')
                  for n in (1, 2, 3)}}


def archive_alias(folder: str, tag: str, name: str) -> Optional[Tuple[str, str]]:
    """Where a variant's archived responses are when they are not `<tag>_<name>_responses.parquet` in its own archive
    folder: (archive folder, a glob below it), or None.

    - E87's D1 arms (`D1_<form>_<wiring>`) change only the APL-on condition; their APL-off run is the family's own fit on the
      wiring (E83's `saved_fit`, `FAMILY_RUNS`), archived with E67 or E72.
    - E88's D1 arms likewise; their APL-off run is the base on the wiring, archived as D1/base_<wiring>.
    - E113's refits (`refit_<wiring>`) are archived in fits/refit_<wiring>/ under their run names.
    """
    m = re.fullmatch(r'D1_.+_(real|[PM]\d)', tag)
    if m and name == 'acute_off':
        if folder == 'E87_inhibition_form' and m.group(1) in FAMILY_RUNS:
            f, t = FAMILY_RUNS[m.group(1)]
            return f, f'{t}_{name}_responses.parquet'
        if folder == 'E88_responder_sets':
            return folder, f'D1/base_{m.group(1)}_{name}_responses.parquet'
    if folder == 'E113_input_within_spread' and re.fullmatch(r'refit_(real|[PM]\d)', tag):
        return folder, f'fits/{tag}/*_refit_{name}_responses.parquet'
    return None


def held(folder: str, tag: str) -> bool:
    """True for a variant in `HELD_VARIANTS` (no new reading)."""
    return any(folder == f and pat.match(str(tag)) for f, pat in HELD_VARIANTS)


def dist_rho_columns(on: pd.Series, off: pd.Series, data_on: pd.Series, data_off: pd.Series) -> Dict[str, float]:
    """`spike_counts_cosine__dist_rho_<on|off>_<subset>`: ρ on odor-odor distances of the model's APL-on distances against
    `data_on` (the control flies) and of its APL-off distances against `data_off` (APL output blocked (TNT)), over each of
    `PAIR_SUBSETS` (pairs either side lacks dropped)."""
    out = {}
    for cond, m, d in (('on', on, data_on), ('off', off, data_off)):
        m = H.canonical_pairs(m)
        for name, keep in PAIR_SUBSETS.items():
            idx = [p for p in m.index if keep(*p)]
            out[f'{V}__dist_rho_{cond}_{name}'] = H.spearman(m.loc[idx], d)
    return out


def _sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def pair_series(g: pd.DataFrame) -> pd.Series:
    return H.canonical_pairs(g.set_index(['odor_a', 'odor_b'])['distance'])


def model_pairs(folder: Path) -> Dict[str, Tuple[pd.Series, pd.Series]]:
    """{tag: (APL-on pairs, acute APL-off pairs)} of a results folder's saved distances."""
    p = folder / 'model_pair_distances_long.csv'
    if not p.exists():
        return {}
    df = pd.read_csv(p)
    if 'variant' in df.columns:
        df = df[df['variant'].astype(str) == V]
    df = df[df['tag'].astype(str) != 'tag']
    out = {}
    for tag, g in df.groupby(df['tag'].astype(str), sort=False):
        on, off = g[g.condition == 'on'], g[g.condition == 'acute_off']
        if len(on) and len(off):
            out[tag] = (pair_series(on), pair_series(off))
    return out


def rate_lookup(folder: Path) -> Dict[str, dict]:
    """{tag or variant: dict(rate_on, rate_off, spearman_rate_on_vs_data, source)} from the
    experiment's result tables (the first table that has the key wins)."""
    out: Dict[str, dict] = {}
    for pat in TABLE_GLOBS:
        for p in sorted(folder.glob(pat)):
            try:
                df = pd.read_csv(p)
            except Exception:
                continue
            if 'rate_on' not in df.columns:
                continue
            keys = [c for c in ('tag', 'variant') if c in df.columns]
            for _, r in df.iterrows():
                vals = dict(rate_on=r.get('rate_on'), rate_off=r.get('rate_off'),
                    spearman_rate_on_vs_data=r.get('spearman_rate_on_vs_data', np.nan), source=p.name)
                names = [str(r[k]) for k in keys]
                if {'base', 'variant'} <= set(df.columns):
                    names.append(f"{r['base']}__{r['variant']}")
                for n in names:
                    out.setdefault(n, vals)
    return out


@functools.lru_cache(maxsize=None)
def _archive_index(d: str) -> Dict[str, Tuple[Path, ...]]:
    """{file name: paths} of every `*_responses.parquet` below the archive folder `d` (one walk per folder), leaving out
    the folders of withheld outputs (`WITHHELD_DIR`)."""
    out: Dict[str, List[Path]] = {}
    root = Path(d)
    if root.is_dir():
        for p in sorted(root.rglob('*_responses.parquet')):
            if any(WITHHELD_DIR.match(x) for x in p.relative_to(root).parts[:-1]):
                continue
            out.setdefault(p.name, []).append(p)
    return {k: tuple(v) for k, v in out.items()}


def archive_responses(folder: Path, tag: str, name: str) -> Optional[Path]:
    """The model-output archive's `<tag>_<name>_responses.parquet` (`name` 'on' or 'acute_off') for a results folder:
    at the archive folder's root, else in its subfolders (B/, D/, from_<host>/B/, ...; the layout from E77 on), when
    exactly one has it; else where `archive_alias` points, when exactly one file matches there; None otherwise."""
    d = ARCHIVE / folder.name
    fname = f'{tag}_{name}_responses.parquet'
    if (d / fname).exists():
        return d / fname
    found = _archive_index(str(d)).get(fname, ())
    if found:
        return found[0] if len(found) == 1 else None
    alias = archive_alias(folder.name, tag, name)
    if alias is None:
        return None
    hits = sorted((ARCHIVE / alias[0]).glob(alias[1]))
    return hits[0] if len(hits) == 1 else None


def archive_rates(folder: Path, tag: str) -> Optional[dict]:
    on, off = archive_responses(folder, tag, 'on'), archive_responses(folder, tag, 'acute_off')
    if on is None or off is None:
        return None
    rate = lambda p: float(pd.read_parquet(p).astype(float).mean().mean())
    return dict(rate_on=rate(on), rate_off=rate(off), spearman_rate_on_vs_data=np.nan, source='model-output archive')


def odors_per_kc(responses: pd.DataFrame) -> np.ndarray:
    """Fractions of KCs responding to 0, 1, 2-3, 4-7 and 8 or more of the odors (`OPK_BINS`), as
    E10_joint_fit.odors_per_kc."""
    n = (responses.to_numpy(dtype=float) > 0.5).sum(axis=1)
    return np.array([np.mean(n == 0), np.mean(n == 1), np.mean((n >= 2) & (n <= 3)), np.mean((n >= 4) & (n <= 7)),
        np.mean(n >= 8)])


_OPK_DATA: Dict[Tuple[str, str], np.ndarray] = {}
# the KC data's units for the bands: 'noise' (each KC's responses in units of its baseline noise, above the registry's
# noise_threshold; the bands' data side since Tom's decision of 2026-11-10 16:10) or 'z' (Yang's whole-recording z, above
# 1 z; the bands until then, kept for the record as realism_flag_zcrit, and the data side of E73's per-KC session z-score
# reading). The model side is two or more spikes under both.
BAND_UNITS = ('z', 'noise')
_PREFIX = {'z': '', 'noise': 'noise_'}


def _geno(cond: str) -> str:
    return 'ctrl' if cond == 'on' else 'tnt'


def opk_data(cond: str, units: str = 'z') -> np.ndarray:
    """The flies' mean odors-per-KC distribution: control flies for 'on', APL output blocked (TNT) for 'off', in
    `units` (`BAND_UNITS`)."""
    if (cond, units) not in _OPK_DATA:
        _OPK_DATA[(cond, units)] = np.array([H.data_target(f'{_PREFIX[units]}{_geno(cond)}_odors_per_kc_{b}') for b in OPK_BINS])
    return _OPK_DATA[(cond, units)]


def opk_band(cond: str, units: str = 'z') -> float:
    """The realism band on odors per KC (the most atypical recording's distance from the others) in `units`."""
    return H.data_target(f'{_PREFIX[units]}{_geno(cond)}_odors_per_kc_tv_max')


_FRAC_DATA: Dict[Tuple[str, str], pd.Series] = {}


def frac_data(cond: str, units: str = 'z') -> pd.Series:
    """The flies' per-odor response fractions (mean over recordings, `APL16_ODORS` order): control flies for 'on',
    APL output blocked (TNT) for 'off', in `units` ('z': `kcq.harness.yang_response_fractions`; 'noise':
    the registry's noise_<ctrl|tnt>_frac_<odor>)."""
    if (cond, units) not in _FRAC_DATA:
        if units == 'z':
            s = H.yang_response_fractions('TNT3c' if cond == 'on' else 'TNT')[H.APL16_ODORS].mean()
        elif units == 'noise':
            s = pd.Series({o: H.data_target(f'noise_{_geno(cond)}_frac_{o}') for o in H.APL16_ODORS})
        else:
            raise ValueError(f'{units=} not in {BAND_UNITS}')
        _FRAC_DATA[(cond, units)] = s
    return _FRAC_DATA[(cond, units)]


def data_rate_ratio(units: str = 'z') -> Tuple[float, Tuple[float, float]]:
    """The flies' APL-off / APL-on response rate ratio and its 90 % interval over recordings in `units`."""
    name = f'{_PREFIX[units]}rate_ratio_fraction'
    return H.data_target(name), H.data_target_ci(name)


def archive_opk(folder: Path, tag: str) -> dict:
    """From the model-output archive's response matrices (two or more spikes): opk_<on|off>_<bin>, opk_<on|off>_tv
    (total variation distance from the flies' mean distribution in baseline-noise units), opk_<on|off>_tv_zcrit (the
    same against Yang's z units) and rate_rho_<on|off> (the response rate ρ: Spearman of the model's per-odor
    response rates with the flies' in baseline-noise units); empty where the archive lacks them."""
    out = {}
    for cond, name in (('on', 'on'), ('off', 'acute_off')):
        p = archive_responses(folder, tag, name)
        if p is None:
            continue
        r = pd.read_parquet(p)
        d = odors_per_kc(r)
        out.update({f'opk_{cond}_{b}': float(v) for b, v in zip(OPK_BINS, d)})
        out[f'opk_{cond}_tv'] = float(0.5 * np.abs(d - opk_data(cond, 'noise')).sum())
        out[f'opk_{cond}_tv_zcrit'] = float(0.5 * np.abs(d - opk_data(cond, 'z')).sum())
        per_odor = H.abbrev_columns(r.astype(float) > 0.5).mean().reindex(H.APL16_ODORS)
        out[f'rate_rho_{cond}'] = H.spearman(per_odor, frac_data(cond, 'noise'))
    return out


def realism_flag(rate_on, rate_off, rate_rho, opk_on_tv=np.nan, opk_off_tv=np.nan, units: str = 'z') -> str:
    """'' when inside every band, else the reasons ('; '-joined). `rate_rho` and the odors-per-KC distances must be
    against the KC data in `units` (`BAND_UNITS`), which sets the odors-per-KC bands."""
    why = []
    f = lambda x: x is not None and not (isinstance(x, float) and np.isnan(x))
    if f(rate_on) and not RATE_ON_BAND[0] <= float(rate_on) <= RATE_ON_BAND[1]:
        why.append(f'APL-on response rate {float(rate_on):.3f} (band {RATE_ON_BAND[0]}-{RATE_ON_BAND[1]})')
    if f(rate_on) and f(rate_off) and float(rate_on) > 0:
        ratio = float(rate_off) / float(rate_on)
        if not RATE_RATIO_BAND[0] <= ratio <= RATE_RATIO_BAND[1]:
            why.append(f'APL-off / APL-on response rate {ratio:.2f} (band {RATE_RATIO_BAND[0]}-{RATE_RATIO_BAND[1]})')
    if f(rate_rho) and float(rate_rho) < RATE_RHO_MIN:
        why.append(f'response rate ρ, APL on, {float(rate_rho):.2f} (below {RATE_RHO_MIN:.2f})')
    for cond, tv, who in (('on', opk_on_tv, 'APL on'), ('off', opk_off_tv, 'APL off')):
        if f(tv) and float(tv) > opk_band(cond, units):
            why.append(f'odors per KC, {who}, {float(tv):.2f} from the flies (band {opk_band(cond, units):.2f})')
    return '; '.join(why)


def score_all(data: pd.Series, data_on: Optional[pd.Series] = None, data_off: Optional[pd.Series] = None) -> pd.DataFrame:
    """One row per results folder x tag: the per-pair APL effect's statistics against `data`, the response rates, the
    realism bands and, last, ρ on odor-odor distances against `data_on` / `data_off` (default the control flies' and APL
    output blocked (TNT)'s mean matrices; `dist_rho_columns`, NaN for `HELD_VARIANTS`)."""
    data_on = H.yang_mean_rdm('TNT3c') if data_on is None else data_on
    data_off = H.yang_mean_rdm('TNT') if data_off is None else data_off
    rho_cols = list(dist_rho_columns(data_on, data_off, data_on, data_off))
    rows = []
    for folder in sorted(RESULTS.glob('E*_*')):
        m = re.match(r'(E\d+)_', folder.name)
        if not m or not folder.is_dir():
            continue
        pairs = model_pairs(folder)
        if not pairs:
            continue
        rates = rate_lookup(folder)
        for tag, (on, off) in pairs.items():
            st = H.apl_effect_stats(on, off, data)
            if st['apl_effect_n_pairs'] < 100:
                continue
            # the pattern part split into its amplitude and shape parts (Yang, 2026-11-13)
            st.update(H.apl_effect_spread_shape(on, off, data))
            rr = rates.get(tag) or archive_rates(folder, tag) or {}
            row = dict(exp=m.group(1), folder=folder.name, tag=tag, **{f'{V}__{k}': v for k, v in st.items()},
                rate_on=rr.get('rate_on', np.nan), rate_off=rr.get('rate_off', np.nan),
                spearman_rate_on_vs_data=rr.get('spearman_rate_on_vs_data', np.nan), rate_source=rr.get('source', ''))
            row.update(archive_opk(folder, tag))
            missing = np.isnan(row.get('opk_on_tv', np.nan)) or np.isnan(row.get('opk_off_tv', np.nan))
            # the bands as decided on 2026-11-10 16:10: the model's two-spike responses against the KC data in
            # baseline-noise units (the response rate ρ from the archived responses)
            row['realism_flag'] = realism_flag(row['rate_on'], row['rate_off'], row.get('rate_rho_on', np.nan),
                row.get('opk_on_tv', np.nan), row.get('opk_off_tv', np.nan), units='noise')
            row['realism'] = 'inside the bands' if not row['realism_flag'] else 'outside: ' + row['realism_flag']
            if missing:
                row['realism'] += ' (odors per KC and the response rate ρ not scored: no archived responses)'
            if pd.isna(row['rate_on']) or pd.isna(row['rate_off']):
                row['realism'] += ' (response rates not scored: none in the results tables or the archive)'
            # the bands until then, against Yang's z units (the response rate ρ from the experiment's own table)
            row['realism_flag_zcrit'] = realism_flag(row['rate_on'], row['rate_off'], row['spearman_rate_on_vs_data'],
                row.get('opk_on_tv_zcrit', np.nan), row.get('opk_off_tv_zcrit', np.nan), units='z')
            row['realism_zcrit'] = 'inside the bands' if not row['realism_flag_zcrit'] else 'outside: ' + row['realism_flag_zcrit']
            if missing:
                row['realism_zcrit'] += ' (odors per KC not scored: no archived responses)'
            # ρ on odor-odor distances by subset of pairs (E106), after every earlier column
            row.update(dict.fromkeys(rho_cols, np.nan) if held(folder.name, tag) else dist_rho_columns(on, off, data_on, data_off))
            rows.append(row)
    return pd.DataFrame(rows)


def best_by_experiment(df: pd.DataFrame) -> pd.DataFrame:
    col = f'{V}__apl_effect_rmse'
    out = []
    for (exp, folder), g in df.groupby(['exp', 'folder'], sort=False):
        best = g.loc[g[col].idxmin()]
        ok = g[g.realism_flag == '']
        best_ok = ok.loc[ok[col].idxmin()] if len(ok) else None
        out.append(dict(exp=exp, folder=folder, n_variants=len(g),
            best_tag=best.tag, best_loss=best[col], best_flag=best.realism_flag,
            best_realistic_tag=None if best_ok is None else best_ok.tag,
            best_realistic_loss=np.nan if best_ok is None else best_ok[col],
            best_realistic_mean=np.nan if best_ok is None else best_ok[f'{V}__apl_effect_mean'],
            best_realistic_rho=np.nan if best_ok is None else best_ok[f'{V}__apl_effect_spearman']))
    return pd.DataFrame(out).sort_values('best_realistic_loss')


# ---------------------------------------------------------------------------- figures

def button_targets(template: str) -> Dict[str, str]:
    """{figure name: label} for every matrices button in the template; the label is the column's
    header in the best-models table (parameters joined by ', ') where the button sits there."""
    labels: Dict[str, str] = {}
    lines = template.split('\n')
    header: Optional[List[str]] = None
    for ln in lines:
        if ln.startswith('## '):
            header = None
        if ln.startswith('| statistic |'):
            header = [c.strip() for c in ln.strip().strip('|').split('|')]
        if '!button[' not in ln:
            continue
        cells = [c.strip() for c in ln.strip().strip('|').split('|')]
        for k, cell in enumerate(cells):
            for _, name in BUTTON.findall(cell):
                lab = header[k] if header and k < len(header) else name
                labels[name] = re.sub(r'\s*<br>\s*', ', ', re.sub(r'\{span=\d+\}', '', lab)).strip()
    return labels


def square(pairs: pd.Series, order: List[str]) -> np.ndarray:
    sq = np.array(H.square_from_pairs(pairs).reindex(index=order, columns=order).to_numpy(dtype=float))
    np.fill_diagonal(sq, np.nan)
    return sq


def draw(name: str, label: str, data_on: pd.Series, data_off: pd.Series, model: Optional[dict], out: Path) -> None:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    order = H.odor_order(H.APL16_ODORS)
    d_eff = H.apl_effect(data_on, data_off)
    rows = [('KCs', square(data_on, order), square(data_off, order), square(d_eff, order), None)]
    if model is not None:
        m_eff = H.apl_effect(model['on'], model['off'])
        rows.append(('model', square(model['on'], order), square(model['off'], order), square(m_eff, order), model))
    lim = max(np.nanmax(np.abs(r[3])) for r in rows)
    cmap_d, cmap_e = 'viridis', H.oklab_diverging_cmap()
    fig, axes = plt.subplots(len(rows), 3, figsize=(17, 4.9 * len(rows) + 1.0), squeeze=False,
        gridspec_kw=dict(hspace=0.32, wspace=0.32))
    for i, (who, on, off, eff, mod) in enumerate(rows):
        if who == 'KCs':
            titles = ['KCs, control flies\n(APL on)', 'KCs, APL output blocked (TNT)\n(APL off)', 'KCs: APL on minus APL off\n(mean {:+.3f})'.format(np.nanmean(eff[np.triu_indices(len(order), 1)]))]
        else:
            titles = ['model, APL on', 'model, APL off (acute)',
                'model: APL on minus APL off\n(loss {:.3f}, mean {:+.3f}, ρ {:.2f} with the KCs\')'.format(
                    mod['stats']['apl_effect_rmse'], mod['stats']['apl_effect_mean'], mod['stats']['apl_effect_spearman'])]
        for j, (mat, title) in enumerate(zip((on, off, eff), titles)):
            ax = axes[i, j]
            if j < 2:
                im = ax.imshow(mat, cmap=cmap_d, vmin=0, vmax=1)
                cb_label = 'cosine distance across KC responses' if who == 'KCs' else 'cosine distance across model KC spike counts'
            else:
                im = ax.imshow(mat, cmap=cmap_e, vmin=-lim, vmax=lim)
                cb_label = 'APL on minus APL off: cosine distance'
            ax.set_xticks(range(len(order))); ax.set_xticklabels(order, rotation=90, fontsize=8)
            ax.set_yticks(range(len(order))); ax.set_yticklabels(order, fontsize=8)
            ax.set_title(title, fontsize=10)
            cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
            cb.set_label(cb_label, fontsize=8); cb.ax.tick_params(labelsize=7)
    sup = label
    if model is not None and model.get('rates'):
        r = model['rates']
        f = lambda x: '—' if x is None or (isinstance(x, float) and np.isnan(x)) else f'{x:.3f}'
        sup += (f"\nresponse rate, APL on / off: {f(r.get('rate_on'))} / {f(r.get('rate_off'))} "
            f"(KCs {H.data_target('noise_ctrl_frac'):.3f} / {H.data_target('noise_tnt_frac'):.3f}, in baseline-noise units)")
        if model.get('flag'):
            sup += f"\nrealism flag: {model['flag']}"
    fig.suptitle(sup, fontsize=11)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=95, bbox_inches='tight')
    plt.close(fig)
    palette_png(out)


def palette_png(path: Path) -> None:
    """Rewrites a PNG as a 256-colour palette PNG (no dithering): about a third of the bytes, so that pages embedding
    a hundred of these figures (the Summary's buttons, each about 190 KB as drawn) stay a few MB."""
    from PIL import Image
    with Image.open(path) as im:
        q = im.convert('RGB').quantize(colors=256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
    q.save(path, optimize=True)


def make_figures(df: pd.DataFrame, data_on: pd.Series, data_off: pd.Series) -> List[str]:
    labels = {}
    for t in TEMPLATES:
        if t.exists():
            labels.update(button_targets(t.read_text()))
    made = []
    for name, label in labels.items():
        if name.startswith('stage__'):
            continue                    # a stage-target model's figure: reports/stage_matrices.py draws it
        out = OUT / 'matrices' / f'{name}.png'
        if name == 'data':
            draw(name, 'KC data (Yang\'s APL16 recordings): the control flies (APL on), APL output blocked (TNT) (APL off) and their difference',
                data_on, data_off, None, out)
            made.append(name)
            continue
        folder, _, tag = name.partition('__')
        pairs = model_pairs(RESULTS / folder).get(tag)
        if pairs is None:
            raise KeyError(f'button {name!r}: no saved distances for tag {tag!r} in results/{folder}')
        row = df[(df.folder == folder) & (df.tag == tag)]
        r = row.iloc[0] if len(row) else None
        model = dict(on=pairs[0], off=pairs[1], stats=H.apl_effect_stats(*pairs, H.apl_effect(data_on, data_off)),
            rates=None if r is None else dict(rate_on=r.rate_on, rate_off=r.rate_off),
            flag=r.realism_flag if r is not None and isinstance(r.realism_flag, str) else '')
        draw(name, f'{label}  ({folder}, {tag})', data_on, data_off, model, out)
        made.append(name)
    return made


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--no-figures', action='store_true')
    ap.add_argument('--only-figures', action='store_true')
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    data_on, data_off = H.yang_mean_rdm('TNT3c'), H.yang_mean_rdm('TNT')
    data = H.apl_effect(data_on, data_off)
    if args.only_figures:
        df = pd.read_csv(OUT / 'by_variant.csv')
    else:
        df = score_all(data, data_on, data_off)
        df.to_csv(OUT / 'by_variant.csv', index=False)
        best = best_by_experiment(df)
        best.to_csv(OUT / 'best_by_experiment.csv', index=False)
        new, old = df.realism_flag != '', df.realism_flag_zcrit != ''
        print(f'{len(df)} variants from {df.folder.nunique()} result folders; {int(new.sum())} flagged (against the KC data in '
              f'baseline-noise units; {int(old.sum())} against Yang\'s z: {int((new & ~old).sum())} newly flagged, '
              f'{int((old & ~new).sum())} cleared); {int(df.rate_on.isna().sum())} without response rates', flush=True)
        print(best.head(12).to_string(index=False, max_colwidth=45), flush=True)
    made = [] if args.no_figures else make_figures(df, data_on, data_off)
    (OUT / 'provenance.json').write_text(json.dumps(dict(generated=datetime.now(timezone.utc).isoformat(timespec='seconds'),
        script='kcq/apl_effect.py', host=subprocess.run(['hostname'], capture_output=True, text=True).stdout.strip(),
        **H.code_commits(), statistic='kcq.harness.apl_effect_stats (spike-count cosine; APL on minus acute APL off)',
        data='control flies (TNT3c) minus APL output blocked (TNT), cosine, mean over recordings (harness.yang_mean_rdm)',
        realism_bands=dict(rate_on=RATE_ON_BAND, rate_ratio_off_over_on=RATE_RATIO_BAND, rate_rho_min=RATE_RHO_MIN,
            odors_per_kc_tv_max=dict(on=opk_band('on', 'noise'), off=opk_band('off', 'noise')),
            data_units='baseline-noise units, above the registry\'s noise_threshold (realism_flag); Yang\'s z, above 1 z '
                '(realism_flag_zcrit)', noise_threshold=H.data_target('noise_threshold'),
            data_rate_ratio=dict(zip(('value', 'ci90'), data_rate_ratio('noise'))),
            zcrit_odors_per_kc_tv_max=dict(on=opk_band('on', 'z'), off=opk_band('off', 'z'))),
        figures=made, templates={str(t.relative_to(H.HERE)): _sha(t) for t in TEMPLATES if t.exists()}), indent=1,
        ensure_ascii=False) + '\n')
    print(f'-> {OUT} ({len(made)} figures)', flush=True)


if __name__ == '__main__':
    main()
