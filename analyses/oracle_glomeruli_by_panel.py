#!/usr/bin/env python3
"""The oracle glomeruli by panel (Tom's question of 2026-12-31): which glomeruli are overrepresented in the input to the
KCs that respond to several of a panel's odors, panel by panel, with the count free; which overlap; which panels are
alike. The specification: the shared directory's notes/dec31_oracle_by_panel_spec.txt (planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-12-31 10:53). Nothing is simulated or fitted: the best family's saved runs held
at each panel's operating point (E160's `setting_runs('family', ...)`: the hemibrain's wiring and its seven re-draws)
and the ORN input tables are read.

Panels (PANELS): of record megamat (17 odors), apl16 (16), validation2-15 (the six baseline flies' odors), kiwi and
control (8 stimuli each, their ORN input as measured, pyolfsysm's `natmix_orn_deltas`); beside validation2-22, kiwi-5
and control-5 (the mixtures' five components). `--without-mixtures` leaves the four mixture panels out, and the outputs
then say so. Every generator is made anew per table, so a panel's numbers do not depend on which others are read.

What is computed:
- A KC's responses: reading A, of record, two or more spikes in the saved spike counts (APL on of record, APL off
  beside); reading B, beside, E160's reading of record at megamat, validation2-15 and apl16.
- Enrichment, per glomerulus g: g's share of the claws of the KCs weighted by their co-responses, k (k - 1) / 2 for a KC
  at k odors, over its share of all the claws. Pooled over the wirings: the sums are pooled before the ratio.
- The null: the co-responses permuted among a wiring's KCs within classes of KC type and number of claws (E160's cap, 10
  or more pooled), N_PERM permutations by default_rng((0, j)) for wiring j, the same for every glomerulus, panel and
  reading. z is against the permutations' mean and SD; the threshold t is the 95th percentile over the permutations of
  the largest z among the scored glomeruli. The pooled table pools the b-th permutation of every wiring.
- A panel's set: the glomeruli with enrichment above 1 and z above t on the pooled table and on MIN_WIRINGS or more of
  the eight wirings singly; beside, its core, the eight largest enrichments, the lead form (E160's `class_shares` of the
  lead glomerulus) and the hemibrain against the range of its seven re-draws.
- The input side: `codrive` on each panel's own input, its set against stimuli shuffled over the glomeruli.
- Between panels: the glomeruli shared, the Jaccard index, the Spearman correlation of ln enrichment, and E183's
  cross-read with each panel's split-half yardstick.
- E14's own check on the APL16 runs with APL off, and the identities, which stop the run before any table if one fails.

Conventions where the specification leaves a choice (the cited script's; OPEN_ITEMS holds those that could change a set
or a class):
- "With ORN input in the panel": a finite, nonzero response to at least one of the panel's stimuli in the saved runs'
  own input (E184's `input_glomeruli` rule), the lab input's 36 glomeruli. The tables' further glomeruli (megamat's
  VA4 and VL1, validation2's DL4 and VM4) were not given to the runs.
- A KC's claws n_i are all its claws, those of the glomeruli without input too, in both shares.
- The input side takes the 36 glomeruli first and divides by each stimulus's largest among them. E17's
  `glomerulus_scores` needs the six esters, so `codrive` computes its 'codrive' column for any panel (the test and the
  identity on the APL16 input hold it to E17's).
- The cross-read's profile is 0 at the glomeruli not scored, as E183's is where unscored; its positives are the KCs at
  two or more odors against all the wiring's other KCs (E183's `read_on_t`), reading A, APL on.
- A split's halves are kcq.population_fit's `split_halves(n, 1, s)`: default_rng(s) and one permutation; the first half,
  floor(n / 2) stimuli in the panel's order here, gives the profile and the rest are read; the halves exchanged beside.
  A panel whose yardstick is 0.5 or less has no `kept`.
- z takes the permutations' SD with n - 1; a glomerulus without a finite spread has no z and is never overrepresented
  (none of the scored ones by the record; some by enrichment_1 with k permuted, on single wirings only).
- The lead glomerulus is E160's (`kc_classes`: the claw with the largest drive with APL on, summed over the panel's
  odors), for APL off too.

Outputs (results/oracle_glomeruli_by_panel/ in the shared directory, or --out-dir): enrichment.csv, sets.json,
between_panels.csv, input_side.csv, e14_check.csv, identities.json, provenance.json. The tables of the note are printed
from these files at the end of a run, and by `--tables` alone.

Usage (from the repository root; under a minute and 1 GB on atlas):
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m analyses.oracle_glomeruli_by_panel
        [--out-dir DIR] [--without-mixtures] [--tables]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import resource
import socket
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from analyses import E183_step0 as S0
from experiments import E160_coresponders as E160
from experiments import E184_glomerulus_apl_fit as E184
from experiments.E11_coincidence_claw_inhibition import FRUITY, SMALL, shared_drive_glomeruli
from experiments.E14_oracle_coresponders import coresponders
from kcq import harness as H
from kcq import population_fit as P

NAME = 'oracle_glomeruli_by_panel'
SCRIPT = f'analyses/{NAME}.py'
SPEC = 'notes/dec31_oracle_by_panel_spec.txt'
WIRINGS: Tuple[str, ...] = E160.WIRINGS
S_WIRINGS: Tuple[str, ...] = E160.S_WIRINGS
T_WIRINGS: Tuple[str, ...] = E160.T_WIRINGS
REAL = E160.REAL
POOLED = 'pooled'
MIXTURES = 'mixtures'

N_PERM = 2000
SEED = 0
PERCENTILE = 95.0
MIN_WIRINGS = 6                     # of the eight, singly
N_TOP = 8
N_SHUFFLES = 2000
N_SPLITS = 20
MIN_K = 2                           # the KCs the cross-read ranks, and the reading beside 'k >= 2'
KEPT_MIN = 0.5
TOL = 1e-9
# the eight shared-drive glomeruli of E11 (and E14, E15), in E11's order
SHARED_DRIVE_EIGHT: Tuple[str, ...] = ('DM2', 'VM2', 'DM1', 'DM6', 'VM7d', 'DM4', 'VM3', 'VA2')
LEFT_OUT = 'left out by --without-mixtures, with their identities'
APPROX_NOTE = "paa, euc and -aPine: the model's ORN input is within 1 log10 unit of the flies' concentrations"
OPEN_ITEMS: Tuple[str, ...] = (
    "enrichment_1's set (beside): the specification gives no null for it. Two are written: 'enrichment_1, w permuted' "
    "(the record's z and t, since a fixed share_k1 cancels in z, with enrichment_1 above 1 in place of enrichment) and "
    "'enrichment_1, k permuted' (a KC's number of odors permuted, so share_k1 moves with share_co). They can differ.",
    "the yardstick: the specification does not say which half of a split gives the profile. The first half (floor(n / "
    "2) of the permuted stimuli) gives it for the record; the class with the halves exchanged is beside it "
    "(class_halves_exchanged) and can differ where a panel keeps about half of the yardstick. No set depends on it.",
)
VALIDATION2_15: Tuple[str, ...] = ('EtOct', '1p3one', 'paa', 'long', '1-3ol', '1o3one', 'ger', 'Z4-7al', 'mchav',
                                   '-bCar', 'PEA', 'guai', 'B-myr', 'bbenz', '2-mib')
# the top eight by codrive, in order (the specification's section 8)
CODRIVE_TOP: Dict[str, Tuple[str, ...]] = {
    'megamat': ('VM2', 'DM2', 'VM7d', 'DM1', 'DC2', 'DM6', 'VM5d', 'VM5v'),
    'apl16': ('DM1', 'VM7d', 'VM2', 'DM2', 'VM5d', 'DM4', 'DM6', 'VM5v'),
    'validation2-22': ('DM1', 'DP1m', 'VM7d', 'DM4', 'VM5v', 'D', 'DL2v', 'VM2'),
    'kiwi': ('VM2', 'DM2', 'VM7d', 'DM1', 'DM4', 'DM5', 'VC3', 'DP1m'),
    'control': ('VM7d', 'VC3', 'DM1', 'VM5d', 'DM2', 'VM2', 'DP1m', 'DL2d'),
}


@dataclass(frozen=True)
class Panel:
    """One panel of stimuli.

    Attributes:
        name: the panel's name in every output.
        inp: the saved runs' input ('megamat', 'apl16', 'validation2', 'mixtures').
        odors: its stimuli, by abbreviation.
        of: the panel of record it stands beside ('' for a panel of record).
        reading_b: E160's reading of record for it ('' where reading B is not read).
    """
    name: str
    inp: str
    odors: Tuple[str, ...]
    of: str = ''
    reading_b: str = ''

    @property
    def mixture(self) -> bool:
        return self.inp == MIXTURES

    @property
    def note(self) -> str:
        return APPROX_NOTE if self.name == 'apl16' else ''


def _panels() -> Tuple[Panel, ...]:
    from data_prep import stage_population_data as D
    return (Panel('megamat', 'megamat', tuple(D.MEGAMAT_ODORS), reading_b='megamat/kc_soma'),
            Panel('apl16', 'apl16', tuple(H.APL16_ODORS), reading_b='apl16/on'),
            Panel('validation2-15', 'validation2', VALIDATION2_15, reading_b='validation2/k'),
            Panel('kiwi', MIXTURES, tuple(D.KMIX_ODORS)),
            Panel('control', MIXTURES, tuple(D.CMIX_ODORS)),
            Panel('validation2-22', 'validation2', tuple(D.VALIDATION2_ODORS), of='validation2-15'),
            Panel('kiwi-5', MIXTURES, tuple(D.KMIX_ODORS[:5]), of='kiwi'),
            Panel('control-5', MIXTURES, tuple(D.CMIX_ODORS[:5]), of='control'))


PANELS: Tuple[Panel, ...] = _panels()


class MissingRun(FileNotFoundError):
    """A panel's saved run is not on this host or in the archive (the panel stops; nothing is run again)."""


@dataclass
class WiringData:
    """What is read of one panel's saved run on one wiring: the KCs' types, their claws per glomerulus (KCs x
    glomeruli), whether each responds to each stimulus with APL on and off (KCs x stimuli; None where the run holds no
    APL off), their numbers of odors by reading B (None where not read) and their lead glomeruli."""
    kc_type: np.ndarray
    claws: pd.DataFrame
    on: pd.DataFrame
    off: Optional[pd.DataFrame] = None
    k_b: Optional[np.ndarray] = None
    lead: Optional[pd.Series] = None
    run: dict = field(default_factory=dict)

    @property
    def n_claws(self) -> np.ndarray:
        return self.claws.to_numpy().sum(axis=1)

    def k(self, condition: str = 'on', reading: str = 'A') -> Optional[np.ndarray]:
        """Each KC's number of the panel's stimuli responded to (None where the reading or condition is not there)."""
        if reading == 'B':
            return self.k_b if condition == 'on' else None
        x = self.on if condition == 'on' else self.off
        return None if x is None else x.to_numpy(dtype=float).sum(axis=1)


@dataclass
class PanelData:
    """A panel's data on every wiring, the runs' own ORN input on its stimuli and the glomeruli scored."""
    panel: Panel
    wirings: Dict[str, WiringData]
    orn: pd.DataFrame
    scored: List[str]

    @property
    def glomeruli(self) -> List[str]:
        return list(next(iter(self.wirings.values())).claws.columns)


# ---------------------------------------------------------------------------
# the statistic, the null and the set

def co_responses(k: np.ndarray) -> np.ndarray:
    """A KC's co-responses, k (k - 1) / 2 for a KC that responds to k stimuli."""
    k = np.asarray(k, dtype=float)
    return k * (k - 1) / 2


def kc_strata(kc_type: Sequence[str], n_claws: Sequence[float]) -> np.ndarray:
    """The null's classes: KC type by number of claws (E160's N_CLAWS_CAP or more pooled), as labels."""
    n = np.minimum(np.asarray(n_claws).astype(int), E160.N_CLAWS_CAP)
    return np.array([f'{t}|{c:02d}' for t, c in zip(np.asarray(kc_type).astype(str), n)])


def permutations(strata: Sequence[str], j: int, n_perm: int = N_PERM) -> np.ndarray:
    """`n_perm` permutations of a wiring's KCs within `strata` (n_perm x KCs, positions), by default_rng((SEED, j)):
    row b gives KC i the values of KC perm[b, i]. They depend on the KCs' classes and the wiring alone."""
    s = np.asarray(strata)
    rng = np.random.default_rng((SEED, int(j)))
    out = np.empty((int(n_perm), len(s)), dtype=np.int32)
    for c in np.unique(s):
        ix = np.flatnonzero(s == c).astype(np.int32)
        out[:, ix] = rng.permuted(np.tile(ix, (int(n_perm), 1)), axis=1)
    return out


@dataclass
class Sums:
    """The claw sums one table needs, on one wiring or pooled (`pool`): all the KCs' claws, those weighted by w and
    those of the KCs at one stimulus, per glomerulus and in all, each weighted sum also under every permutation."""
    claws: np.ndarray
    n: float
    co: np.ndarray
    n_co: float
    one: np.ndarray
    n_one: float
    co_perm: np.ndarray
    n_co_perm: np.ndarray
    one_perm: np.ndarray
    n_one_perm: np.ndarray


def wiring_sums(claws: np.ndarray, w: np.ndarray, k: np.ndarray, perm: np.ndarray) -> Sums:
    """One wiring's `Sums`: `claws` KCs x glomeruli, `w` the KCs' weights, `k` their numbers of stimuli (for the KCs at
    one stimulus), `perm` the permutations. Claws and weights are whole numbers, so the sums are exact."""
    C = np.asarray(claws, dtype=float)
    w = np.asarray(w, dtype=float)
    one = (np.asarray(k, dtype=float) == 1).astype(float)
    n = C.sum(axis=1)
    A = np.column_stack([C, n])
    wp, op = w[perm] @ A, one[perm] @ A
    return Sums(C.sum(axis=0), float(n.sum()), w @ C, float(w @ n), one @ C, float(one @ n), wp[:, :-1], wp[:, -1],
                op[:, :-1], op[:, -1])


def pool(sums: Sequence[Sums]) -> Sums:
    """Several wirings' sums added (the b-th permutation of each wiring with the b-th of the others)."""
    return Sums(*(sum(getattr(s, f) for s in sums) for f in Sums.__dataclass_fields__))


def _ratio(a, b):
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.asarray(a, dtype=float) / np.asarray(b, dtype=float)


def against_null(obs: np.ndarray, perm: np.ndarray, scored: np.ndarray) -> Tuple[np.ndarray, float]:
    """(z, t): each glomerulus's observed value against its permutations' mean and SD, and the PERCENTILE-th percentile
    over the permutations of the largest z among the `scored` glomeruli. NaN without a spread."""
    with np.errstate(invalid='ignore'):
        mean, sd = perm.mean(axis=0), perm.std(axis=0, ddof=1)
        sd = np.where(sd > 0, sd, np.nan)
        z = (obs - mean) / sd
        zp = ((perm - mean) / sd)[:, scored]
    zp = zp[:, np.isfinite(zp).all(axis=0)]
    return z, float(np.percentile(zp.max(axis=1), PERCENTILE)) if zp.shape[1] else float('nan')


def table(s: Sums, glomeruli: Sequence[str], scored: Sequence[str]) -> pd.DataFrame:
    """One table (a wiring's or the pooled one), a row per glomerulus: its claws, the shares, the enrichment with z, t
    and whether it is overrepresented (scored glomeruli only), and enrichment_1 with its two readings of the null
    (OPEN_ITEMS)."""
    m = np.isin(np.asarray(glomeruli), list(scored))
    all_, co, one = _ratio(s.claws, s.n), _ratio(s.co, s.n_co), _ratio(s.one, s.n_one)
    enr, enr1 = _ratio(co, all_), _ratio(co, one)
    co_p = _ratio(s.co_perm, s.n_co_perm[:, None])
    z, t = against_null(enr, _ratio(co_p, all_), m)
    z1, t1 = against_null(enr1, _ratio(co_p, _ratio(s.one_perm, s.n_one_perm[:, None])), m)
    return pd.DataFrame(dict(glomerulus=list(glomeruli), scored=m, claws=s.claws.astype(int), share_all=all_,
                             share_co=co, enrichment=enr, z=z, t=t, over=m & (enr > 1) & (z > t), share_k1=one,
                             enrichment_1=enr1, over_1_w=m & (enr1 > 1) & (z > t), z_1_k=z1, t_1_k=t1,
                             over_1_k=m & (enr1 > 1) & (z1 > t1)))


def set_of(tables: Mapping[str, pd.DataFrame], over: str = 'over') -> Tuple[List[str], pd.Series]:
    """(the set, the wirings passing per glomerulus): the glomeruli overrepresented (column `over`) on the pooled table
    and on MIN_WIRINGS or more of the wirings singly, by falling enrichment."""
    n = sum(t.set_index('glomerulus')[over].astype(int) for w, t in tables.items() if w != POOLED)
    p = tables[POOLED].set_index('glomerulus')
    col = 'enrichment' if over == 'over' else 'enrichment_1'
    ok = p[p[over] & (n.reindex(p.index) >= MIN_WIRINGS)].sort_values(col, ascending=False, kind='stable')
    return [str(g) for g in ok.index], n


def fewest_holding_half(values: pd.Series) -> List[str]:
    """The fewest labels, by falling value, that hold half of the values' sum."""
    v = values.sort_values(ascending=False, kind='stable')
    if not len(v) or not v.sum() > 0:
        return []
    return [str(g) for g in v.index[:int(np.searchsorted(v.cumsum().to_numpy(), v.sum() / 2 * (1 - 1e-12))) + 1]]


_PERMS: Dict[Tuple[int, int, str], np.ndarray] = {}


def _perms(d: WiringData, w: str) -> np.ndarray:
    st = kc_strata(d.kc_type, d.n_claws)
    key = (WIRINGS.index(w), N_PERM, hashlib.sha256('\n'.join(st).encode()).hexdigest())
    if key not in _PERMS:
        _PERMS[key] = permutations(st, WIRINGS.index(w), N_PERM)
    return _PERMS[key]


def enrichment_tables(data: PanelData, condition: str = 'on', reading: str = 'A',
                      weight: Callable[[np.ndarray], np.ndarray] = co_responses) -> Optional[Dict[str, pd.DataFrame]]:
    """A panel's tables per wiring and pooled for one condition, reading and weight on a KC's number of stimuli (None
    where a wiring's run lacks the condition or the reading)."""
    sums = {}
    for w, d in data.wirings.items():
        k = d.k(condition, reading)
        if k is None:
            return None
        sums[w] = wiring_sums(d.claws.to_numpy(), weight(k), k, _perms(d, w))
    sums[POOLED] = pool(list(sums.values()))
    return {w: table(s, data.glomeruli, data.scored) for w, s in sums.items()}


def lead_form(data: PanelData, condition: str, reading: str) -> Dict[str, pd.Series]:
    """E160's lead form per wiring and pooled: the share of the co-responses held by the KCs each glomerulus leads, over
    their share of the KCs (`class_shares`; pooled: the KCs and co-responses summed over the wirings first)."""
    out, parts = {}, []
    for w, d in data.wirings.items():
        sh = E160.class_shares(d.lead, pd.Series(d.k(condition, reading), index=d.lead.index)).set_index('value')
        out[w] = sh['coresponses_over_kcs']
        parts.append(sh[['n_kcs', 'coresponses']])
    t = pd.concat(parts).groupby(level=0).sum()
    with np.errstate(invalid='ignore'):
        out[POOLED] = (t['coresponses'] / t['coresponses'].sum()) / (t['n_kcs'] / t['n_kcs'].sum())
    return out


# ---------------------------------------------------------------------------
# the input side

def normalized_input(orn: pd.DataFrame) -> pd.DataFrame:
    """x of E11 and E17: the input rectified, each stimulus divided by its largest glomerulus."""
    x = orn.clip(lower=0)
    return (x / x.max(axis='index').replace(0, np.nan)).fillna(0)


def codrive(x: np.ndarray) -> np.ndarray:
    """E17's codrive over the last axis (stimuli): the sum over pairs of stimuli of the smaller of the two values (with
    the values sorted falling, the j-th is the smaller one of j - 1 pairs)."""
    v = np.sort(np.asarray(x, dtype=float), axis=-1)[..., ::-1]
    return v @ np.arange(v.shape[-1], dtype=float)


def input_side(orn: pd.DataFrame) -> Tuple[pd.DataFrame, dict]:
    """The input side of one panel (glomeruli x stimuli): per glomerulus its codrive, rank and whether it is in the set
    (above the PERCENTILE-th percentile of the largest codrive over N_SHUFFLES shuffles of each stimulus over the
    glomeruli, default_rng(0)), in the top eight and among the fewest that hold half of the summed codrive."""
    x = normalized_input(orn)
    c = pd.Series(codrive(x.to_numpy()), index=[str(g) for g in x.index])
    rng = np.random.default_rng(SEED)
    X = np.broadcast_to(x.to_numpy(), (N_SHUFFLES,) + x.shape)
    t = float(np.percentile(codrive(rng.permuted(X, axis=1)).max(axis=1), PERCENTILE))
    order = [str(g) for g in c.sort_values(ascending=False, kind='stable').index]
    half = fewest_holding_half(c)
    df = pd.DataFrame(dict(glomerulus=c.index, codrive=c.to_numpy(), codrive_rank=[order.index(g) + 1 for g in c.index],
                           threshold=t, in_input_set=(c > t).to_numpy(), in_top_eight=c.index.isin(order[:N_TOP]),
                           in_half=c.index.isin(half)))
    return df, dict(set=[g for g in order if c[g] > t], threshold=t, top_eight=order[:N_TOP], half=half)


# ---------------------------------------------------------------------------
# between panels

def spearman(a: Sequence[float], b: Sequence[float]) -> float:
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    ok = ~(np.isnan(a) | np.isnan(b))
    if ok.sum() < 3 or len(np.unique(a[ok])) < 2 or len(np.unique(b[ok])) < 2:
        return float('nan')
    return float(stats.spearmanr(a[ok], b[ok])[0])


def jaccard(a: Sequence[str], b: Sequence[str]) -> float:
    u = set(a) | set(b)
    return len(set(a) & set(b)) / len(u) if u else float('nan')


def _ln(x) -> np.ndarray:
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.log(np.asarray(x, dtype=float))


def profile(data: PanelData, stimuli: Optional[Sequence[int]] = None) -> pd.Series:
    """The cross-read's profile: ln enrichment (reading A, APL on) pooled over S_WIRINGS, on all the panel's stimuli or
    the given positions, clipped at +-ln 4 (E183's CLIP); the scored glomeruli only."""
    num, den, claws, n = 0.0, 0.0, 0.0, 0.0
    for w in S_WIRINGS:
        d = data.wirings[w]
        r = d.on.to_numpy(dtype=float)
        c = co_responses((r if stimuli is None else r[:, list(stimuli)]).sum(axis=1))
        C = d.claws.to_numpy()
        num, den, claws, n = num + c @ C, den + c @ d.n_claws, claws + C.sum(axis=0), n + d.n_claws.sum()
    e = pd.Series(_ln(_ratio(_ratio(num, den), _ratio(claws, n))), index=data.glomeruli)
    return e.reindex(data.scored).clip(-S0.CLIP, S0.CLIP)


def cross_read(prof: pd.Series, data: PanelData, stimuli: Optional[Sequence[int]] = None) -> float:
    """The area under the curve of a profile summed over a KC's claws (E183's `kc_score`) for the panel's KCs at MIN_K
    or more stimuli (all, or the given positions) against the wiring's other KCs: the mean over T_WIRINGS."""
    out = []
    for w in T_WIRINGS:
        d = data.wirings[w]
        r = d.on.to_numpy(dtype=float)
        k = (r if stimuli is None else r[:, list(stimuli)]).sum(axis=1)
        out.append(S0.auc(S0.kc_score(d.claws, prof), k >= MIN_K))
    return float(np.mean(out))


def yardstick(data: PanelData) -> dict:
    """The diagonal's yardstick: over N_SPLITS splits of the panel's stimuli, the first half's profile on S reads the
    other half's KCs on T; the median, with the range and the median with the halves exchanged beside."""
    v, x = [], []
    for s in range(N_SPLITS):
        a, b = P.split_halves(len(data.panel.odors), 1, s)[0]
        v.append(cross_read(profile(data, a), data, b))
        x.append(cross_read(profile(data, b), data, a))
    return dict(median=float(np.median(v)), low=float(np.min(v)), high=float(np.max(v)), exchanged=float(np.median(x)))


def kept(auc: float, own: float) -> float:
    """What a cross-read keeps of the read panel's own yardstick, both above chance (NaN for a yardstick at chance)."""
    return (auc - 0.5) / (own - 0.5) if own > 0.5 else float('nan')


def kept_class(kept_ab: float, kept_ba: float) -> str:
    """'alike' where both directions keep KEPT_MIN or more, 'apart' where neither does, else 'one-sided'; 'not classed'
    where a yardstick leaves one undefined."""
    if not (np.isfinite(kept_ab) and np.isfinite(kept_ba)):
        return 'not classed'
    n = int(kept_ab >= KEPT_MIN) + int(kept_ba >= KEPT_MIN)
    return ('apart', 'one-sided', 'alike')[n]


def between_panels(data: Mapping[str, PanelData], sets: Mapping[str, Sequence[str]],
                   pooled: Mapping[str, pd.DataFrame]) -> pd.DataFrame:
    """A row per pair of panels of record: the glomeruli their sets share, the Jaccard index, the Spearman correlation
    of ln enrichment over the glomeruli scored in both, the cross-read both ways beside the read panel's yardstick, what
    each keeps of it, and the class."""
    names = list(data)
    prof = {n: profile(data[n]) for n in names}
    yard = {n: yardstick(data[n]) for n in names}
    rows = []
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            ea, eb = (pooled[n].set_index('glomerulus')['enrichment'] for n in (a, b))
            both = [g for g in data[a].scored if g in set(data[b].scored)]
            row = dict(panel_a=a, panel_b=b, shared=' '.join(g for g in sets[a] if g in set(sets[b])),
                       n_a=len(sets[a]), n_b=len(sets[b]), jaccard=jaccard(sets[a], sets[b]),
                       spearman_ln_enrichment=spearman(_ln(ea[both]), _ln(eb[both])), n_scored_in_both=len(both),
                       n_shared_odors=len(set(data[a].panel.odors) & set(data[b].panel.odors)))
            for x, y, lab in ((a, b, 'a_reads_b'), (b, a, 'b_reads_a')):
                v, own = cross_read(prof[x], data[y]), yard[y]
                row.update({f'auc_{lab}': v, f'yardstick_{lab}': own['median'], f'yardstick_low_{lab}': own['low'],
                            f'yardstick_high_{lab}': own['high'], f'kept_{lab}': kept(v, own['median']),
                            f'yardstick_exchanged_{lab}': own['exchanged'],
                            f'kept_exchanged_{lab}': kept(v, own['exchanged'])})
            row['class'] = kept_class(row['kept_a_reads_b'], row['kept_b_reads_a'])
            row['class_halves_exchanged'] = kept_class(row['kept_exchanged_a_reads_b'], row['kept_exchanged_b_reads_a'])
            row['note'] = '; '.join(sorted({data[n].panel.note for n in (a, b)} - {''}))
            rows.append(row)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# E14's own check

def e14_rows(data: PanelData) -> pd.DataFrame:
    """On the APL16 runs with APL off (reading A), per wiring and pooled: the KCs that respond to a fruity and to a
    small ester (E14's `coresponders`) against the other APL-off responders, by the share with a claw from the eight
    shared-drive glomeruli and the mean number of such claws; E14's own values in its claw-dynamics models beside, from
    its saved tables."""
    parts = {'co-responders': [], 'other APL-off responders': []}
    rows = []

    def row(model, wiring, group, x):
        return dict(model=model, wiring=wiring, group=group, n=len(x),
                    share_with_claw=float((x['eight'] > 0).mean()) if len(x) else np.nan,
                    mean_claws_from_eight=float(x['eight'].mean()) if len(x) else np.nan,
                    mean_claws=float(x['n'].mean()) if len(x) else np.nan, note=data.panel.note)

    for w, d in data.wirings.items():
        C = set(coresponders(d.off, FRUITY, SMALL))
        ids = np.asarray(d.off.index.get_level_values('kc_id')).astype(int)
        t = pd.DataFrame(dict(eight=d.claws[[g for g in SHARED_DRIVE_EIGHT if g in d.claws]].to_numpy().sum(axis=1),
                              n=d.n_claws, c=[i in C for i in ids], k=d.k('off')))
        for g, x in (('co-responders', t[t.c]), ('other APL-off responders', t[~t.c & (t.k > 0)])):
            rows.append(row('best family', w, g, x))
            parts[g].append(x)
    rows += [row('best family', POOLED, g, pd.concat(x)) for g, x in parts.items()]
    for base in ('claw-dynamics', 'claw-dynamics_coinc3'):
        f = H.shared_dir() / 'results' / 'E14_oracle_coresponders' / f'coresponder_properties_{base}.csv'
        if f.exists():
            s = pd.read_csv(f, index_col=0)
            rows += [dict(model=f'{base} (E14)', wiring=REAL, group=g, n=int(s.loc[g, 'n']),
                          share_with_claw=float(s.loc[g, 'frac with >=1 shared-glom claw']),
                          mean_claws_from_eight=float(s.loc[g, 'shared-glom claws']),
                          mean_claws=float(s.loc[g, 'n_claws']), note=data.panel.note) for g in parts]
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# reading the inputs and the saved runs

class Source:
    """The ORN input tables and the saved runs of the panels read (all of PANELS, or those without the mixtures), each
    read once."""

    def __init__(self, with_mixtures: bool = True):
        self.with_mixtures = bool(with_mixtures)
        self._data: Dict[str, Dict[str, PanelData]] = {}
        self._orn: Dict[str, pd.DataFrame] = {}
        self.files: Dict[str, dict] = {}
        self.stopped: Dict[str, str] = {}

    def panels(self) -> List[Panel]:
        return [p for p in PANELS if self.with_mixtures or not p.mixture]

    def orn_table(self, inp: str) -> pd.DataFrame:
        """An input's ORN table on the APL16 input's 36 glomeruli, columns by abbreviation."""
        if inp not in self._orn:
            from pyolfsysm.mb_model import megamat_orn_deltas, validation2_orn_deltas
            lab = H.apl16_orn_deltas()
            if inp == 'apl16':
                t = lab
            elif inp == MIXTURES:
                from experiments import E134_population_baseline as E134
                t = E134.mixture_input()        # natmix_orn_deltas(), as measured, on the two panels' stimuli
            else:
                t = {'megamat': megamat_orn_deltas, 'validation2': validation2_orn_deltas}[inp]()
            self._orn[inp] = H.abbrev_columns(t).loc[list(lab.index)]
        return self._orn[inp]

    def orn(self, panel: Panel) -> pd.DataFrame:
        return self.orn_table(panel.inp)[list(panel.odors)]

    def runs(self, inp: str) -> Dict[str, object]:
        """The best family's saved runs on an input, on every wiring (MissingRun if one is not saved)."""
        runs = E160.setting_runs('family', inp, WIRINGS)
        lack = [w for w in WIRINGS if w not in runs]
        if lack:
            raise MissingRun(f"the best family's saved runs on {inp}: none for {', '.join(lack)}")
        return {w: runs[w] for w in WIRINGS}

    def data(self, panel: Panel) -> PanelData:
        """A panel's data (every panel of its input is extracted at once, and the runs are let go)."""
        if panel.inp not in self._data:
            runs = self.runs(panel.inp)
            self.files[panel.inp] = {w: dict(tag=r.tag, source=r.source, files=r.files) for w, r in runs.items()}
            self._data[panel.inp] = {p.name: panel_data(p, runs) for p in self.panels() if p.inp == panel.inp}
        return self._data[panel.inp][panel.name]


def panel_data(panel: Panel, runs: Mapping[str, object]) -> PanelData:
    """One panel's `PanelData` from its input's saved runs."""
    from kcq import stage_readings as R
    odors = list(panel.odors)
    glomeruli = sorted({str(g) for r in runs.values() for g in np.asarray(r.meta['claw_glomerulus'])})
    out = {}
    for w, run in runs.items():
        resp = {c: E160.responses(R.stage_changes(run, 'kc_soma', c, odors), E160.MODEL_SPIKES, True)
                for c in ('on', 'off') if 'spike_counts' in run.conditions.get(c, {})}
        ix = resp['on'].index
        kcs = np.asarray(ix.get_level_values('kc_id'))
        if 'off' in resp and not resp['off'].index.equals(ix):
            raise RuntimeError(f'{run.tag}: the KCs differ between APL on and off')
        claws = S0.claws_per_glomerulus(run.meta['kc_of_claw'], run.meta['claw_glomerulus'], kcs, glomeruli)
        if int(claws.to_numpy().sum()) != len(run.meta['kc_of_claw']):
            raise RuntimeError(f"{run.tag}: claws of KCs that are not in the spike counts")
        k_b = None
        if panel.reading_b:
            if set(E160.reading_odors(panel.reading_b)) != set(odors):
                raise RuntimeError(f"{panel.name}: not the odors of E160's {panel.reading_b}")
            b = E160.values_at(run, panel.reading_b, w).responds[odors]
            if not np.array_equal(np.asarray(b.index.get_level_values('kc_id')), kcs):
                raise RuntimeError(f"{run.tag}: E160's reading returns other KCs")
            k_b = b.to_numpy(dtype=float).sum(axis=1)
        out[w] = WiringData(kc_type=np.asarray(ix.get_level_values('kc_type')).astype(str), claws=claws,
                            on=resp['on'], off=resp.get('off'), k_b=k_b,
                            lead=E160.kc_classes(run, odors, resp['on'])['lead_glomerulus'], run=dict(tag=run.tag))
    orn = runs[REAL].orn[odors].astype(float)
    v = orn.to_numpy()
    with_input = [str(g) for g, ok in zip(orn.index, (np.isfinite(v) & (v != 0)).any(axis=1)) if ok]
    return PanelData(panel, out, orn, E184.select_free(out[REAL].claws.sum(axis=0), with_input))


# ---------------------------------------------------------------------------
# the identities

def _results_file(*parts: str) -> Path:
    return H.shared_dir().joinpath('results', *parts)


def identity_lead_form(data: PanelData) -> float:
    """The lead form under reading B on megamat against E160's saved part_w_shares.csv (the family's rows of the lead
    glomerulus, every column, every wiring): the largest absolute difference (infinite where the glomeruli differ)."""
    saved = pd.read_csv(_results_file('E160_coresponders', 'part_w_shares.csv'), float_precision='round_trip')
    if 'reading' in saved:
        saved = saved[saved.reading == 'megamat/kc_soma']
    saved = saved[(saved.model == 'family') & (saved.cls == 'lead_glomerulus')]
    worst = 0.0
    for w, d in data.wirings.items():
        got = E160.class_shares(d.lead, pd.Series(d.k_b, index=d.lead.index)).set_index('value').sort_index()
        want = saved[saved.wiring == w].set_index('value').sort_index()
        if not got.index.equals(want.index):
            return float('inf')
        worst = max(worst, float(np.abs(got.to_numpy(dtype=float) - want[got.columns].to_numpy(dtype=float)).max()))
    return worst


def identities(src: Source) -> List[dict]:
    """The specification's identities (section 8; the planted ones are the test's), each with its state: 'pass', 'fail'
    or 'left out'."""
    rows = []

    def add(name: str, ok: bool, got, want) -> None:
        rows.append(dict(identity=name, state='pass' if ok else 'fail', got=got, expected=want))

    by_name = {p.name: p for p in PANELS}
    got = [str(g) for g in shared_drive_glomeruli(H.apl16_orn_deltas()).index]
    add("the eight shared-drive glomeruli (E11's rule on the APL16 input), in order", got == list(SHARED_DRIVE_EIGHT),
        got, list(SHARED_DRIVE_EIGHT))
    saved = pd.read_csv(_results_file('E17_panel_general_apl', 'glomerulus_scores.csv'), index_col=0,
                        float_precision='round_trip')['codrive']
    x = normalized_input(src.orn(by_name['apl16']))
    same = sorted(map(str, x.index)) == sorted(map(str, saved.index))
    diff = float(np.abs(codrive(x.to_numpy()) - saved.reindex(x.index).to_numpy()).max()) if same else float('inf')
    add("codrive on the APL16 input against the saved glomerulus scores (E17), largest difference", diff <= TOL, diff,
        f'<= {TOL:g}')
    for name, want in CODRIVE_TOP.items():
        lab = f'the top eight by codrive, in order: {name}'
        if by_name[name].mixture and not src.with_mixtures:
            rows.append(dict(identity=lab, state='left out', got=None, expected=list(want)))
            continue
        x = normalized_input(src.orn(by_name[name]))
        c = pd.Series(codrive(x.to_numpy()), index=x.index).sort_values(ascending=False, kind='stable')
        got = [str(g) for g in c.index[:N_TOP]]
        add(lab, got == list(want), got, list(want))
    try:
        diff = identity_lead_form(src.data(by_name['megamat']))
    except MissingRun as e:
        diff = str(e)
    add("the lead form under E160's reading on megamat against its saved table, largest difference",
        not isinstance(diff, str) and diff <= TOL, diff, f'<= {TOL:g}')
    return rows


def beside_checks(src: Source, data: Mapping[str, PanelData]) -> List[dict]:
    """Checks beside the identities, recorded and not gating: the saved runs' own ORN input is the table's, their tags
    are those of E160's inventory, and every panel's wirings have the same claws."""
    rows = []
    inv = pd.read_csv(_results_file('E160_coresponders', 'inventory.csv')).set_index('key')
    first = next(iter(data.values()))
    for name, d in data.items():
        diff = float(np.abs(d.orn.to_numpy() - src.orn(d.panel).reindex(d.orn.index).to_numpy()).max())
        rows.append(dict(check=f"{name}: the runs' ORN input against the table, largest difference", ok=diff <= TOL,
                         got=diff))
        tags = {w: inv['tag'].get(f'saved_family_{d.panel.inp}_{w}'.lower()) for w in d.wirings}
        rows.append(dict(check=f"{name}: the runs are those of the saved inventory (E160)",
                         ok=all(str(tags[w]) == x.run['tag'] for w, x in d.wirings.items()), got=tags))
        rows.append(dict(check=f"{name}: the same claws per KC and glomerulus as {first.panel.name}'s runs",
                         ok=all(x.claws.equals(first.wirings[w].claws) for w, x in d.wirings.items()), got=None))
    return rows


# ---------------------------------------------------------------------------
# the outputs

def panel_outputs(d: PanelData, inp: pd.DataFrame) -> Tuple[pd.DataFrame, dict, Dict[str, List[str]]]:
    """One panel's rows of enrichment.csv, its record in sets.json and its sets per reading ('A, APL on' is the
    record's)."""
    frames, sets = [], {}
    rec: dict = {}
    k2 = lambda k: (np.asarray(k) >= MIN_K).astype(float)
    for label, cond, reading, weight in (('A, APL on', 'on', 'A', co_responses),
                                         ('A, APL off', 'off', 'A', co_responses),
                                         ('B, APL on', 'on', 'B', co_responses),
                                         ('A, APL on, k >= 2', 'on', 'A', k2)):
        tabs = enrichment_tables(d, cond, reading, weight)
        if tabs is None:
            continue
        members, n = set_of(tabs)
        sets[label] = members
        lead = lead_form(d, cond, reading) if weight is co_responses else {}
        for w, t in tabs.items():
            t = t.copy()
            t.insert(0, 'wiring', w)
            t['lead_form'] = t['glomerulus'].map(lead[w]) if lead else np.nan
            t['wirings_passing'] = t['glomerulus'].map(n) if w == POOLED else np.nan
            t['in_set'] = t['glomerulus'].isin(members) if w == POOLED else np.nan
            t.insert(0, 'reading', label)
            frames.append(t)
        if label != 'A, APL on':
            continue
        p = tabs[POOLED].set_index('glomerulus')
        for key, over in (('enrichment_1, w permuted', 'over_1_w'), ('enrichment_1, k permuted', 'over_1_k')):
            sets[key] = set_of(tabs, over)[0]
        excess = (p['share_co'] - p['share_all'])[members]
        others = pd.DataFrame({w: t.set_index('glomerulus')['enrichment'] for w, t in tabs.items()
                               if w not in (REAL, POOLED)})
        real = tabs[REAL].set_index('glomerulus')['enrichment']
        out = [str(g) for g in d.scored if not others.loc[g].min() <= real[g] <= others.loc[g].max()]
        rec = dict(set=members, size=len(members), core=fewest_holding_half(excess),
                   top_eight_enrichments=[str(g) for g in p.loc[d.scored, 'enrichment'].sort_values(
                       ascending=False, kind='stable').index[:N_TOP]],
                   of_shared_drive_eight=[g for g in SHARED_DRIVE_EIGHT if g in members],
                   hemibrain_outside_its_redraws=out,
                   spearman_enrichment_codrive=spearman(p.loc[d.scored, 'enrichment'],
                                                        inp.set_index('glomerulus')['codrive'].reindex(d.scored)),
                   n_kcs_with_co_responses=int(sum((x.k() >= MIN_K).sum() for x in d.wirings.values())))
        r = pd.DataFrame(dict(redraws_low=others.min(axis=1), redraws_high=others.max(axis=1), hemibrain=real))
        r['hemibrain_inside'] = (r.hemibrain >= r.redraws_low) & (r.hemibrain <= r.redraws_high)
        frames[-1] = frames[-1].merge(r.reset_index(), on='glomerulus', how='left')
    e = pd.concat(frames, ignore_index=True)
    e.insert(0, 'panel', d.panel.name)
    e['in_shared_drive_eight'] = e['glomerulus'].isin(SHARED_DRIVE_EIGHT)
    e['codrive_rank'] = e['glomerulus'].map(inp.set_index('glomerulus')['codrive_rank'])
    e['note'] = d.panel.note
    rec.update(stimuli=list(d.panel.odors), beside=d.panel.of or None, scored=list(d.scored),
               not_scored=[g for g in d.glomeruli if g not in d.scored], note=d.panel.note)
    return e, rec, sets


def in_every(sets: Mapping[str, Sequence[str]], names: Sequence[str]) -> dict:
    """The glomeruli in the set of every one of the panels `names`, with the panels covered."""
    names = [n for n in names if n in sets]
    first = sets[names[0]] if names else []
    return dict(panels=names, glomeruli=[g for g in first if all(g in sets[n] for n in names)])


def run(out_dir: Path, with_mixtures: bool = True, log: Callable[[str], None] = print) -> Path:
    """The whole analysis, written to `out_dir`. RuntimeError where an identity fails (identities.json says which);
    a panel whose saved runs are missing is stopped and listed."""
    t0 = time.time()
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    src = Source(with_mixtures)
    left_out = [p.name for p in PANELS if p not in src.panels()]
    if left_out:
        log(f"{', '.join(left_out)}: {LEFT_OUT}")
    ident = identities(src)
    for r in ident:
        log(f"identity [{r['state']}] {r['identity']}")
    E160._write_json(out_dir / 'identities.json', dict(identities=ident, panels_left_out=left_out))
    if any(r['state'] == 'fail' for r in ident):
        raise RuntimeError(f"an identity failed; no table is read ({out_dir / 'identities.json'})")
    log(f'identities: {time.time() - t0:.0f} s')

    data: Dict[str, PanelData] = {}
    for p in src.panels():
        try:
            data[p.name] = src.data(p)
        except MissingRun as e:
            src.stopped[p.name] = str(e)
            log(f'{p.name} is stopped: {e}')
    log(f'saved runs: {time.time() - t0:.0f} s')
    checks = beside_checks(src, data)
    for r in checks:
        if not r['ok']:
            log(f"CHECK FAILED (beside, not gating): {r['check']}")
    E160._write_json(out_dir / 'identities.json', dict(identities=ident, panels_left_out=left_out,
                                                       checks_beside=checks))

    enr, inputs, records, by_reading = [], [], {}, {}
    for name, d in data.items():
        inp, irec = input_side(d.orn)
        e, rec, sets = panel_outputs(d, inp)
        by_reading[name] = sets
        rec['input_side'] = dict(irec, kc_set_not_in_input_set=[g for g in rec['set'] if g not in irec['set']])
        rec['sets_by_reading'] = {k: v for k, v in sets.items() if k != 'A, APL on'}
        records[name] = rec
        pooled = e[(e.reading == 'A, APL on') & (e.wiring == POOLED)].set_index('glomerulus')
        inp.insert(0, 'panel', name)
        inp['scored'] = inp.glomerulus.isin(d.scored)
        inp['enrichment'] = inp.glomerulus.map(pooled['enrichment'])
        inp['in_kc_set'] = inp.glomerulus.isin(rec['set'])
        inp['note'] = d.panel.note
        inputs.append(inp.sort_values('codrive_rank'))
        enr.append(e)
        log(f"{name}: {time.time() - t0:.0f} s, set of {rec['size']}")
    enr = pd.concat(enr, ignore_index=True)
    record = {n: records[n]['set'] for n, d in data.items() if not d.panel.of}
    pooled = {n: enr[(enr.panel == n) & (enr.reading == 'A, APL on') & (enr.wiring == POOLED)] for n in record}
    between = between_panels({n: data[n] for n in record}, record, pooled)
    log(f'between panels: {time.time() - t0:.0f} s')
    beside = []
    for name, s in by_reading.items():
        of = data[name].panel.of or name
        for reading, members in s.items():
            if of == name and reading == 'A, APL on' or of not in record:
                continue
            beside.append(dict(panel=of, stimuli=name, reading=reading, size=len(members), set=members,
                               jaccard_with_record=jaccard(members, record[of]),
                               only_here=[g for g in members if g not in record[of]],
                               only_in_record=[g for g in record[of] if g not in members]))
    summary = dict(
        question=("which glomeruli are overrepresented in the input to the KCs that respond to several of a panel's "
                  'odors (Tom, 2026-12-31)'),
        record='reading A (two or more spikes), APL on, co-responses pooled over the eight wirings',
        panels_left_out=left_out, stopped_panels=src.stopped, open_items=list(OPEN_ITEMS),
        shared_drive_eight=list(SHARED_DRIVE_EIGHT), panels=records, in_every_panel=in_every(record, list(record)),
        in_every_panel_without_apl16=in_every(record, [n for n in record if n != 'apl16']), readings_beside=beside)
    e14 = e14_rows(data['apl16']) if 'apl16' in data and all(
        d.off is not None for d in data['apl16'].wirings.values()) else pd.DataFrame()
    for df, f in ((enr, 'enrichment.csv'), (pd.concat(inputs, ignore_index=True), 'input_side.csv'),
                  (between, 'between_panels.csv'), (e14, 'e14_check.csv')):
        df.to_csv(out_dir / f, index=False)
    E160._write_json(out_dir / 'sets.json', summary)
    spec = H.shared_dir() / SPEC
    prov = dict(
        script=SCRIPT, host=socket.gethostname().split('.')[0], time=time.strftime('%Y-%m-%d %H:%M'),
        seconds=round(time.time() - t0, 1),
        peak_memory_gb=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 2),
        spec=dict(file=str(spec), sha256=S0._sha256_file(spec) if spec.exists() else None),
        simulations='none: saved runs and ORN input tables only', commits=H.code_commits(),
        constants=dict(n_permutations=N_PERM, n_shuffles=N_SHUFFLES, n_splits=N_SPLITS, seed=SEED,
                       percentile=PERCENTILE, min_wirings=MIN_WIRINGS, min_claws=E184.MIN_CLAWS,
                       model_spikes=E160.MODEL_SPIKES, n_claws_cap=E160.N_CLAWS_CAP, clip=S0.CLIP, kept_min=KEPT_MIN,
                       min_k=MIN_K, wirings=list(WIRINGS), s_wirings=list(S_WIRINGS), t_wirings=list(T_WIRINGS)),
        panels_left_out=left_out, concentrations=H.APPROX_CONC_NOTE, runs=src.files,
        orn_input_sha256={k: hashlib.sha256(np.ascontiguousarray(v.to_numpy(dtype='<f8')).tobytes()).hexdigest()
                          for k, v in src._orn.items()},
        identity_files={f: S0._sha256_file(_results_file(*f.split('/'))) for f in (
            'E17_panel_general_apl/glomerulus_scores.csv', 'E160_coresponders/part_w_shares.csv')},
        outputs={f: S0._sha256_file(out_dir / f) for f in ('enrichment.csv', 'input_side.csv', 'between_panels.csv',
                                                          'e14_check.csv', 'sets.json', 'identities.json')})
    E160._write_json(out_dir / 'provenance.json', prov)
    log(f"done in {time.time() - t0:.0f} s, peak {prov['peak_memory_gb']} GB: {out_dir}")
    return out_dir


# ---------------------------------------------------------------------------
# the note's tables, from the saved files

def _md(rows: Sequence[Mapping], columns: Sequence[str]) -> str:
    lines = ['| ' + ' | '.join(columns) + ' |', '|' + '---|' * len(columns)]
    return '\n'.join(lines + ['| ' + ' | '.join(str(r[c]) for c in columns) + ' |' for r in rows])


def _f(x, d: int = 2) -> str:
    return '-' if x is None or not np.isfinite(float(x)) else f'{float(x):.{d}f}'


def _read_csv(path: Path) -> pd.DataFrame:
    try:
        return pd.read_csv(path)
    except pd.errors.EmptyDataError:        # no pair of panels, or no APL16 runs
        return pd.DataFrame()


def _names(x: Sequence[str]) -> str:
    return ', '.join(x) if len(x) else 'none'


def tables(out_dir: Path) -> str:
    """The specification's section 10 as markdown, from the files a run wrote to `out_dir`."""
    out_dir = Path(out_dir)
    S = json.loads((out_dir / 'sets.json').read_text())
    E = pd.read_csv(out_dir / 'enrichment.csv')
    B, C = (_read_csv(out_dir / f) for f in ('between_panels.csv', 'e14_check.csv'))
    E = E[(E.wiring == POOLED) & (E.reading == 'A, APL on')]
    recs = {n: r for n, r in S['panels'].items() if not r['beside']}
    out = [f"Record: {S['record']}."]
    if S['panels_left_out']:
        out.append(f"Not covered: {', '.join(S['panels_left_out'])} ({LEFT_OUT}).")
    for n, why in S['stopped_panels'].items():
        out.append(f'Stopped: {n} ({why}).')
    for n, r in recs.items():
        e = E[E.panel == n].set_index('glomerulus')
        rows = [{'glomerulus': g, 'share of all claws (%)': _f(100 * e.share_all[g], 1),
                 'share of co-responses (%)': _f(100 * e.share_co[g], 1), 'enrichment': _f(e.enrichment[g]),
                 'z': _f(e.z[g], 1), 't': _f(e.t[g], 1), 'wirings passing': f'{int(e.wirings_passing[g])}/8',
                 'lead form': _f(e.lead_form[g]), 'enrichment over KCs at one odor': _f(e.enrichment_1[g]),
                 'codrive rank': int(e.codrive_rank[g]),
                 'one of the eight shared-drive glomeruli (E11)': 'yes' if e.in_shared_drive_eight[g] else 'no'}
                for g in r['set']]
        out.append(f"### Table 1, {n} ({len(r['stimuli'])} stimuli): a set of {r['size']}\n")
        if rows:
            out.append(_md(rows, list(rows[0])))
        out.append(f"Core: {_names(r['core'])}. The eight largest enrichments: {_names(r['top_eight_enrichments'])}. "
                   f"Of the eight shared-drive glomeruli (E11): {_names(r['of_shared_drive_eight'])}."
                   + (f" {r['note']}." if r['note'] else ''))
    rows = []
    for g in S['shared_drive_eight']:
        row = {'glomerulus': g}
        for n, r in recs.items():
            e = E[(E.panel == n) & (E.glomerulus == g)].iloc[0]
            row[n] = f"{_f(e.enrichment)}, {'in' if g in r['set'] else 'out'}"
        rows.append(row)
    out += ['### Table 2, the eight shared-drive glomeruli (E11) by panel: enrichment, in or out of the set\n',
            _md(rows, ['glomerulus'] + list(recs)), *(f"{n}: {r['note']}." for n, r in recs.items() if r['note'])]
    rows = [{'panels': f'{r.panel_a}, {r.panel_b}', 'odors in both, at any concentration': r.n_shared_odors,
             'glomeruli shared': _names([] if pd.isna(r.shared) else str(r.shared).split()), 'Jaccard': _f(r.jaccard),
             'Spearman correlation of ln enrichment': _f(r.spearman_ln_enrichment),
             'first reads second, AUC (yardstick)': f'{_f(r.auc_a_reads_b)} ({_f(r.yardstick_a_reads_b)})',
             'kept': _f(r.kept_a_reads_b),
             'second reads first, AUC (yardstick)': f'{_f(r.auc_b_reads_a)} ({_f(r.yardstick_b_reads_a)})',
             'kept ': _f(r.kept_b_reads_a), 'class': r['class'],
             'class with the halves exchanged': r['class_halves_exchanged'], 'note': '' if pd.isna(r.note) else r.note}
            for _, r in B.iterrows()]
    out.append('### Table 3, panel by panel\n')
    out.append(_md(rows, list(rows[0])) if rows else 'Fewer than two panels.')
    rows = [{'panel': n, 'KC side': r['size'], 'input side': len(r['input_side']['set']),
             'KC side, not input side': _names(r['input_side']['kc_set_not_in_input_set']),
             'input side, not KC side': _names([g for g in r['input_side']['set'] if g not in r['set']]),
             'half of the summed codrive': _names(r['input_side']['half']),
             'Spearman correlation of enrichment with codrive': _f(r['spearman_enrichment_codrive']),
             "hemibrain outside its seven re-draws' range": _names(r['hemibrain_outside_its_redraws']),
             'of the set': _names([g for g in r['hemibrain_outside_its_redraws'] if g in r['set']]), 'note': r['note']}
            for n, r in S['panels'].items()]
    out += ['### Table 4, the KC side against the input side, and the hemibrain against its re-draws\n',
            _md(rows, list(rows[0]))]
    for key, lab in (('in_every_panel', "In every panel's set"),
                     ('in_every_panel_without_apl16', "In every panel's set without the APL16 panel")):
        out.append(f"{lab} ({', '.join(S[key]['panels'])}): {_names(S[key]['glomeruli'])}.")
    rows = [{'panel': r['panel'], 'stimuli': r['stimuli'], 'reading': r['reading'], 'size': r['size'],
             "Jaccard with the record's set": _f(r['jaccard_with_record']), 'only here': _names(r['only_here']),
             'only in the record': _names(r['only_in_record']), 'note': S['panels'][r['stimuli']]['note']}
            for r in S['readings_beside']]
    out.append('### The readings beside\n')
    if rows:
        out.append(_md(rows, list(rows[0])))
    out += [f'Open: {x}' for x in S['open_items']]
    if len(C):
        C = C[C.wiring.isin([POOLED, REAL])]
        rows = [{'model': r.model, 'wiring': r.wiring, 'KCs': r.group, 'n': r.n,
                 'with a claw from the eight (%)': _f(100 * r.share_with_claw, 0),
                 'mean claws from the eight': _f(r.mean_claws_from_eight), 'mean claws': _f(r.mean_claws),
                 'note': r.note} for r in C.itertuples()]
        out += ["### The co-responders' claws from the eight shared-drive glomeruli, APL off (E14's own check)\n",
                _md(rows, list(rows[0]))]
    return '\n\n'.join(x.rstrip('\n') for x in out) + '\n'


def main(argv: Optional[Sequence[str]] = None) -> Path:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--out-dir', type=Path, help='where to write (default: results/' + NAME + '/ in the shared '
                    'directory)')
    ap.add_argument('--without-mixtures', action='store_true',
                    help='leave out the kiwi and control panels, their five components and their identities')
    ap.add_argument('--tables', action='store_true', help="only print the tables of a finished run's files")
    args = ap.parse_args(argv)
    d = args.out_dir if args.out_dir is not None else H.results_dir(NAME)
    if not args.tables:
        run(d, not args.without_mixtures, log=lambda s: print(s, flush=True))
    print(tables(d), flush=True)
    return d


if __name__ == '__main__':
    main()
