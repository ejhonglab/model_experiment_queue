#!/usr/bin/env python3
"""E188, the permuted control of the per-glomerulus gains drawn again (experiment_priorities.md E188, planned by a Fable
subagent, claude-fable-5-2, spawned from atlas 2026-12-15 12:43; moved in by atlas 2026-12-15 13:09 under the idle-host
rule, placed first). Megamat's co-responder profile C (the screen's, E183) on APL's weights onto the KCs and, reversed,
on the KCs' weights onto APL, read against five independent permutations of it (P1 to P5) at the screen's two doses.
Reads at fixed values named beforehand; no fit, no search, no input factor, no olfsysm change. Only Pratyush's
hemibrain (his male CNS tables in step 0's synapse table alone).

STUB (interface first): the signatures and docstrings below; the bodies follow.

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E188_permuted_control_redrawn --part step0     # no simulation
    ./venv/bin/python -u -m experiments.E188_permuted_control_redrawn --part lock      # from a clean worktree; commit
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 coordination/mem_guarded.sh 8 \\
        ./venv/bin/python -u -m experiments.E188_permuted_control_redrawn --part identity
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E188_permuted_control_redrawn --part read --lane <host>-<n> [--reverse] [--max-rss-gb 16]
    ./venv/bin/python -u -m experiments.E188_permuted_control_redrawn --part score
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E188_permuted_control_redrawn'
SCRIPT = 'experiments/E188_permuted_control_redrawn.py'
LOCK_COPY = H.HERE / 'experiments' / 'E188_lock.json'
CANONICAL_NAME = 'the permuted control of the per-glomerulus gains drawn again'
PANEL = 'megamat'

# the draws: C's values permuted among the 36 driven glomeruli by the screen's own function, seeds in order from
# FIRST_SEED, kept while their Pearson correlation with C lies within +-DRAW_BAND; the first N_DRAWS kept
DRAWS: Tuple[str, ...] = ('P1', 'P2', 'P3', 'P4', 'P5')
FIRST_SEED = 2026121501
DRAW_BAND = 0.25
SEED_OF_RECORD = 183


@dataclass(frozen=True)
class Arm:
    """One arm of E188.

    Attributes:
        name: '<context or base>-<profile>[r]-<site>-<dose>', e.g. 'F-P1r-kcapl-d1', 'L0-P2r-kcapl-d1',
            'A1-Cr-kcapl-d1'.
        context: 'one' (the single APL), 'L0' or 'G' (E187's local APLs).
        base: 'F' (the unrefitted family) or 'A1' (E171's fitted model, step 2).
        profile: 'C' or a draw ('P1' to 'P5'); 'P' (seed 183) only for the controls of record.
        site: an E183 SITES key.
        dose: an E183 DOSES key ('d1', 'd2').
        sign: +1, or -1 for the profile reversed.
        step: '1', '1b', '2', or 'record' (not read again).
        role: 'test' (C), 'draw', 'record' (the arms of record) or 'control of record' (P's reads).
        source: where its reads are: 'E188', 'E183' or 'E187'.
        description: in plain words.
    """
    name: str
    context: str
    base: str
    profile: str
    site: str
    dose: str
    sign: int
    step: str
    role: str
    source: str = 'E188'
    description: str = ''


def draw_profile(c: pd.Series, driven: Sequence[str], seed: int) -> pd.Series:
    """C's values permuted among `driven` by numpy's default_rng(seed) (E183 step 0's `permuted_profile`)."""
    raise NotImplementedError


def pearson_over(a: pd.Series, b: pd.Series, glomeruli: Sequence[str]) -> float:
    """The Pearson correlation of two profiles over `glomeruli` (0 where a profile has no score)."""
    raise NotImplementedError


def draw_rule(c: pd.Series, driven: Sequence[str], first_seed: int = FIRST_SEED, n: int = len(DRAWS),
              band: float = DRAW_BAND) -> Tuple[Dict[str, pd.Series], List[dict]]:
    """The draws by the entry's rule: seeds from `first_seed` in order, each draw kept if its Pearson correlation with
    C over `driven` lies within +-`band`, until `n` are kept. Returns ({'P1': ..., ...}, every seed tried with its
    correlation and whether it was kept)."""
    raise NotImplementedError


def specific_against_draws(arm: Mapping, draws: Sequence[Mapping], arm_co: Mapping[str, Mapping[str, float]],
                           draws_co: Sequence[Mapping[str, Mapping[str, float]]], n_of: int = 4) -> dict:
    """'Specific against the draws' (pure): beyond at least `n_of` of the draws at the same site and dose, on strength
    (the arm's change of megamat's stage error below the draw's by more than 0.020) and on the co-response (its error
    below the draw's by more than 0.64 on three of four wirings); None while the draws read cannot decide."""
    raise NotImplementedError


def draws_do_it_too(arm_change: float, draw_changes: Sequence[float]) -> Optional[bool]:
    """'The draws do it too' (pure): the mean of the draws' changes at least half of the arm's, in its direction."""
    raise NotImplementedError


def arm_weights(arm: str, wiring: str, profiles: Optional[Mapping[str, pd.Series]] = None):
    """An arm's four unscaled APL weights on a wiring: E183's `arm_weights` of its one part on E183's `base_weights`
    (so an arm's weights are the screen's for the same profile, site, dose and sign)."""
    raise NotImplementedError


def part_step0(log=print) -> dict:
    """Step 0 (no simulation): the draws by the rule (every seed tried), per draw and P its correlation with C, fixed
    points, where C's positive gains land, the per-KC log factors' correlation with C's per wiring, the count over
    uniform draws; C against the counted APL<->claw synapses by glomerulus; the arms of record through the score."""
    raise NotImplementedError


def write_lock() -> dict:
    """experiments/E188_lock.json and results/E188_permuted_control_redrawn/lock.json, the same bytes."""
    raise NotImplementedError


def require_lock(check_git: bool = True) -> dict:
    """The committed lock (its sha256 in 'sha256'); PermissionError otherwise."""
    raise NotImplementedError


def part_identity() -> dict:
    """Part I: C reversed at KC->APL dose 1 on P3 through the screen's path against the screen's saved read: 0
    differing counts and responses with APL on and off (identity_P3.json, keyed by the lock's sha256)."""
    raise NotImplementedError


def part_read(lane: str, step: str = '1', arms: Optional[Sequence[str]] = None, reverse: bool = False,
              reclaim: bool = False, max_rss_gb: Optional[float] = 16.0, log=print) -> int:
    """A lane of a step's reads (claims by mkdir; exit 75 above `max_rss_gb`)."""
    raise NotImplementedError


def part_score(log=print) -> dict:
    """The classes (the screen's, 'specific against the draws', 'the draws do it too', the near-tie), the gates'
    listings (step 1b, step 2), the readings of record against the draws and the outcome; refuses while a done read
    does not load."""
    raise NotImplementedError


def part_list(log=print) -> pd.DataFrame:
    """Every planned read with its state (done, claimed, open)."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    raise NotImplementedError


if __name__ == '__main__':
    main()
