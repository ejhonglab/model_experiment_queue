"""The hemibrain KCs' neuroblast lineages, from Pratyush's table (the shared directory's data/KC_Lineages-VH.csv; Tom,
2026-12-09: "i added a csv KC_Lineages-VH.csv under data/ in the shared nas folder. it has some lineage information
that pratyush provided for the hemibrain connectome").

The table has one row per hemibrain KC: bodyId, Type (the fine KC type, e.g. KCab-c), Instance and VH_Lineage (MBp1 to
MBp4). It is Pratyush's, of his hemibrain, and so inside the queue's connectome rule (CLAUDE.md, "Connectome data").
How the lineages were assigned is not in the file.
"""
from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Optional, Tuple

import pandas as pd

LINEAGE_FILE = 'data/KC_Lineages-VH.csv'
LINEAGES: Tuple[str, ...] = ('MBp1', 'MBp2', 'MBp3', 'MBp4')
COLUMNS = {'bodyId': 'kc_id', 'Type': 'kc_subtype', 'Instance': 'instance', 'VH_Lineage': 'lineage'}


def lineage_path() -> Path:
    """<shared>/data/KC_Lineages-VH.csv."""
    from kcq import harness as H
    return H.shared_dir() / LINEAGE_FILE


def file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def load_kc_lineages(path: Optional[Path] = None, expected_sha256: Optional[str] = None) -> pd.DataFrame:
    """The lineage table, one row per KC, indexed by kc_id (the hemibrain bodyId, the model's kc_id on the family's
    wirings): kc_subtype (the table's Type), instance and lineage (MBp1 to MBp4; NaN where the table has none). The
    file's path and sha256 are in the frame's attrs ('path', 'sha256').

    Args:
        path: the CSV (default `lineage_path()`).
        expected_sha256: if given, the file's sha256 must be this (ValueError otherwise).

    Raises:
        ValueError: a missing column, a repeated bodyId, a lineage outside LINEAGES, or a sha256 that differs.
    """
    p = lineage_path() if path is None else Path(path)
    sha = file_sha256(p)
    if expected_sha256 is not None and sha != expected_sha256:
        raise ValueError(f'{p}: sha256 {sha} is not the expected {expected_sha256}')
    t = pd.read_csv(p, dtype={'bodyId': 'int64'})
    lack = [c for c in COLUMNS if c not in t.columns]
    if lack:
        raise ValueError(f'{p}: no column {lack}')
    t = t[list(COLUMNS)].rename(columns=COLUMNS)
    if t['kc_id'].duplicated().any():
        raise ValueError(f'{p}: repeated bodyId {t.loc[t.kc_id.duplicated(), "kc_id"].tolist()[:5]}')
    bad = sorted(set(t['lineage'].dropna().astype(str)) - set(LINEAGES))
    if bad:
        raise ValueError(f'{p}: lineages {bad} outside {LINEAGES}')
    t = t.set_index('kc_id')
    t['lineage'] = t['lineage'].astype(object).where(t['lineage'].notna())
    t.attrs.update(path=str(p), sha256=sha)
    return t


def kc_lineage(kc_ids, table: Optional[pd.DataFrame] = None) -> pd.Series:
    """Each KC's lineage by kc_id (NaN for a KC without a row: it has no class)."""
    t = load_kc_lineages() if table is None else table
    return pd.Series(t['lineage'].reindex(pd.Index(kc_ids)).to_numpy(dtype=object), index=pd.Index(kc_ids, name='kc_id'),
                     name='lineage')
