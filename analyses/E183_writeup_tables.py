"""The tables of E183's write-up (the per-glomerulus gains to and from APL screened at fixed profiles), with the realism
its entry owes and the archive's variants, from saved reads, profile files and counted synapses only (no simulation):
- the factor ranges: each arm's factor on its site's weights (largest over smallest, per T wiring, as the reads applied
  it: the reads' factor_min and factor_max), beside the hemibrain's counted APL->bouton synapses per bouton by glomerulus
  (the largest over the smallest nonzero mean count, over the 36 driven glomeruli and over every glomerulus with
  boutons);
- the profiles against the anatomy: each graded profile file's scores (B, C, Cv, R, P) over the 36 driven glomeruli
  against APL's counted synapses per bouton by glomerulus (APL->bouton; bouton->APL beside), in Pratyush's hemibrain and
  the male CNS's two calyces (E184's write-up's `counted_per_bouton`, olfsysm's `connectome_APL_weights`; no other
  connectome);
- variants.csv for the model-output archive's params.csv: one row per archived read (read/<tag>_run.json), its arm's
  definition (base, wave, role, site, profile, dose) and its parameters from the reads. E183's own script is not
  changed.

Writes results/E183_glomerulus_apl_screen/writeup_factor_ranges.csv, writeup_counted_ranges.csv,
writeup_anatomy.csv and variants.csv.

Usage (from the repository root):
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m analyses.E183_writeup_tables
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Dict, Optional, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E183_glomerulus_apl_screen'
GRADED = ('B', 'C', 'Cv', 'R', 'P')
VARIANT_READ_COLUMNS: Tuple[str, ...] = (
    'fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale', 'wKCKC_scale', 'off_fixed_thr',
    'off_wAPLKC_scale', 'off_wKCAPL_scale', 'off_wAPLPN_scale', 'off_wPNAPL_scale', 'off_wKCKC_scale', 'rate_on',
    'rate_off', 'max_count_on', 'max_count_off', 'target_on', 'target_off', 'thr_factor', 'apl_factor', 'at_bound_thr',
    'at_bound_apl', 'hold_n_sims', 'factor_min', 'factor_max', 'input_sha256', 'host', 'lane', 'time', 'lock_sha256',
    'queue_commit', 'pyolfsysm_commit')


def res_dir() -> Path:
    return H.shared_dir() / 'results' / EXPERIMENT


def arch_dir() -> Path:
    return H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def reads() -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv, the last row per tag."""
    fs = [pd.read_csv(f) for f in sorted(res_dir().glob('reads_*.csv'))]
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def profile(name: str) -> pd.Series:
    p = pd.read_csv(res_dir() / 'profiles' / f'{name}.csv', float_precision='round_trip')
    return pd.Series(p['score'].to_numpy(dtype=float), index=p['glomerulus'].astype(str))


def driven() -> list:
    return list(json.loads((res_dir() / 'profiles' / 'profiles.json').read_text())['driven'])


def factor_ranges(r: pd.DataFrame) -> pd.DataFrame:
    """Per arm read on megamat: its site, profile and dose, and its factor's smallest and largest value and their
    ratio per wiring (the median, the smallest and the largest over its wirings)."""
    m = r[r['panel'] == 'megamat'].copy()
    m['ratio'] = m['factor_max'] / m['factor_min']
    g = m.groupby('arm', sort=False)
    out = g.agg(base=('base', 'first'), sites=('sites', 'first'), profiles=('profiles', 'first'),
                doses=('doses', 'first'), role=('role', 'first'), n=('tag', 'size'), factor_min=('factor_min', 'min'),
                factor_max=('factor_max', 'max'), ratio_median=('ratio', 'median'), ratio_min=('ratio', 'min'),
                ratio_max=('ratio', 'max'), apl_factor_min=('apl_factor', 'min'), apl_factor_max=('apl_factor', 'max'))
    return out.reset_index()


def counted_ranges(counted: pd.DataFrame, glom: list) -> pd.DataFrame:
    """The largest over the smallest nonzero mean count of APL->bouton synapses per bouton by glomerulus, with the
    glomeruli at zero, over the driven glomeruli and over every glomerulus with boutons, per calyx."""
    rows = []
    for c, g in counted.groupby('calyx', sort=False):
        for which, sel in (('the 36 driven glomeruli', g[g['glomerulus'].isin(glom)]), ('every glomerulus', g)):
            x = sel['apl_pn_per_bouton']
            pos = x[x > 0]
            rows.append(dict(calyx=c, glomeruli=which, n=int(len(x)), n_zero=int((x == 0).sum()),
                             smallest_nonzero=float(pos.min()), largest=float(pos.max()),
                             range=float(pos.max() / pos.min()), median=float(x.median())))
    return pd.DataFrame(rows)


def anatomy(counted: pd.DataFrame, glom: list) -> pd.DataFrame:
    """Each graded profile's scores over the driven glomeruli against the counted synapses per bouton (Pearson r and
    Spearman ρ), per calyx and direction."""
    rows = []
    for name in GRADED:
        s = profile(name).reindex(glom)
        for c, g in counted.groupby('calyx', sort=False):
            g = g.set_index('glomerulus').reindex(glom)
            for col, what in (('apl_pn_per_bouton', 'APL->bouton'), ('pn_apl_per_bouton', 'bouton->APL')):
                ok = g[col].notna() & s.notna()
                rows.append(dict(profile=name, calyx=c, direction=what, n_glomeruli=int(ok.sum()),
                                 pearson=float(np.corrcoef(s[ok], g[col][ok])[0, 1]),
                                 spearman=float(H.spearman(s[ok], g[col][ok]))))
    return pd.DataFrame(rows)


def variants(r: pd.DataFrame, arch: Optional[Path] = None) -> pd.DataFrame:
    """One row per archived read (read/<tag>_run.json): its arm's definition from the run's spec (base, role,
    and each part's site, profile, dose and sign, ';'-joined), 'part' its wave or, for an amendment's read, the
    amendment, the hold's form and start, and VARIANT_READ_COLUMNS from the reads. A run without a row in the reads is
    refused."""
    arch = Path(arch) if arch is not None else arch_dir()
    rr = r.set_index('tag')
    rows, unread = [], []
    for q in sorted((arch / 'read').glob('*_run.json')):
        d = json.loads(q.read_text())
        tag = str(d.get('tag') or q.name[:-len('_run.json')])
        if tag not in rr.index:
            unread.append(tag)
            continue
        row = rr.loc[tag]
        spec = d.get('spec') or {}
        parts = spec.get('parts') or []
        j = lambda k: ';'.join(str(p.get(k)) for p in parts)
        amend = row.get('amendment')
        part = str(amend) if isinstance(amend, str) and amend else str(spec.get('wave', d.get('wave')))
        out = dict(tag=tag, variant=tag, arm=d.get('arm'), base=d.get('base'), part=part,
                   role=spec.get('role'), site=j('site'), profile=j('profile'), dose=j('dose'),
                   sign=j('sign'), panel=d.get('panel'), wiring=d.get('wiring'), hold_form=d.get('hold_form'),
                   start_run=d.get('start_run'), subdir='read', model=d.get('model'), reading=d.get('reading', 'read'))
        out['kind_words'] = (f"{out['arm']} (base {out['base']}; profile {out['profile']} at {out['site']}, dose "
                             f"{out['dose']}) on the {out['panel']} input, wiring {out['wiring']}, from the base's saved run "
                             f"{out['start_run']}, both response counts held at its own ({out['hold_form']}'s hold)")
        for c in VARIANT_READ_COLUMNS:
            out[c] = row.get(c) if c in row.index else None
        rows.append(out)
    if unread:
        raise ValueError(f'{len(unread)} archived runs have no row in the reads: {sorted(unread)[:5]}')
    return pd.DataFrame(rows)


def main() -> None:
    argparse.ArgumentParser(description=__doc__.split('\n')[0]).parse_args()
    from analyses.E184_writeup_tables import counted_per_bouton
    out = res_dir()
    r = reads()
    glom = driven()
    factor_ranges(r).to_csv(out / 'writeup_factor_ranges.csv', index=False)
    counted = counted_per_bouton()
    counted_ranges(counted, glom).to_csv(out / 'writeup_counted_ranges.csv', index=False)
    anatomy(counted, glom).to_csv(out / 'writeup_anatomy.csv', index=False)
    v = variants(r)
    v.to_csv(out / 'variants.csv', index=False)
    print(f'E183 write-up tables written; variants.csv {len(v)} runs', flush=True)


if __name__ == '__main__':
    main()
