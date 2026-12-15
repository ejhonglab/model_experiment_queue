"""The tables of E184's write-up (the per-glomerulus gains to and from APL fitted on megamat's stages), with the realism
its entry owes, from saved reads and counted synapses only (no simulation and no fit):
- the stages: each solution's and control's point on S against half a (where fitted) and on T against half b (the
  classes' reading), per megamat stage, from the reads' cached entries (E184's `s_loss_of`, `_t_errors`); with aa's
  entry left out beside;
- the APL16 panel: the four bands and the APL-effect statistics of the point of record and of the unrefitted family on
  the eight wirings (E136's `apl16_rows`: E67's `full_row` on raw counts, the bands; E139's `apl_effect_parts`, the
  calibrated readout against all recordings, 'z8');
- the anatomy: each fitted profile's correlation over the 36 free glomeruli with APL's counted synapses per bouton by
  glomerulus (APL->bouton, the fitted site; bouton->APL beside), in Pratyush's hemibrain and the male CNS's two calyces
  (E130's `apl_counts`, olfsysm's `connectome_APL_weights`; no other connectome), with the family's own normalized
  APL->bouton weights on the hemibrain wiring as a check;
- the bounds: each solution's gains at +-ln 4 at its point (score times its multiple), and the range of its factors
  (largest over smallest, as the reads applied them) against the counted range between the free glomeruli.

Writes results/E184_glomerulus_apl_fit/writeup_stages.csv, writeup_apl16.csv, writeup_anatomy.csv,
writeup_anatomy_glomeruli.csv, writeup_bounds.csv and writeup.json.

Usage (from the repository root):
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m analyses.E184_writeup_tables
"""
from __future__ import annotations

import argparse
import json
from typing import Dict, List, Mapping

import numpy as np
import pandas as pd

from kcq import harness as H
from experiments import E184_glomerulus_apl_fit as M

SITE = 'aplbouton'
SOLUTIONS = ('ridge', 'structured', 'sparse', 'constrained')
CALYCES = {'hemibrain': 'hemibrain-argmax', 'male CNS, left': 'malecns-left', 'male CNS, right': 'malecns-right'}


def _tags(rl: pd.DataFrame, stage: str, solution: str) -> Dict[str, str]:
    x = rl[(rl['stage'] == stage) & (rl['solution'].astype(str) == solution)]
    return dict(zip(x['wiring'].astype(str), x['tag'].astype(str)))


def stage_rows(rl: pd.DataFrame, res: Mapping, pts: Mapping) -> pd.DataFrame:
    """Per point (the family first): the megamat stage error and each stage's error on S against half a (the mean views
    of S's four wirings, the loss's reading) and on T against half b (the mean over T's four wirings), with aa's entry
    left out beside."""
    E0, E8 = M.base_frame('fit'), M.base_frame('held')
    stages = list(E8.stages)
    rows = []
    s0 = M.errors_of(E0, M.residuals(E0, M.s_mean(E0, list(M.S_WIRINGS))))
    s0a = M.errors_of(E0, M.residuals(E0, M.s_mean(E0, list(M.S_WIRINGS))), (M.WITHOUT_ODOR,))
    t0 = [M.errors_of(E8, M.residuals(E8, E8.frame[w].to_numpy(dtype=float))) for w in M.T_WIRINGS]
    t0a = [M.errors_of(E8, M.residuals(E8, E8.frame[w].to_numpy(dtype=float)), (M.WITHOUT_ODOR,)) for w in M.T_WIRINGS]

    def row(name, multiple, s, sa, t, ta):
        r = dict(point=name, multiple=multiple)
        for k in ['stage'] + stages:
            key = f'{k}_error'
            r[f'S_{k}'] = s[key] if s else np.nan
            r[f'S_{k}_without_aa'] = sa[key] if sa else np.nan
            r[f'T_{k}'] = float(np.mean([x[key] for x in t])) if t else np.nan
            r[f'T_{k}_without_aa'] = float(np.mean([x[key] for x in ta])) if ta else np.nan
        return r

    rows.append(row('family', np.nan, s0, s0a, t0, t0a))
    for name in (*SOLUTIONS, 'permA', 'permB', 'label1', 'label2'):
        p = pts.get(name) or {}
        k = p.get('multiple')
        s = sa = None
        if k is not None:
            st = 'perm_control' if name.startswith('perm') else 'solution'
            x = rl[(rl['stage'] == st) & (rl['solution'].astype(str) == name) & (rl['multiple'] == k)]
            v = M.s_loss_of(dict(zip(x['wiring'].astype(str), x['tag'].astype(str))))
            if v is not None:
                r_ = M.residuals(E0, v['values'])
                s, sa = M.errors_of(E0, r_), M.errors_of(E0, r_, (M.WITHOUT_ODOR,))
        st = 'label_control' if name.startswith('label') else 'record_T'
        tags = M._tags(rl, st, name)
        t = M._t_errors(tags) if len(tags) == len(M.T_WIRINGS) else None
        ta = M._t_errors(tags, (M.WITHOUT_ODOR,)) if t is not None else None
        rows.append(row(name, k, s, sa, list(t.values()) if t else None, list(ta.values()) if ta else None))
    return pd.DataFrame(rows)


def apl16_rows(rl: pd.DataFrame, record: str) -> pd.DataFrame:
    """The point of record's and the family's APL16 reads on the eight wirings: E136's `apl16_rows` (the bands, E67's
    statistics on raw counts) and E139's calibrated parts against all recordings ('z8_...')."""
    from experiments import E139_normalization_ladder as E139
    from experiments import E83_cross_wiring_fit as E83
    tg = E83.targets()
    out = []
    with M._e136() as F:
        vname = f'E184-{M.BASE}-{SITE}-{record}'
        M.register_point(F, vname, rl, record)
        for name, arm in (('family', F.FAMILY), (record, vname)):
            a = F.apl16_rows(arm)
            for r in a.to_dict('records'):
                w = r['wiring']
                run = F.load_read(F.ReadPoint(arm, 'apl16', w, None))
                o = {c: (run.conditions[c]['responses'], run.conditions[c]['spike_counts']) for c in ('on', 'off')}
                cal = E139.apl_effect_parts(o, tg)
                out.append(dict(point=name, **{k: v for k, v in r.items() if k != 'arm'},
                                **{f'cal_{k}': v for k, v in cal.items()}))
    return pd.DataFrame(out)


def counted_per_bouton() -> pd.DataFrame:
    """APL's counted synapses per bouton by glomerulus (the mean over the glomerulus's boutons, and the boutons'
    number), APL->bouton and bouton->APL, in each calyx of CALYCES (E130's `apl_counts` on its own wiring); one row per
    calyx and glomerulus."""
    from experiments import E130_malecns_family as E130
    rows = []
    for label, c in CALYCES.items():
        W = E130.step0_wiring_only(c)
        a = E130.apl_counts(c, W)
        g = W.columns.get_level_values('glomerulus').astype(str)
        df = pd.DataFrame({'glomerulus': g, 'apl_pn': a['apl_pn'].to_numpy(dtype=float),
                           'pn_apl': a['pn_apl'].to_numpy(dtype=float)})
        agg = df.groupby('glomerulus').agg(n_boutons=('apl_pn', 'size'), apl_pn_per_bouton=('apl_pn', 'mean'),
                                           pn_apl_per_bouton=('pn_apl', 'mean'), apl_pn_total=('apl_pn', 'sum'))
        rows.append(agg.reset_index().assign(calyx=label))
    return pd.concat(rows, ignore_index=True)


def family_per_bouton() -> pd.Series:
    """The family's normalized APL->bouton weight per bouton by glomerulus on the hemibrain wiring, as a saved read on
    'real' recorded the base's weights beside its own (<tag>_boutons.parquet, 'wAPLPN_base'; the weights the reads
    multiplied): a check on the counted table."""
    rl = M.read_list()
    tag = str(rl[(rl['stage'] == 'map') & (rl['wiring'] == 'real')]['tag'].iloc[0])
    for d in M.read_dirs():
        p = d / f'{tag}_boutons.parquet'
        if p.exists():
            b = pd.read_parquet(p)
            return b.groupby(b['glomerulus'].astype(str))['wAPLPN_base'].mean()
    raise FileNotFoundError(f'{tag}_boutons.parquet')


def anatomy(res: Mapping, counted: pd.DataFrame, fam: pd.Series) -> (pd.DataFrame, pd.DataFrame):
    """Each solution's scores against the counted synapses per bouton over the free glomeruli: Pearson r and Spearman
    ρ, per calyx and direction; the per-glomerulus table beside."""
    gl = [str(g) for g in res['glomeruli']]
    prof = pd.DataFrame({s: pd.Series(np.asarray(res[s]['scores'], dtype=float), index=gl) for s in SOLUTIONS})
    rows = []
    for label in CALYCES:
        c = counted[counted['calyx'] == label].set_index('glomerulus').reindex(gl)
        for col, what in (('apl_pn_per_bouton', 'APL->bouton'), ('pn_apl_per_bouton', 'bouton->APL')):
            x = c[col]
            ok = x.notna()
            for s in SOLUTIONS:
                y = prof.loc[ok, s]
                rows.append(dict(solution=s, calyx=label, direction=what, n_glomeruli=int(ok.sum()),
                                 pearson=float(np.corrcoef(y, x[ok])[0, 1]) if y.std() > 0 else np.nan,
                                 spearman=float(H.spearman(y, x[ok])) if y.std() > 0 else np.nan,
                                 pearson_log=float(np.corrcoef(y[x[ok] > 0], np.log(x[ok][x[ok] > 0]))[0, 1])
                                 if y.std() > 0 and (x[ok] > 0).sum() > 2 else np.nan))
    fr = fam.reindex(gl)
    for s in SOLUTIONS:
        ok = fr.notna()
        rows.append(dict(solution=s, calyx='hemibrain (the family\'s normalized weights)', direction='APL->bouton',
                         n_glomeruli=int(ok.sum()), pearson=float(np.corrcoef(prof.loc[ok, s], fr[ok])[0, 1]),
                         spearman=float(H.spearman(prof.loc[ok, s], fr[ok])), pearson_log=np.nan))
    per = prof.copy()
    for label in CALYCES:
        c = counted[counted['calyx'] == label].set_index('glomerulus').reindex(gl)
        per[f'{label}: APL->bouton per bouton'] = c['apl_pn_per_bouton']
        per[f'{label}: boutons'] = c['n_boutons']
    per['family wAPLPN per bouton (hemibrain)'] = fr
    return pd.DataFrame(rows), per.reset_index().rename(columns={'index': 'glomerulus'})


def bounds(res: Mapping, pts: Mapping, rl: pd.DataFrame, counted: pd.DataFrame) -> pd.DataFrame:
    """Per solution at its point: the gains at ln 4 (up) and -ln 4 (down) of the point's scores (score x multiple), the
    largest |score|, the glomeruli at the bound, the factors' range as the T reads applied them (the reads' factor_min
    and factor_max), against the counted range between the free glomeruli (largest over smallest nonzero mean per
    bouton) in each calyx."""
    gl = [str(g) for g in res['glomeruli']]
    reads = M.reads_table().set_index('tag')
    out = []
    cr = {}
    for label in CALYCES:
        c = counted[counted['calyx'] == label].set_index('glomerulus').reindex(gl)['apl_pn_per_bouton']
        pos = c[c > 0]
        cr[label] = (float(pos.max() / pos.min()), int((c.fillna(0) == 0).sum()))
    for s in SOLUTIONS:
        k = (pts.get(s) or {}).get('multiple')
        sc = np.asarray(res[s]['scores'], dtype=float) * (k or np.nan)
        tol = 1e-9
        up = [g for g, v in zip(gl, sc) if v >= M.S_MAX - tol]
        down = [g for g, v in zip(gl, sc) if v <= -M.S_MAX + tol]
        beyond = [g for g, v in zip(gl, sc) if abs(v) > M.S_MAX + tol]
        tags = M._tags(rl, 'record_T', s)
        fr = reads.reindex(list(tags.values()))
        r = dict(solution=s, multiple=k, n_free=len(gl), n_nonzero=int(np.sum(np.abs(sc) > 0)),
                 n_at_up=len(up), n_at_down=len(down), n_beyond=len(beyond), at_up=';'.join(up), at_down=';'.join(down),
                 beyond=';'.join(beyond), max_abs_score=float(np.nanmax(np.abs(sc))),
                 score_range_ratio=float(np.exp(np.nanmax(sc) - np.nanmin(np.r_[sc, 0.0]))),
                 factor_min_T=float(fr['factor_min'].min()) if len(fr) else np.nan,
                 factor_max_T=float(fr['factor_max'].max()) if len(fr) else np.nan)
        r['factor_range_T'] = r['factor_max_T'] / r['factor_min_T'] if r['factor_min_T'] else np.nan
        for label, (rng, nzero) in cr.items():
            r[f'counted_range {label}'] = rng
            r[f'counted_zero {label}'] = nzero
        out.append(r)
    return pd.DataFrame(out)


def main() -> None:
    argparse.ArgumentParser(description=__doc__.split('\n')[0]).parse_args()
    out = M.out_dir()
    rl = M.read_list()
    rl = rl[rl['site'] == SITE]
    res = M._read_json(M.solutions_path(SITE))
    score = M._read_json(out / f'score_{M.BASE}_{SITE}.json')
    pts = score['points']
    record = score['point_of_record']
    st = stage_rows(rl, res, pts)
    st.to_csv(out / 'writeup_stages.csv', index=False)
    print('stages written', flush=True)
    counted = counted_per_bouton()
    fam = family_per_bouton()
    an, per = anatomy(res, counted, fam)
    an.to_csv(out / 'writeup_anatomy.csv', index=False)
    per.to_csv(out / 'writeup_anatomy_glomeruli.csv', index=False)
    bd = bounds(res, pts, rl, counted)
    bd.to_csv(out / 'writeup_bounds.csv', index=False)
    print('anatomy and bounds written', flush=True)
    a16 = apl16_rows(rl, record)
    a16.to_csv(out / 'writeup_apl16.csv', index=False)
    print('APL16 written', flush=True)
    rec = dict(point_of_record=record, generated=M._now(), host=M._host(), script='analyses/E184_writeup_tables.py',
               ridge_lambda_rel=res['ridge']['lam_rel'], lambda_grid=list(M.LAMBDA_REL),
               ridge_curve=[(c['multiple'], c['loss']) for c in pts['ridge']['curve']],
               null_stop=res['null_stop'], **M._commits())
    M._write_json(out / 'writeup.json', rec)


if __name__ == '__main__':
    main()
