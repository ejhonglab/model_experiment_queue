#!/usr/bin/env python3
"""The oracle co-responder suppression of E14 read for the co-response (Tom's question of 2026-12-14: "what is this
metric for E14 outputs? if E14 was more effectively getting rid of broad KCs: why? is this some failure in the model
family we chose for E171?").

E14 ran the claw-dynamics model (with and without the coincidence-3 rule) on the hemibrain wiring only and the APL16
input only, at a 5 % response rate (two or more spikes), with APL->KC multiplied on its co-responder set (KCs answering
at least one fruity and one small ester with APL off) and the APL scale re-tuned. Its 16 saved models (spike counts
with APL on and acute APL off, data/model_outputs/E14_oracle_coresponders/) are read here as somata-only runs
(kcq.stage_readings' SavedRun, input 'apl16', the hemibrain's wiring 'real', seed index 0) through E160's readings:

- 'apl16/on' and 'apl16/off', against the control flies and APL output blocked (TNT): E160's hook
  (`run_coresponse`: the reading of record, the value and its error in one-fly units) and E160's part-M statistics
  (`model_stats`: matched response rates, the number of odors per KC at the criterion and matched, and the second
  reading, two or more spikes);
- beside, 'megamat12/on': the KC somata on the 12 megamat odors of the APL16 input (`run_panels`' second soma panel
  for an APL16 run) under the soma reading of record, against Remy's four megamat flies on those 12 odors, with E160's
  `model_stats` on that fly side (`megamat12_fly_side`). Not E160's megamat reading (its 17 odors and megamat input).

Beside each reading, for the like-for-like question: the shares of the responders (of record, and at matched response
rates) whose model spike count is below two or zero, since a model that fires less often than the flies reaches their
response rate under these readings through entries the model did not fire on (the coincidence-3 models fire all or
nothing); and the co-response on spike counts at one, two and three or more spikes, with the response rate at each.

E171's comparison models (the family, F-N x4 and x32, K0 and K-N x4) are read the same way from their saved APL16 reads
(E171_score's `register`, E136's `load_read`), on all eight wirings; their APL16 values must equal E171's
score_coresponse.csv (checked). Nothing is simulated or fitted.

Writes results/E14_oracle_coresponders/coresponse_probe.csv (one row per model, wiring and reading, the flies' rows
and E171's means over the wirings) and coresponse_probe_provenance.json.

Usage (from the repository root): nice -n 10 ./venv/bin/python -u -m analyses.E14_coresponse_probe
"""
from __future__ import annotations

import json
import socket
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence

import numpy as np
import pandas as pd

from kcq import harness as H
from kcq import population_fit as P
from kcq import stage_readings as R
from experiments import E160_coresponders as E160

NAME = 'E14_oracle_coresponders'
SCRIPT = 'analyses/E14_coresponse_probe.py'
OUT_CSV = 'coresponse_probe.csv'
OUT_PROV = 'coresponse_probe_provenance.json'
E14_WIRING = 'real'                 # E14 ran on the hemibrain's wiring only
READINGS = ('apl16/on', 'apl16/off')
BESIDE = 'megamat12/on'
E171_NAMES = ('family', 'F-N_x4', 'F-N_x32', 'K0', 'K-N_x4')
E171_EXP = 'E171_oracle_coresponders_stages'
IDENTITY_TOL = 1e-9


def e14_dir() -> Path:
    """E14's model-output archive in the shared directory."""
    return H.shared_dir() / 'data' / 'model_outputs' / NAME


def e14_tags(d: Optional[Path] = None) -> List[str]:
    """E14's saved models (the tags of its <tag>_info.json files), sorted."""
    d = e14_dir() if d is None else Path(d)
    return sorted(p.name[:-len('_info.json')] for p in d.glob('*_info.json'))


def e14_info(tag: str, d: Optional[Path] = None) -> dict:
    """One E14 model's info: base, variant, the set dosed ('coresponders', 'random', 'othergroup'; None for a base),
    the dose, the APL scale and threshold, and its response rates on raw counts."""
    d = e14_dir() if d is None else Path(d)
    i = json.loads((d / f'{tag}_info.json').read_text())
    p = i.get('params') or {}
    return dict(e14_base=i['base'], e14_variant=i['variant'], kc_set=i.get('kc_set') or '',
                dose=float(i['factor']) if i.get('factor') is not None else 1.0,
                apl_scale=float(p.get('wAPLKC', np.nan)), fixed_thr=float(p.get('fixed_thr', np.nan)),
                e14_rate_on=float(i['rate_on']), e14_rate_off=float(i['rate_off']))


def load_e14_run(tag: str, d: Optional[Path] = None) -> 'R.SavedRun':
    """One E14 model as a somata-only run (kcq.stage_readings' layout: conditions 'on' and 'off', each with
    'spike_counts' and 'responses'; input 'apl16'; the hemibrain's wiring). Odor columns stay as saved ('2h @ -3');
    the readings abbreviate them."""
    d = e14_dir() if d is None else Path(d)
    conds, files = {}, []
    for c in R.CONDITIONS:
        st = {}
        for k in ('responses', 'spike_counts'):
            f = d / f'{tag}_{R.CONDITION_FILE[c]}_{k}.parquet'
            st[k] = pd.read_parquet(f)
            files.append(R.file_record(f))
        conds[c] = st
    return R.SavedRun(source='E14', tag=tag, model='claw-dynamics', wiring=E14_WIRING, input_panel='apl16',
                      conditions=conds, files=files, settled=True, info=e14_info(tag, d))


def odors_per_kc(resp: pd.DataFrame) -> dict:
    """The number of odors a unit responds to (a table of E160's `responses`): the mean over units, and the mean over
    the units that respond to at least one."""
    k = np.nansum(np.asarray(resp, dtype=float), axis=1)
    return dict(odors_per_kc=float(k.mean()) if len(k) else np.nan,
                odors_per_responder=float(k[k > 0].mean()) if (k > 0).any() else np.nan)


def spike_shares(values: pd.DataFrame, raw: pd.DataFrame, criterion: float) -> dict:
    """Of the entries that respond in `values` (the reading's values, strictly above `criterion`), the shares whose
    model spike count (`raw`, the same KCs and odors) is below two (not a model response) and zero (a response made by
    the reading's noise alone)."""
    if not (values.index.equals(raw.index) and values.columns.equals(raw.columns)):
        raise ValueError('the values and the spike counts are not the same KCs and odors')
    resp = values.to_numpy(dtype=float) > criterion
    z = raw.to_numpy(dtype=float)
    n = resp.sum()
    return dict(below2=float((resp & (z < E160.MODEL_SPIKES)).sum() / n) if n else np.nan,
                zero=float((resp & (z < 1)).sum() / n) if n else np.nan)


def stats_row(values: pd.DataFrame, raw: pd.DataFrame, reading: str) -> dict:
    """A model's values at one reading through E160's `model_stats` (of record, with matched response rates) and its
    second reading (two or more spikes), with the odors per KC at both criteria; the shares of the responders of
    record and at matched rates (the mean over the flies) that had fewer than two spikes or none (`spike_shares`); and
    the co-response and response rate on spike counts at one, two and three or more spikes."""
    row, matched = E160.model_stats(values, reading, E160.RECORD_READING)
    rw, _ = E160.model_stats(raw, reading, E160.SECOND_READING)
    rec = spike_shares(values, raw, row['criterion'])
    mt = pd.DataFrame([spike_shares(values, raw, m['matched_criterion']) for m in matched]).mean()
    out = dict(value=row['co_response'], error=row['error'], flies_mean=row['flies_mean'],
               one_fly_unit=row['flies_unit'], flies_max_error=row['flies_atyp'] / row['flies_unit'],
               rate=row['rate'], none=row['none'], one_to_three=row['one_to_three'],
               four_or_more=row['four_or_more'], matched_value=row['matched_value'],
               matched_error=row['matched_error'], matched_attained_minus_fly=row['matched_attained_minus_fly'],
               matched_none=row['matched_none'], matched_one_to_three=row['matched_one_to_three'],
               matched_four_or_more=row['matched_four_or_more'], raw_value=rw['co_response'], raw_error=rw['error'],
               raw_rate=rw['rate'], raw_none=rw['none'], raw_four_or_more=rw['four_or_more'],
               n_kcs=int(values.shape[0]), n_odors=int(values.shape[1]),
               record_below2_share=rec['below2'], record_zero_share=rec['zero'],
               matched_below2_share=float(mt['below2']), matched_zero_share=float(mt['zero']))
    for c in (1, 2, 3):
        out[f'spikes_ge{c}_value'] = E160.co_response(E160.responses(raw, c, True))
        out[f'spikes_ge{c}_rate'] = E160.fly_rate(raw, c, True)
    out.update(odors_per_kc(E160.responses(values, row['criterion'])))
    out.update({f'raw_{k}': v for k, v in odors_per_kc(E160.responses(raw, E160.MODEL_SPIKES, True)).items()})
    return out


def apl16_rows(run, wiring: str) -> List[dict]:
    """A run at E160's two APL16 readings: E160's hook (`run_coresponse`) and `stats_row` on the same values, with
    the hook's value checked against `model_stats`'."""
    rows = []
    for reading in READINGS:
        hook = E160.run_coresponse(run, reading, wiring)
        vals = E160.model_values(run, reading, wiring)
        raw = E160.model_values(run, reading, wiring, second=True)
        s = stats_row(vals, raw, reading)
        if abs(hook['value'] - s['value']) > IDENTITY_TOL or abs(hook['error'] - s['error']) > IDENTITY_TOL:
            raise RuntimeError(f'{run.tag} {reading}: the hook and model_stats disagree')
        rows.append(dict(reading=reading, **s))
    return rows


_FS: Dict[str, dict] = {}


def megamat12_fly_side() -> dict:
    """Remy's four megamat flies on the 12 megamat odors of the APL16 panel, in the form of E160's `fly_side` (each
    fly's `table_stats` at the megamat criterion of record and along megamat's ladder, their co-responses, mean,
    one-fly unit and the most atypical fly's distance), registered in E160's cache under BESIDE so that E160's
    `model_stats` reads a model against it."""
    if 'fs' not in _FS:
        od = list(H.MEGAMAT12)
        e = E160.breadth_edges(len(od))
        tabs = E160.flies_of('megamat/kc_soma', od)
        crits = E160.criteria_of('megamat/kc_soma')
        stats = {lab: pd.DataFrame({f: E160.table_stats(t, c, e) for f, t in tabs.items()}).T for lab, c in crits}
        co = stats[E160.RECORD]['co_response'].to_numpy(dtype=float)
        lev = stats[E160.RECORD]['level_who'].to_numpy(dtype=float)
        _FS['fs'] = dict(names=list(tabs), tables=tabs, stats=stats, crits=dict(crits), co=co, mean=float(co.mean()),
                         unit=E160.one_fly_unit(co), atyp=float(np.max(np.abs(P._loo_diffs(co[:, None])[:, 0]))),
                         edges=e, odors=od, levels={f: E160._level_of('megamat/kc_soma', f) for f in tabs},
                         level_mean=float(lev.mean()),
                         level_atyp=float(np.max(np.abs(P._loo_diffs(lev[:, None])[:, 0]))))
    E160._C[('fly_side', BESIDE)] = _FS['fs']
    return _FS['fs']


def megamat12_rows(run, wiring: str) -> List[dict]:
    """A run's somata on the 12 megamat odors of its APL16 input under E134's soma reading of record (one curve set on
    the run's APL-on values against the megamat flies' pooled values on those odors, their noise and criterion; the
    second reading beside), read by `stats_row` against `megamat12_fly_side`."""
    fs = megamat12_fly_side()
    od = fs['odors']
    fm = E160.flies_map('megamat/kc_soma')
    pops = {}
    for rn in (E160.RECORD_READING, E160.SECOND_READING):
        p, _, _, _ = R.read_stage(run, 'kc_soma', 'megamat', od, R.reading_by_name('kc_soma', rn), fm,
                                  E160.seed_index(wiring))
        pops[rn] = p['on'].values[od]
    return [dict(reading=BESIDE, **stats_row(pops[E160.RECORD_READING], pops[E160.SECOND_READING], BESIDE))]


def model_rows(run, wiring: str) -> List[dict]:
    return apl16_rows(run, wiring) + megamat12_rows(run, wiring)


def flies_rows() -> List[dict]:
    """The flies at each reading: the mean, range, one-fly unit and the most atypical fly's distance of their
    co-response, and their response rate, shares of silent KCs and of KCs at four or more odors, and odors per KC,
    each the mean over the flies (with the range for the share at four or more)."""
    rows = []
    for reading in READINGS + (BESIDE,):
        fs = megamat12_fly_side() if reading == BESIDE else E160.fly_side(reading)
        st = fs['stats'][E160.RECORD]
        crit = fs['crits'][E160.RECORD]
        opk = pd.DataFrame([odors_per_kc(E160.responses(t, crit)) for t in fs['tables'].values()])
        rows.append(dict(group='flies', model='flies', wiring='', reading=reading, value=fs['mean'],
                         value_min=float(np.min(fs['co'])), value_max=float(np.max(fs['co'])),
                         one_fly_unit=fs['unit'], flies_max_error=fs['atyp'] / fs['unit'], n_flies=len(fs['names']),
                         rate=float(st['rate'].mean()), none=float(st['none'].mean()),
                         four_or_more=float(st['four_or_more'].mean()),
                         four_or_more_min=float(st['four_or_more'].min()),
                         four_or_more_max=float(st['four_or_more'].max()),
                         odors_per_kc=float(opk.odors_per_kc.mean()),
                         odors_per_responder=float(opk.odors_per_responder.mean()), n_odors=len(fs['odors'])))
    return rows


def e14_rows(log=print) -> List[dict]:
    rows = []
    for tag in e14_tags():
        run = load_e14_run(tag)
        for r in model_rows(run, E14_WIRING):
            rows.append(dict(group='E14', model=tag, wiring=E14_WIRING, **run.info, **r))
        log(f'E14 {tag}: read')
    return rows


def e171_rows(names: Sequence[str] = E171_NAMES, log=print) -> List[dict]:
    """E171's models on its eight wirings, from their saved APL16 reads."""
    from experiments import E136_stage_population_fit as F
    from experiments import E171_score as S
    S.register(F, list(names))
    rows = []
    for v in names:
        for w in F.WIRINGS:
            run = F.load_read(F.ReadPoint(v, 'apl16', w, None))
            if run is None:
                raise FileNotFoundError(f'E171 {v} apl16 {w}: no saved read')
            for r in model_rows(run, w):
                rows.append(dict(group='E171', model=v, wiring=w, **r))
        log(f'E171 {v}: read on {len(F.WIRINGS)} wirings')
    return rows


def e171_identity(df: pd.DataFrame) -> dict:
    """E171's APL16 values read here against its score_coresponse.csv (of record and matched): the largest absolute
    difference; RuntimeError above IDENTITY_TOL."""
    p = H.results_dir(E171_EXP) / 'score_coresponse.csv'
    saved = pd.read_csv(p, float_precision='round_trip').rename(columns={'name': 'model'})
    m = df[(df.group == 'E171') & df.reading.isin(READINGS)].merge(saved, on=['model', 'reading', 'wiring'],
                                                                     suffixes=('', '_saved'), validate='1:1')
    d = max(float((m[c] - m[f'{c}_saved']).abs().max()) for c in ('value', 'error', 'matched_value', 'matched_error'))
    if len(m) != len(E171_NAMES) * 8 * len(READINGS) or not d <= IDENTITY_TOL:
        raise RuntimeError(f"E171's values here differ from score_coresponse.csv: {len(m)} rows, largest {d}")
    return dict(file=str(p), sha256=R.file_record(p)['sha256'], rows=int(len(m)), largest_difference=d)


def e171_means(df: pd.DataFrame) -> pd.DataFrame:
    """E171's means over the eight wirings per model and reading (wiring 'mean'), with the number of wirings whose
    error of record lies beyond the most atypical fly's ('n_above', 'n_below')."""
    x = df[df.group == 'E171']
    num = [c for c in x.columns if c not in ('group', 'model', 'wiring', 'reading') and
           pd.api.types.is_numeric_dtype(x[c])]
    out = x.groupby(['model', 'reading'], sort=False)[num].mean().reset_index()
    cnt = x.groupby(['model', 'reading'], sort=False).apply(
        lambda g: pd.Series(dict(n_wirings=len(g), n_above=int((g.error > g.flies_max_error).sum()),
                                 n_below=int((g.error < -g.flies_max_error).sum()))), include_groups=False)
    return out.merge(cnt.reset_index(), on=['model', 'reading']).assign(group='E171', wiring='mean')


def main(argv: Optional[Sequence[str]] = None) -> Path:
    t0 = time.time()
    E160.require_lock()
    rows = flies_rows() + e14_rows() + e171_rows()
    df = pd.DataFrame(rows)
    ident = e171_identity(df)
    df = pd.concat([df, e171_means(df)], ignore_index=True, sort=False)
    lead = ['group', 'model', 'wiring', 'reading', 'e14_base', 'kc_set', 'dose', 'value', 'error', 'flies_max_error',
            'matched_value', 'matched_error', 'raw_value', 'rate', 'raw_rate', 'none', 'four_or_more',
            'matched_four_or_more', 'raw_four_or_more', 'odors_per_kc', 'odors_per_responder', 'raw_odors_per_kc',
            'raw_odors_per_responder', 'record_zero_share', 'matched_zero_share', 'spikes_ge1_value',
            'spikes_ge1_rate', 'spikes_ge2_value', 'spikes_ge2_rate', 'spikes_ge3_value', 'spikes_ge3_rate']
    df = df[[c for c in lead if c in df.columns] + [c for c in df.columns if c not in lead]]
    d = H.results_dir(NAME)
    out = d / OUT_CSV
    tmp = out.with_name(f'.{out.name}.{socket.gethostname()}.tmp')
    df.to_csv(tmp, index=False)
    tmp.replace(out)
    e14_files = [R.file_record(e14_dir() / f'{t}_{R.CONDITION_FILE[c]}_{k}.parquet') for t in e14_tags()
                 for c in R.CONDITIONS for k in ('responses', 'spike_counts')]
    prov = dict(script=SCRIPT, host=socket.gethostname().split('.')[0], time=time.strftime('%Y-%m-%d %H:%M'),
                seconds=round(time.time() - t0, 1), commits=H.code_commits(),
                e160_lock_sha256=E160.require_lock()['sha256'],
                question=("Tom, 2026-12-14: what is the co-response for E14's outputs; if E14 removed broad KCs more "
                          "effectively, why; is it a failure of E171's model family"),
                readings=dict(apl16=("E160's 'apl16/on' (control flies) and 'apl16/off' (APL output blocked (TNT)): "
                                     "run_coresponse and model_stats, of record, matched response rates, two or more "
                                     "spikes"),
                              megamat12=("beside: the somata on the 12 megamat odors of the APL16 input, E134's soma "
                                         "reading of record against Remy's four megamat flies on those odors "
                                         "(megamat12_fly_side), E160's model_stats")),
                e14=dict(dir=str(e14_dir()), wiring=E14_WIRING, seed_index=E160.seed_index(E14_WIRING),
                         files=e14_files),
                e171=dict(names=list(E171_NAMES), identity=ident),
                output=dict(file=str(out), rows=int(len(df)), sha256=R.file_record(out)['sha256']))
    (d / OUT_PROV).write_text(json.dumps(prov, indent=1, default=str) + '\n')
    print(f'wrote {out} ({len(df)} rows) in {time.time() - t0:.0f} s')
    return out


if __name__ == '__main__':
    main()
