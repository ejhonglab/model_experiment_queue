"""Fetches the antennal lobe of the hemibrain and the male CNS from neuPrint, for what the antennal lobe's wiring
predicts (E209).

    export NEUPRINT_APPLICATION_CREDENTIALS='<token>'      # in your own shell; this script never writes or prints it
    ./venv/bin/python -m data_prep.fetch_al_connectome --list     # the datasets the token sees and their AL ROIs
    ./venv/bin/python -m data_prep.fetch_al_connectome            # both datasets, into the shared directory

**Not to be run until Tom widens the connectome rule of 2026-11-17** (CLAUDE.md, "Connectome data"): the queue's
connectome tables are Pratyush's, and his hold the calyx only. E209's entry in experiment_priorities.md asks Tom
whether these same two connectomes' antennal lobes may be read straight from neuPrint. The token is free, from the
account page of https://neuprint.janelia.org (account menu > Auth Token); it is read from the environment only.

A name in --datasets without a version (`male-cns`) takes the newest version the server lists; `--list` shows them,
and the manifest records the one used. Pass an exact name (`--datasets hemibrain:v1.2.1 male-cns:v0.9`) to pin one.

Written per dataset to <out>/<dataset, ':' as '_'>/ (default <shared directory>/data/al_connectome_neuprint/):
- neurons.parquet: every traced neuron (:Neuron) with at least --min-al-synapses synapses (pre + post, default 50)
  inside the dataset's top-level antennal-lobe ROIs (AL(L), AL(R)): ORNs, PNs, LNs and any other neuron with that
  much of itself in the lobe. Columns: bodyId; al_pre, al_post (summed over the top-level AL ROIs); roiInfo_al (the
  per-ROI pre / post counts in every AL ROI, JSON); glomerulus_guess (from the type name only: `ORN_DA1` and
  `DA1_lPN` give DA1, multiglomerular `M_*` types none); and every other property the server holds for the neuron
  (type, instance, status, pre, post, side, class fields, predicted transmitter, ...), under the server's names,
  non-scalar values as JSON. The ROI flags themselves are left out.
- pairs_al.parquet: for every ordered pair of those neurons with a synapse in the lobe, one row per AL ROI (the
  top-level ones and their sub-ROIs, glomeruli where the dataset has them): bodyId_pre, bodyId_post, roi, weight
  (the connection's PSD count in that ROI, as neuprint-python's fetch_adjacencies weighs it) and weight_total (the
  connection's count over the whole volume).
- rois.json: every ROI the dataset lists, and which were taken as the lobe's.
- manifest.json: server, dataset, its uuid and last-modified time, the server's version, the parameters, row counts,
  each file's sha256 and size, the time, the host and this repository's commit. No token.
- README.md: these files and columns.

Synapse positions are not fetched: E209's first steps use pair counts only. Each query is retried up to three times;
a dataset whose folder already has a manifest is skipped unless --overwrite is given.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import re
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import pandas as pd

SERVER = 'https://neuprint.janelia.org'
DATASETS = ('hemibrain:v1.2.1', 'male-cns')
TOKEN_VAR = 'NEUPRINT_APPLICATION_CREDENTIALS'
AL_TOP = re.compile(r'^AL\((L|R)\)$')
AL_ANY = r'^AL[-(]'
HERE = Path(__file__).resolve().parents[1]  # the repository root


class Neuprint:
    """A minimal neuPrint HTTP client: GET of the server's metadata, POST of Cypher queries.

    Args:
        server: the server's URL.
        token: the neuPrint token, sent in the Authorization header only.
        session: a requests.Session-like object (tests pass a fake one).
        timeout: seconds per request.
        retries: attempts per request before the error is raised.
    """

    def __init__(self, server: str, token: str, session=None, timeout: float = 600, retries: int = 3):
        if session is None:
            import requests
            session = requests.Session()
        self.server = server.rstrip('/')
        self.session = session
        self.timeout = timeout
        self.retries = retries
        self._headers = {'Authorization': f'Bearer {token}', 'Content-Type': 'application/json',
            'User-Agent': 'kc-queue-al-connectome-fetch'}

    def _request(self, method: str, path: str, body: Optional[dict] = None) -> dict:
        url = f'{self.server}{path}'
        for attempt in range(self.retries):
            try:
                r = self.session.request(method, url, headers=self._headers, json=body, timeout=self.timeout)
                if r.status_code in (401, 403):
                    sys.exit(f'neuPrint refused the token ({r.status_code}): it is missing, expired or wrong. Get a '
                        f'new one at {self.server} (account menu > Auth Token) and export it as {TOKEN_VAR}.')
                r.raise_for_status()
                return r.json()
            except SystemExit:
                raise
            except Exception as e:
                if attempt == self.retries - 1:
                    raise RuntimeError(f'{method} {path} failed after {self.retries} attempts: '
                        f'{type(e).__name__}: {str(e)[:300]}') from None
                time.sleep(5 * (attempt + 1))

    def datasets(self) -> Dict[str, dict]:
        """{dataset name: its metadata (ROIs, uuid, last-mod, ...)}, as /api/dbmeta/datasets gives it."""
        return self._request('GET', '/api/dbmeta/datasets')

    def version(self) -> Optional[str]:
        """The server's version string, or None if it does not say."""
        try:
            v = self._request('GET', '/api/dbmeta/version')
        except RuntimeError:
            return None
        return v.get('Version') if isinstance(v, dict) else str(v)

    def cypher(self, dataset: str, query: str) -> List[dict]:
        """Runs a Cypher query on one dataset and returns its rows as dicts keyed by the RETURN names."""
        out = self._request('POST', '/api/custom/custom', {'cypher': query, 'dataset': dataset})
        cols = out.get('columns', [])
        return [dict(zip(cols, row)) for row in out.get('data', [])]


def _version_key(name: str) -> Tuple[int, ...]:
    return tuple(int(x) for x in re.findall(r'\d+', name.split(':', 1)[1] if ':' in name else ''))


def resolve_datasets(meta: Dict[str, dict], wanted: Sequence[str]) -> List[str]:
    """Each wanted name as the server lists it: an exact name as is, a name without a version as its newest version.

    Raises SystemExit, listing what the server has, if a name matches nothing.
    """
    out = []
    for w in wanted:
        if w in meta:
            out.append(w)
            continue
        cands = sorted((k for k in meta if ':' not in w and k.split(':', 1)[0] == w), key=_version_key)
        if not cands:
            sys.exit(f'no dataset {w!r} on the server; it lists: {", ".join(sorted(meta))}')
        out.append(cands[-1])
    return out


def al_rois(entry: dict, regex: str = AL_ANY) -> Tuple[List[str], List[str]]:
    """(top-level AL ROIs, all AL ROIs) among a dataset's ROIs: AL(L) and AL(R), then every ROI matching `regex`."""
    rois = list(entry.get('ROIs') or [])
    for r in entry.get('superLevelROIs') or []:
        if r not in rois:
            rois.append(r)
    top = [r for r in rois if AL_TOP.match(r)]
    pat = re.compile(regex)
    every = top + [r for r in rois if pat.match(r) and r not in top]
    return top, every


def glomerulus_guess(type_: Optional[str]) -> Optional[str]:
    """The glomerulus a type name gives, if it gives one: 'ORN_DA1' and 'DA1_lPN' give 'DA1'; 'M_vPNml50', an LN or
    None give None. A guess from the name only: E209's first step matches names to the model's glomeruli."""
    if not isinstance(type_, str) or not type_:
        return None
    m = re.match(r'^(?:ORN|TRN|HRN)_([A-Za-z0-9]+)$', type_)
    if m:
        return m.group(1)
    if type_.startswith('M_') or '_' not in type_:
        return None
    head, rest = type_.split('_', 1)
    if 'PN' in rest and re.match(r'^[A-Z]{1,3}[0-9]*[a-z]*$', head):
        return head
    return None


def _roi_info(value) -> dict:
    if isinstance(value, dict):
        return value
    if not value:
        return {}
    try:
        return json.loads(value)
    except (TypeError, ValueError):
        return {}


def _scalar(v):
    return v if v is None or isinstance(v, (str, int, float, bool)) else json.dumps(v, sort_keys=True)


def fetch_neurons(client: Neuprint, dataset: str, top: Sequence[str], every: Sequence[str], all_rois: Iterable[str],
        min_al_synapses: int, page: int = 5000) -> pd.DataFrame:
    """Every :Neuron with at least `min_al_synapses` synapses (pre + post) in the top-level AL ROIs, one row each."""
    cond = ' OR '.join(f'n.`{r}`' for r in top)
    skip = set(all_rois) | {'roiInfo'}
    rows, last = [], -1
    while True:
        q = (f'MATCH (n:Neuron) WHERE ({cond}) AND n.bodyId > {last} '
            f'RETURN n.bodyId AS bodyId, properties(n) AS props ORDER BY n.bodyId LIMIT {page}')
        got = client.cypher(dataset, q)
        for r in got:
            props = r['props'] or {}
            info = _roi_info(props.get('roiInfo'))
            al_pre = sum(int((info.get(x) or {}).get('pre', 0)) for x in top)
            al_post = sum(int((info.get(x) or {}).get('post', 0)) for x in top)
            if al_pre + al_post < min_al_synapses:
                continue
            row = {'bodyId': int(r['bodyId']), 'al_pre': al_pre, 'al_post': al_post,
                'roiInfo_al': json.dumps({x: info[x] for x in every if x in info}, sort_keys=True)}
            row.update({k: _scalar(v) for k, v in props.items() if k not in skip and k != 'bodyId'})
            row['glomerulus_guess'] = glomerulus_guess(props.get('type'))
            rows.append(row)
        if len(got) < page:
            break
        last = int(got[-1]['bodyId'])
    df = pd.DataFrame(rows)
    if df.empty:
        return pd.DataFrame(columns=['bodyId', 'al_pre', 'al_post', 'roiInfo_al', 'glomerulus_guess'])
    first = ['bodyId', 'type', 'instance', 'glomerulus_guess', 'status', 'pre', 'post', 'al_pre', 'al_post']
    cols = [c for c in first if c in df.columns] + sorted(c for c in df.columns if c not in first)
    return df[cols].sort_values('bodyId').reset_index(drop=True)


def fetch_pairs(client: Neuprint, dataset: str, ids: Sequence[int], top: Sequence[str], every: Sequence[str],
        chunk: int = 200) -> pd.DataFrame:
    """The synapse counts by AL ROI between every ordered pair of `ids`: one row per pair and ROI with a count."""
    keep = set(int(i) for i in ids)
    cond = ' OR '.join(f'b.`{r}`' for r in top)
    rows = []
    ids = sorted(keep)
    for i in range(0, len(ids), chunk):
        part = ', '.join(str(x) for x in ids[i:i + chunk])
        q = (f'MATCH (a:Neuron)-[w:ConnectsTo]->(b:Neuron) WHERE a.bodyId IN [{part}] AND ({cond}) '
            'RETURN a.bodyId AS bodyId_pre, b.bodyId AS bodyId_post, w.weight AS weight, w.roiInfo AS roiInfo')
        for r in client.cypher(dataset, q):
            post = int(r['bodyId_post'])
            if post not in keep:
                continue
            info = _roi_info(r.get('roiInfo'))
            for roi in every:
                n = int((info.get(roi) or {}).get('post', 0))
                if n > 0:
                    rows.append((int(r['bodyId_pre']), post, roi, n, int(r.get('weight') or 0)))
    df = pd.DataFrame(rows, columns=['bodyId_pre', 'bodyId_post', 'roi', 'weight', 'weight_total'])
    return df.sort_values(['bodyId_pre', 'bodyId_post', 'roi']).reset_index(drop=True)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def _git(args: Sequence[str]) -> Optional[str]:
    try:
        return subprocess.run(['git', *args], cwd=HERE, capture_output=True, text=True, check=True).stdout.strip()
    except Exception:
        return None


README = """# The antennal lobe of {dataset}, from neuPrint

Fetched {generated} by data_prep/fetch_al_connectome.py (model_experiment_queue {commit}), for what the antennal
lobe's wiring predicts (E209). Server {server}, dataset {dataset} (uuid {uuid}, last modified {last_mod}). The
connectome rule of 2026-11-17 limits the queue to Pratyush's tables until Tom widens it; these tables are read only
under his word (docs/decisions.md).

- `neurons.parquet` ({n_neurons} rows): every traced neuron with at least {min_syn} synapses (pre + post) in
  {top}. `al_pre`, `al_post`: its synapses there. `roiInfo_al`: its pre / post counts in every AL ROI (JSON).
  `glomerulus_guess`: from the type name only (ORN_DA1, DA1_lPN give DA1). The other columns are the server's own
  neuron properties, under its names.
- `pairs_al.parquet` ({n_pairs} rows): one row per ordered pair of those neurons and AL ROI with a synapse there.
  `weight`: the connection's PSD count in the ROI; `weight_total`: over the whole volume.
- `rois.json`: the dataset's ROIs; `al_top` and `al_all` are those taken as the lobe's.
- `manifest.json`: the parameters, row counts and each file's sha256.
"""


def fetch_dataset(client: Neuprint, dataset: str, entry: dict, out: Path, min_al_synapses: int, regex: str,
        page: int, chunk: int, server_version: Optional[str]) -> dict:
    """Fetches one dataset into `out` and returns its manifest."""
    top, every = al_rois(entry, regex)
    if not top:
        sys.exit(f'{dataset}: no top-level antennal-lobe ROI (AL(L) or AL(R)) among its ROIs; see --list')
    all_rois = list(entry.get('ROIs') or []) + list(entry.get('superLevelROIs') or [])
    print(f'{dataset}: AL ROIs {top} and {len(every) - len(top)} sub-ROIs', flush=True)
    neurons = fetch_neurons(client, dataset, top, every, all_rois, min_al_synapses, page)
    print(f'{dataset}: {len(neurons)} neurons with >= {min_al_synapses} AL synapses', flush=True)
    pairs = fetch_pairs(client, dataset, neurons['bodyId'].tolist(), top, every, chunk)
    print(f'{dataset}: {len(pairs)} pair-ROI rows', flush=True)
    out.mkdir(parents=True, exist_ok=True)
    neurons.to_parquet(out / 'neurons.parquet', index=False)
    pairs.to_parquet(out / 'pairs_al.parquet', index=False)
    (out / 'rois.json').write_text(json.dumps({'rois': all_rois, 'al_top': top, 'al_all': every}, indent=1) + '\n')
    generated = datetime.now(timezone.utc).isoformat(timespec='seconds')
    commit = _git(['rev-parse', 'HEAD'])
    files = {}
    for name in ('neurons.parquet', 'pairs_al.parquet', 'rois.json'):
        files[name] = {'sha256': _sha256(out / name), 'bytes': (out / name).stat().st_size}
    manifest = dict(generated=generated, host=platform.node(), server=client.server, dataset=dataset,
        dataset_uuid=entry.get('uuid'), dataset_last_mod=entry.get('last-mod'), server_version=server_version,
        script='data_prep/fetch_al_connectome.py', queue_commit=commit, queue_dirty=bool(_git(['status', '--porcelain',
            '--', 'data_prep/fetch_al_connectome.py'])),
        params=dict(min_al_synapses=min_al_synapses, al_roi_regex=regex, al_top=top, page=page, chunk=chunk,
            weight='PSD count of the connection in the ROI (roiInfo post)'),
        row_counts={'neurons.parquet': len(neurons), 'pairs_al.parquet': len(pairs)}, files=files)
    (out / 'README.md').write_text(README.format(dataset=dataset, generated=generated, commit=(commit or '?')[:12],
        server=client.server, uuid=entry.get('uuid'), last_mod=entry.get('last-mod'), n_neurons=len(neurons),
        min_syn=min_al_synapses, top=', '.join(top), n_pairs=len(pairs)))
    (out / 'manifest.json').write_text(json.dumps(manifest, indent=1) + '\n')
    return manifest


def list_datasets(client: Neuprint, meta: Dict[str, dict], regex: str) -> None:
    """Prints each dataset with its AL ROIs and, for those with an AL, the neuron property names of a few neurons."""
    for name in sorted(meta, key=lambda k: (k.split(':', 1)[0], _version_key(k))):
        top, every = al_rois(meta[name], regex)
        print(f'{name}: AL ROIs {top or "none"}; {len(every) - len(top)} sub-ROIs'
            + (f' (e.g. {", ".join(every[len(top):len(top) + 6])})' if len(every) > len(top) else ''))
        if top:
            cond = ' OR '.join(f'n.`{r}`' for r in top)
            rows = client.cypher(name, f'MATCH (n:Neuron) WHERE {cond} RETURN keys(n) AS k LIMIT 50')
            keys = sorted({k for r in rows for k in (r['k'] or []) if k not in set(every)})
            print(f'  neuron properties: {", ".join(keys)}')


def default_out() -> Path:
    from kcq.search_index import shared_dir
    return shared_dir() / 'data' / 'al_connectome_neuprint'


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--list', action='store_true', help='list the datasets and their AL ROIs; write nothing')
    ap.add_argument('--datasets', nargs='+', default=list(DATASETS))
    ap.add_argument('--out', type=Path, default=None, help='default: <shared directory>/data/al_connectome_neuprint')
    ap.add_argument('--min-al-synapses', type=int, default=50)
    ap.add_argument('--al-roi-regex', default=AL_ANY, help='ROIs taken as the lobe besides AL(L) and AL(R)')
    ap.add_argument('--page', type=int, default=5000)
    ap.add_argument('--chunk', type=int, default=200)
    ap.add_argument('--overwrite', action='store_true')
    ap.add_argument('--server', default=SERVER)
    args = ap.parse_args(argv)
    token = os.environ.get(TOKEN_VAR, '')
    if not token:
        sys.exit(f'{TOKEN_VAR} is not set. Get a token at {args.server} (account menu > Auth Token) and run\n'
            f"  export {TOKEN_VAR}='<token>'\nin the shell that runs this script.")
    client = Neuprint(args.server, token)
    meta = client.datasets()
    if args.list:
        list_datasets(client, meta, args.al_roi_regex)
        return
    names = resolve_datasets(meta, args.datasets)
    out_root = args.out or default_out()
    version = client.version()
    for name in names:
        out = out_root / name.replace(':', '_')
        if (out / 'manifest.json').exists() and not args.overwrite:
            print(f'{name}: {out} already has a manifest; skipped (--overwrite to fetch again)')
            continue
        fetch_dataset(client, name, meta[name], out, args.min_al_synapses, args.al_roi_regex, args.page,
            args.chunk, version)
        print(f'{name}: done -> {out}', flush=True)


if __name__ == '__main__':
    main()
