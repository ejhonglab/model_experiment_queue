"""Tests of data_prep/fetch_al_connectome.py against a fake neuPrint server: no network, no token, every output in
tmp_path."""
import json
import re

import pandas as pd
import pytest

from data_prep import fetch_al_connectome as F

TOKEN = 'SECRET-TOKEN-0123456789'

META = {
    'hemibrain:v1.2.1': {'ROIs': ['AL(R)', 'AL-DA1(R)', 'AL-VA2(R)', 'CA(R)', 'LH(R)'], 'superLevelROIs': ['AL(R)'],
        'uuid': 'u1', 'last-mod': '2020-01-01'},
    'male-cns:v0.8': {'ROIs': ['AL(L)', 'AL(R)'], 'uuid': 'u8', 'last-mod': '2025-01-01'},
    'male-cns:v0.10': {'ROIs': ['AL(L)', 'AL(R)', 'CA(L)'], 'uuid': 'u10', 'last-mod': '2026-01-01'},
    'manc:v1.0': {'ROIs': ['T1(L)'], 'uuid': 'm', 'last-mod': '2023-01-01'},
}


def _info(**rois):
    return json.dumps({k.replace('_L', '(L)').replace('_R', '(R)').replace('AL_', 'AL-'): v for k, v in rois.items()})


# bodyId -> properties, as the server holds them (roiInfo a JSON string, ROI flags as booleans)
NEURONS = {
    11: {'bodyId': 11, 'type': 'ORN_DA1', 'instance': 'ORN_DA1_R', 'status': 'Traced', 'pre': 200, 'post': 40,
         'AL(R)': True, 'AL-DA1(R)': True, 'somaLocation': {'type': 'Point', 'coordinates': [1, 2, 3]},
         'roiInfo': _info(AL_R={'pre': 180, 'post': 30}, AL_DA1_R={'pre': 150, 'post': 20})},
    12: {'bodyId': 12, 'type': 'DA1_lPN', 'instance': 'DA1_lPN_R', 'status': 'Traced', 'pre': 500, 'post': 900,
         'AL(R)': True, 'CA(R)': True,
         'roiInfo': _info(AL_R={'pre': 40, 'post': 700}, CA_R={'pre': 300, 'post': 10})},
    13: {'bodyId': 13, 'type': 'lLN2F_a', 'instance': 'lLN2F_a_R', 'status': 'Traced', 'pre': 3000, 'post': 3000,
         'AL(R)': True, 'roiInfo': _info(AL_R={'pre': 2900, 'post': 2800})},
    14: {'bodyId': 14, 'type': 'KCg-m', 'instance': 'KCg-m_R', 'status': 'Traced', 'pre': 400, 'post': 400,
         'AL(R)': True, 'roiInfo': _info(AL_R={'pre': 3, 'post': 7}, CA_R={'pre': 100, 'post': 200})},
    15: {'bodyId': 15, 'type': 'M_vPNml50', 'instance': 'M_vPNml50_R', 'status': 'Traced', 'pre': 100, 'post': 300,
         'AL(R)': True, 'roiInfo': _info(AL_R={'pre': 20, 'post': 200})},
}

# (pre, post) -> (weight over the volume, roiInfo)
EDGES = {
    (11, 12): (60, _info(AL_R={'pre': 10, 'post': 50}, AL_DA1_R={'pre': 8, 'post': 40})),
    (11, 13): (12, _info(AL_R={'pre': 3, 'post': 12})),
    (11, 14): (5, _info(AL_R={'pre': 1, 'post': 5})),       # 14 is not kept: dropped
    (13, 12): (30, _info(AL_R={'pre': 9, 'post': 25}, LH_R={'pre': 2, 'post': 5})),
    (12, 15): (4, _info(CA_R={'pre': 1, 'post': 4})),       # no AL synapse: no row
}


class FakeClient(F.Neuprint):
    """F.Neuprint with its HTTP layer replaced by the tables above; records every query."""

    def __init__(self):
        super().__init__('https://example.invalid', TOKEN, session=object())
        self.queries = []

    def datasets(self):
        return META

    def version(self):
        return '1.7.3'

    def cypher(self, dataset, query):
        self.queries.append((dataset, query))
        if 'properties(n)' in query:
            last = int(re.search(r'n\.bodyId > (-?\d+)', query).group(1))
            limit = int(re.search(r'LIMIT (\d+)', query).group(1))
            rois = re.findall(r'n\.`([^`]+)`', query)
            ids = sorted(i for i, p in NEURONS.items() if i > last and any(p.get(r) for r in rois))[:limit]
            return [{'bodyId': i, 'props': NEURONS[i]} for i in ids]
        if 'ConnectsTo' in query:
            pre = {int(x) for x in re.search(r'a\.bodyId IN \[([\d, ]*)\]', query).group(1).split(',') if x.strip()}
            rois = re.findall(r'b\.`([^`]+)`', query)
            return [{'bodyId_pre': a, 'bodyId_post': b, 'weight': w, 'roiInfo': ri}
                for (a, b), (w, ri) in EDGES.items() if a in pre and any(NEURONS[b].get(r) for r in rois)]
        if 'keys(n)' in query:
            return [{'k': list(p)} for p in NEURONS.values()]
        raise AssertionError(query)


def test_resolve_datasets_takes_newest_version_and_exact_names():
    assert F.resolve_datasets(META, ['hemibrain:v1.2.1', 'male-cns']) == ['hemibrain:v1.2.1', 'male-cns:v0.10']
    assert F.resolve_datasets(META, ['male-cns:v0.8']) == ['male-cns:v0.8']
    with pytest.raises(SystemExit):
        F.resolve_datasets(META, ['flywire'])


def test_al_rois():
    top, every = F.al_rois(META['hemibrain:v1.2.1'])
    assert top == ['AL(R)']
    assert every == ['AL(R)', 'AL-DA1(R)', 'AL-VA2(R)']
    assert F.al_rois(META['male-cns:v0.10'])[0] == ['AL(L)', 'AL(R)']
    assert F.al_rois(META['manc:v1.0']) == ([], [])


@pytest.mark.parametrize('type_, glom', [('ORN_DA1', 'DA1'), ('ORN_VM7d', 'VM7d'), ('DA1_lPN', 'DA1'),
    ('VM7d_adPN', 'VM7d'), ('M_vPNml50', None), ('lLN2F_a', None), ('KCg-m', None), (None, None), ('', None)])
def test_glomerulus_guess(type_, glom):
    assert F.glomerulus_guess(type_) == glom


def test_fetch_neurons_pages_and_keeps_only_al_neurons():
    c = FakeClient()
    top, every = F.al_rois(META['hemibrain:v1.2.1'])
    df = F.fetch_neurons(c, 'hemibrain:v1.2.1', top, every, META['hemibrain:v1.2.1']['ROIs'], 50, page=2)
    assert df['bodyId'].tolist() == [11, 12, 13, 15]          # 14 has 10 AL synapses, under 50
    assert sum('properties(n)' in q for _, q in c.queries) == 3  # pages of 2: 11-12, 13-14, 15
    row = df.set_index('bodyId').loc[11]
    assert (row['al_pre'], row['al_post']) == (180, 30)
    assert row['glomerulus_guess'] == 'DA1'
    assert json.loads(row['roiInfo_al']) == {'AL(R)': {'pre': 180, 'post': 30}, 'AL-DA1(R)': {'pre': 150, 'post': 20}}
    assert json.loads(row['somaLocation']) == {'coordinates': [1, 2, 3], 'type': 'Point'}
    for flag in ('AL(R)', 'AL-DA1(R)', 'CA(R)', 'roiInfo'):
        assert flag not in df.columns


def test_fetch_pairs_by_al_roi_among_kept_neurons():
    c = FakeClient()
    top, every = F.al_rois(META['hemibrain:v1.2.1'])
    df = F.fetch_pairs(c, 'hemibrain:v1.2.1', [11, 12, 13, 15], top, every, chunk=2)
    got = {(r.bodyId_pre, r.bodyId_post, r.roi): (r.weight, r.weight_total) for r in df.itertuples()}
    assert got == {(11, 12, 'AL(R)'): (50, 60), (11, 12, 'AL-DA1(R)'): (40, 60), (11, 13, 'AL(R)'): (12, 12),
        (13, 12, 'AL(R)'): (25, 30)}
    assert sum('ConnectsTo' in q for _, q in c.queries) == 2


def test_main_writes_files_manifest_and_never_the_token(tmp_path, monkeypatch):
    monkeypatch.setenv(F.TOKEN_VAR, TOKEN)
    monkeypatch.setattr(F, 'Neuprint', lambda server, token: FakeClient())
    F.main(['--out', str(tmp_path), '--datasets', 'hemibrain:v1.2.1', '--page', '2', '--chunk', '2'])
    out = tmp_path / 'hemibrain_v1.2.1'
    names = sorted(p.name for p in out.iterdir())
    assert names == ['README.md', 'manifest.json', 'neurons.parquet', 'pairs_al.parquet', 'rois.json']
    man = json.loads((out / 'manifest.json').read_text())
    assert man['dataset'] == 'hemibrain:v1.2.1' and man['dataset_uuid'] == 'u1' and man['server_version'] == '1.7.3'
    assert man['row_counts'] == {'neurons.parquet': 4, 'pairs_al.parquet': 4}
    for name, f in man['files'].items():
        assert f['sha256'] == F._sha256(out / name)
    assert len(pd.read_parquet(out / 'pairs_al.parquet')) == 4
    for p in out.iterdir():
        assert TOKEN.encode() not in p.read_bytes()
    # a second run skips the folder unless --overwrite
    before = (out / 'manifest.json').read_text()
    F.main(['--out', str(tmp_path), '--datasets', 'hemibrain:v1.2.1'])
    assert (out / 'manifest.json').read_text() == before


def test_main_needs_the_token(monkeypatch):
    monkeypatch.delenv(F.TOKEN_VAR, raising=False)
    with pytest.raises(SystemExit) as e:
        F.main(['--list'])
    assert F.TOKEN_VAR in str(e.value)


def test_list_prints_al_rois_and_writes_nothing(tmp_path, monkeypatch, capsys):
    monkeypatch.setenv(F.TOKEN_VAR, TOKEN)
    monkeypatch.setattr(F, 'Neuprint', lambda server, token: FakeClient())
    monkeypatch.chdir(tmp_path)
    F.main(['--list'])
    out = capsys.readouterr().out
    assert 'hemibrain:v1.2.1: AL ROIs' in out and 'manc:v1.0: AL ROIs none' in out
    assert 'neuron properties:' in out and TOKEN not in out
    assert list(tmp_path.iterdir()) == []


class _Resp:
    def __init__(self, status, body):
        self.status_code, self._body = status, body

    def raise_for_status(self):
        if self.status_code >= 400:
            raise RuntimeError(f'HTTP {self.status_code}')

    def json(self):
        return self._body


class _Session:
    def __init__(self, responses):
        self.responses, self.calls = list(responses), []

    def request(self, method, url, headers=None, json=None, timeout=None):
        self.calls.append((method, url, headers, json))
        return self.responses.pop(0)


def test_client_sends_token_in_header_and_cypher_in_body(monkeypatch):
    monkeypatch.setattr(F.time, 'sleep', lambda s: None)
    s = _Session([_Resp(500, {}), _Resp(200, {'columns': ['a', 'b'], 'data': [[1, 2], [3, 4]]})])
    c = F.Neuprint('https://example.invalid/', TOKEN, session=s, retries=3)
    assert c.cypher('hemibrain:v1.2.1', 'RETURN 1') == [{'a': 1, 'b': 2}, {'a': 3, 'b': 4}]
    method, url, headers, body = s.calls[-1]
    assert (method, url) == ('POST', 'https://example.invalid/api/custom/custom')
    assert headers['Authorization'] == f'Bearer {TOKEN}'
    assert body == {'cypher': 'RETURN 1', 'dataset': 'hemibrain:v1.2.1'}
    assert len(s.calls) == 2                                  # one retry after the 500


def test_client_stops_on_a_refused_token():
    c = F.Neuprint('https://example.invalid', TOKEN, session=_Session([_Resp(401, {})]))
    with pytest.raises(SystemExit) as e:
        c.datasets()
    assert TOKEN not in str(e.value)
