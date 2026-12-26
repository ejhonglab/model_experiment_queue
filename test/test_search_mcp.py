"""kcq/search_mcp.py, the search as an MCP server, called in process on a small made-up index."""
import io
import json
from pathlib import Path

import pytest

from kcq import papers as P
from kcq import search as S
from kcq import search_index as I
from kcq import search_log as L
from kcq import search_mcp as M

NOTE = '# E7 — A made-up fall over the pulse\n\n## Results\n\nThe boutons keep 0.68 of their responders.\n'
DECISIONS = '# Decisions\n\n## 2099-12-14 08:00, Tom: a made-up ruling\n\nBouton gains may be fitted for E7.\n'
PAPER = P.front_matter(dict(title='A made-up paper', authors='Doe J', year='2020', doi='10.1/x')) + (
    '## Results\n\nBoutons deplete.\n\n## Discussion\n\nThis was compared with FAFB there.\n')


@pytest.fixture(autouse=True)
def log(tmp_path, monkeypatch):
    """A log of its own for each test, never this host's."""
    path = tmp_path / 'log' / L.NAME
    monkeypatch.setattr(L, 'log_path', lambda: path)
    monkeypatch.delenv('KC_SEARCH_LOG', raising=False)
    monkeypatch.setenv('CLAUDE_CODE_SESSION_ID', 'a-session')
    return path


@pytest.fixture
def index(tmp_path, monkeypatch):
    """The real functions on made-up files, without the papers' model."""
    shared, repo, root = tmp_path / 'shared', tmp_path / 'repo', tmp_path / 'index'
    for d in (shared / 'notes', shared / 'add_to_reports', shared / P.PAPERS_DIR / 'text', repo / 'docs'):
        d.mkdir(parents=True)
    (shared / 'E7_fall.md').write_text(NOTE)
    (repo / 'docs' / 'decisions.md').write_text(DECISIONS)
    (shared / P.PAPERS_DIR / 'text' / 'doe_2020.md').write_text(PAPER)
    connect = I.connect
    monkeypatch.setattr(I, 'connect', lambda *_: connect(root))

    def open_index(update=True, log=None):
        db = I.connect()
        I.update(db, I.queue_sources(shared, repo) + P.paper_sources(shared), model=None, root=root)
        return db, None

    monkeypatch.setattr(S, 'open_index', open_index)
    return shared


def ask(*messages):
    """The server's answers to JSON-RPC messages, by their id."""
    out = io.StringIO()
    M.serve(io.StringIO(''.join(json.dumps(dict(jsonrpc='2.0', **m)) + '\n' for m in messages)), out)
    return {a['id']: a for a in map(json.loads, out.getvalue().splitlines())}


def call(tool, **args):
    r = ask(dict(id=1, method='tools/call', params=dict(name=tool, arguments=args)))[1]['result']
    return r['isError'], r['content'][0]['text']


def test_the_handshake():
    answers = ask(
        dict(id=0, method='initialize', params=dict(protocolVersion='2025-06-18', capabilities={}, clientInfo={})),
        dict(method='notifications/initialized'), dict(id='a', method='ping'), dict(id=2, method='resources/list'),
        dict(id=3, method='initialize', params=dict(protocolVersion='1999-01-01')))
    assert set(answers) == {0, 'a', 2, 3}, 'a notification gets no answer'
    assert answers[0]['result']['protocolVersion'] == '2025-06-18'
    assert answers[0]['result']['capabilities'] == {'tools': {}}
    assert answers['a']['result'] == {}
    assert answers[2]['error']['code'] == -32601
    assert answers[3]['result']['protocolVersion'] == M.PROTOCOLS[0]
    out = io.StringIO()
    M.serve(io.StringIO('not json\n[]\n\n'), out)
    assert [json.loads(x)['error']['code'] for x in out.getvalue().splitlines()] == [-32700, -32700]


def test_the_tools_only_read():
    tools = {t['name']: t for t in ask(dict(id=1, method='tools/list'))[1]['result']['tools']}
    assert set(tools) == {'search', 'experiment', 'read_source'}
    assert all(t['annotations']['readOnlyHint'] and not t['annotations']['destructiveHint'] for t in tools.values())
    assert all(k in tools['search']['inputSchema']['properties']['source']['description'] for k in I.KINDS)


@pytest.mark.parametrize('args, wrong', [
    ({}, 'query is required'), (dict(query='x', k=3), 'unknown argument k'),
    (dict(query=3), 'query must be of type string'), (dict(query='x', results=31), 'results must be from 1 to 30'),
    (dict(query='x', results=True), 'must be of type integer')])
def test_wrong_arguments_are_explained(args, wrong):
    error, text = call('search', **args)
    assert error and wrong in text


def test_search_gives_what_the_command_gives(index, capsys):
    error, text = call('search', query='boutons keep their responders')
    assert not error
    assert S.main(['boutons keep their responders']) == 0
    note, text = text.split('\n\n', 1)
    assert note == S.PAPERS_BY_WORDS, 'the index here has no model for the papers, and the answer says so'
    assert text == capsys.readouterr().out.rstrip('\n')
    assert text.startswith('1. E7_fall.md:5-5  [note, E7') and S.PAPERS_TITLE in text
    assert 'LATER: docs/decisions.md:5' in text


def test_filters(index):
    assert '[ruling' in call('search', query='bouton gains', source='ruling')[1].split('\n')[0], 'no note without papers'
    assert call('search', query='boutons', source='paper')[1].startswith(f'{S.PAPERS_BY_WORDS}\n\n{S.PAPERS_TITLE}')
    error, text = call('search', query='boutons', source='chat')
    assert error and "unknown source chat; one of note," in text


@pytest.mark.parametrize('args, wrong', [
    (dict(query=''), 'no words to search for'), (dict(query='the of and'), 'no words to search for'),
    (dict(query='boutons', since='last week'), 'since must be a date as YYYY-MM-DD'),
    (dict(query='boutons', until='2026/12/01'), 'until must be a date as YYYY-MM-DD'),
    (dict(query='boutons', since='2026-12-2'), 'since must be a date'),
    (dict(query='boutons', since='2026-12-20', until='2026-12-01'), 'is after until'),
    (dict(query='boutons', exp='E7,E999'), 'no passage names E999')])
def test_arguments_that_could_find_nothing_are_errors(index, args, wrong):
    error, text = call('search', **args)
    assert error and wrong in text


def test_experiments_are_read_in_any_form(index):
    want = call('search', query='boutons', exp='E7')
    assert not want[0] and 'E7_fall.md:5' in want[1]
    assert all(call('search', query='boutons', exp=x) == want for x in ('e7', '7', ' E7 , E7', 'E7 E7'))


def test_the_answer_says_when_only_papers_match(index):
    assert S.NONE_IN_QUEUE in call('search', query='deplete')[1]
    assert S.NONE_IN_QUEUE not in call('search', query='deplete', source='paper')[1], 'the queue was not asked'
    assert S.NONE_IN_QUEUE not in call('search', query='boutons')[1]


def test_read_source_gives_numbered_lines(index):
    call('search', query='boutons')
    error, text = call('read_source', file='E7_fall.md', start=3, end=5)
    assert not error
    assert text.split('\n') == ['E7_fall.md, lines 3-5 of 6', '3\t## Results', '4\t',
                                '5\tThe boutons keep 0.68 of their responders.']


def test_read_source_refuses_a_range_that_ends_before_it_starts(index):
    call('search', query='boutons')
    error, text = call('read_source', file='E7_fall.md', start=5, end=3)
    assert error and 'end (3) is before start (5)' in text


def test_read_source_reads_only_what_the_search_covers(index):
    call('search', query='boutons')
    (index / 'chat.md').write_text('not covered\n')
    for file in ('chat.md', '../shared/E7_fall.md', str(index / 'E7_fall.md'), '/etc/passwd'):
        error, text = call('read_source', file=file)
        assert error and 'does not cover' in text


def test_read_source_leaves_out_barred_connectomes_in_papers(index):
    call('search', query='boutons')
    text = call('read_source', file='data/papers/text/doe_2020.md')[1]
    assert 'Boutons deplete.' in text and S.PAPERS_TITLE in text
    assert 'FAFB' not in text and '[left out: names a connectome' in text


def test_a_long_file_is_cut_and_says_where_to_go_on(index):
    (index / 'E7_fall.md').write_text(NOTE + 'line\n' * 1000)
    call('search', query='boutons')
    text = call('read_source', file='E7_fall.md')[1]
    assert text.startswith(f'E7_fall.md, lines 1-{M.MAX_LINES} of 1006\n(cut: go on with start={M.MAX_LINES + 1})')
    assert len(text.split('\n')) == M.MAX_LINES + 2


def test_the_project_starts_this_server():
    config = json.loads((Path(__file__).resolve().parents[1] / '.mcp.json').read_text())['mcpServers']
    assert list(config) == [M.NAME]
    assert config[M.NAME]['args'] == ['-m', 'kcq.search_mcp']


PRIORITIES = """# Priorities

| ID | name | state | host | proposed | moved in | started | completed |
|---|---|---|---|---|---|---|---|
| E7 | the made-up fall | completed | hal | 12-01 | 12-02 | 12-03 10:00 | 12-04 11:00 (#1) |
| E8 | the held one | proposed | viki | 12-05 | | | |
"""
FULL_NOTE = NOTE + '\n## In brief\n\n- **The fall is real.**\n\n### A part\n\nMore.\n\n## Other\n\nNot this.\n'


def test_an_experiment_is_looked_up_by_its_id(index):
    (index / 'E7_fall.md').write_text(FULL_NOTE)
    (index / 'E9_next.md').write_text('# E9 — Next\n\n## Results\n\nAs E7 had it.\n')
    (index / 'experiment_priorities.md').write_text(PRIORITIES)
    error, text = call('experiment', id='e7')
    assert not error and text.startswith('E7 — A made-up fall over the pulse\n')
    assert all(call('experiment', id=x)[1] == text for x in ('E7', '7'))


@pytest.mark.parametrize('x', ['E7,E8', '', 'fall', 'E0'])
def test_an_id_that_is_not_one_is_refused(index, x):
    error, text = call('experiment', id=x)
    assert error and "give one experiment's ID" in text
    assert 'nothing in the queue names E999' in call('experiment', id='E999')[1]


def test_calls_are_logged_with_what_they_returned(index, log):
    call('search', query='boutons', source='note')
    call('read_source', file='E7_fall.md', start=3)
    call('search', query='xyzzy', source='note')
    call('search', query='boutons', since='soon')
    call('experiment', id='E7')
    rows = L.read()
    assert [r['tool'] for r in rows] == ['search', 'read_source', 'search', 'search', 'experiment']
    assert rows[0]['places'] == ['E7_fall.md:5'] and rows[0]['args'] == dict(query='boutons', source='note')
    assert 'places' not in rows[2] and 'since must be' in rows[3]['error']
    assert {(r['session'], r['via']) for r in rows} == {('a-session', 'mcp')}
    assert L.opened(rows) == {0: [1], 2: []}
    text = L.summary(rows)
    assert '1 of 2 searches with the MCP tool had a result opened' in text and 'nothing found: xyzzy  (source=note)' in text
    assert log.stat().st_mode & 0o777 == 0o600


def test_the_command_logs_too_and_sums_up(index, capsys):
    S.main(['boutons', '--source', 'note'])
    assert S.main(['--log']) == 0
    assert '1 searches from' in capsys.readouterr().out and L.read()[0]['via'] == 'command'


def test_the_log_can_be_off_and_never_stops_a_search(index, log, monkeypatch):
    monkeypatch.setenv('KC_SEARCH_LOG', '0')
    assert not call('search', query='boutons')[0] and not log.exists()
    monkeypatch.delenv('KC_SEARCH_LOG')
    monkeypatch.setattr(L, 'log_path', lambda: Path('/proc/nowhere/log'))
    assert not call('search', query='boutons')[0]
