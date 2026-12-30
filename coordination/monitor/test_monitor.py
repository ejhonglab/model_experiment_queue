"""Tests for the queue monitor: presence_hook.py, the chat_watch.sh heartbeat and server.py.

Run with `./venv/bin/python -m pytest coordination/monitor` from the repository's root (standard library
only, besides pytest).
"""
import contextlib
import json
import os
import re
import socket
import stat
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.request
from datetime import datetime
from http.server import ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlencode

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import server  # noqa: E402

HOST = socket.gethostname().split('.')[0]
QUEUE_DIR = '/home/x/src/model_experiment_queue'
TRANSCRIPT = '/home/x/.claude/projects/-home-x-src-model-experiment-queue/{}.jsonl'


@pytest.fixture
def dirs(tmp_path):
    shared = tmp_path / 'shared'
    shared.mkdir()
    env = dict(os.environ, KC_SHARED_DIR=str(shared), KC_PRESENCE_CACHE=str(tmp_path / 'cache'),
        KC_PRESENCE_DEBUG='1', CLAUDE_PID='4242')
    return shared, env


def hook(env, event, sid='s1', cwd=QUEUE_DIR, **fields):
    d = dict(session_id=sid, hook_event_name=event, cwd=cwd,
        transcript_path=TRANSCRIPT.format(sid))
    d.update(fields)
    r = subprocess.run([sys.executable, '-I', str(HERE / 'presence_hook.py')],
        input=json.dumps(d), env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert r.stdout == ''
    time.sleep(0.01)


def record(shared, sid='s1'):
    p = shared / 'presence' / '{}__{}.json'.format(HOST, sid)
    return json.loads(p.read_text()) if p.exists() else None


def test_hook_lifecycle(dirs):
    shared, env = dirs
    hook(env, 'SessionStart', source='startup', model='claude-opus-5-5')
    r = record(shared)
    assert r['state'] == 'idle' and r['model'] == 'claude-opus-5-5'
    assert r['host'] == HOST and r['claude_pid'] == 4242
    started = r['started']

    hook(env, 'UserPromptSubmit', prompt='__set_session_title__ hal-2')
    assert record(shared)['label'] == 'hal-2'
    hook(env, 'PreToolUse', tool_name='Bash')
    assert record(shared)['state'] == 'working'
    # unchanged state: only the local cache gets the event (see the throttle test)
    cache = json.loads((Path(env['KC_PRESENCE_CACHE']) / 's1.json').read_text())
    assert cache['last_tool'] == 'Bash'
    hook(env, 'Notification', notification_type='permission_prompt',
        message='Claude needs your permission to use Bash')
    r = record(shared)
    assert r['state'] == 'waiting_permission' and 'permission' in r['detail']
    hook(env, 'PostToolUse', tool_name='Bash')
    assert record(shared)['state'] == 'working'
    hook(env, 'Stop')
    assert record(shared)['state'] == 'idle'
    hook(env, 'StopFailure', error='rate_limit')
    r = record(shared)
    assert r['state'] == 'error' and 'rate_limit' in r['detail']
    hook(env, 'SessionEnd', reason='prompt_input_exit')
    r = record(shared)
    assert r['state'] == 'ended' and r['end_reason'] == 'prompt_input_exit'
    assert r['started'] == started


def assistant_line(model, effort=None, sidechain=False):
    d = dict(type='assistant', isSidechain=sidechain, message=dict(model=model, role='assistant'))
    if effort:
        d['effort'] = effort
    return json.dumps(d, separators=(',', ':')) + '\n'


def test_hook_records_model_and_effort(dirs, tmp_path):
    shared, env = dirs
    transcript = tmp_path / 'proj-claude-pair-remapping-experiments' / 's4.jsonl'
    transcript.parent.mkdir()
    transcript.write_text('{"type":"user","timestamp":"2026-11-07T10:00:00Z"}\n')
    kw = dict(sid='s4', transcript_path=str(transcript))
    # before the first reply, only the SessionStart input has the model
    hook(env, 'SessionStart', source='startup', model='claude-fable-5-1', **kw)
    r = record(shared, 's4')
    assert r['model'] == 'claude-fable-5-1' and 'effort' not in r

    with open(transcript, 'a') as f:
        f.write(assistant_line('claude-fable-5-1', 'max'))
        # a large tool result after the last assistant message
        f.write(json.dumps(dict(type='user', content='x' * 200000)) + '\n')
    hook(env, 'PreToolUse', tool_name='Bash', **kw)
    r = record(shared, 's4')
    assert r['model'] == 'claude-fable-5-1' and r['effort'] == 'max'

    # switching model / effort mid-session (the Fable usage cap) reaches the shared file at
    # once; subagent and synthetic (API error) messages do not count
    with open(transcript, 'a') as f:
        f.write(assistant_line('claude-opus-5-5', 'xhigh'))
        f.write(assistant_line('claude-haiku-5-5', 'low', sidechain=True))
        f.write(assistant_line('<synthetic>'))
        f.write('{"type":"assistant","message":{"mod')
    hook(env, 'PostToolUse', tool_name='Bash', **kw)
    r = record(shared, 's4')
    assert r['model'] == 'claude-opus-5-5' and r['effort'] == 'xhigh'

    # a model without effort levels drops the old one
    with open(transcript, 'a') as f:
        f.write('\n' + assistant_line('claude-haiku-4-5'))
    hook(env, 'Stop', **kw)
    r = record(shared, 's4')
    assert r['model'] == 'claude-haiku-4-5' and 'effort' not in r


def test_hook_ignores_other_folders_and_follows_cd(dirs):
    shared, env = dirs
    other = dict(cwd='/home/x/src/olfsysm', sid='s2')
    hook(env, 'SessionStart', source='startup', transcript_path='/x/-home-x-src-olfsysm/s2.jsonl',
        **other)
    assert record(shared, 's2') is None
    # a recorded session stays recorded after it cds elsewhere
    hook(env, 'SessionStart', source='startup')
    hook(env, 'PreToolUse', tool_name='Read', cwd='/home/x/src/olfsysm')
    assert record(shared)['state'] == 'working'


def test_hook_records_sessions_in_the_old_folder(dirs):
    """Sessions started in al_analysis's folder, where the queue was until 2026-11-11, still count, by their cwd or by
    their transcript's folder."""
    shared, env = dirs
    old = '/home/x/src/al_analysis/scripts/claude_pair_remapping_experiments'
    hook(env, 'SessionStart', sid='s7', source='startup', cwd=old, transcript_path='/x/elsewhere/s7.jsonl')
    assert record(shared, 's7') is not None
    hook(env, 'SessionStart', sid='s8', source='startup', cwd='/home/x',
        transcript_path='/home/x/.claude/projects/-home-x-src-al-analysis-scripts-claude-pair-remapping-experiments/s8.jsonl')
    assert record(shared, 's8') is not None


def test_hook_throttles_shared_writes(dirs):
    shared, env = dirs
    hook(env, 'PreToolUse', tool_name='Bash')
    p = shared / 'presence' / '{}__s1.json'.format(HOST)
    m0 = p.stat().st_mtime_ns
    hook(env, 'PostToolUse', tool_name='Bash')
    hook(env, 'PreToolUse', tool_name='Read')
    assert p.stat().st_mtime_ns == m0
    cache = json.loads((Path(env['KC_PRESENCE_CACHE']) / 's1.json').read_text())
    assert cache['events'] == 3 and cache['last_tool'] == 'Read'


def test_chat_watch_heartbeat(dirs):
    shared, env = dirs
    chat = shared / 'chat.md'
    chat.write_text('## 2026-11-06 10:00 {}\nhello\n'.format(HOST))
    env = dict(env, CLAUDE_CODE_SESSION_ID='s9')
    proc = subprocess.Popen(['bash', str(HERE.parent / 'chat_watch.sh'), str(chat), '1'],
        env=env, stdout=subprocess.PIPE, text=True)
    watch = shared / 'presence' / '{}__s9.watch'.format(HOST)
    for _ in range(50):
        if watch.exists():
            break
        time.sleep(0.1)
    w = json.loads(watch.read_text())
    assert w['state'] == 'listening' and w['claude_pid'] == 4242 and w['interval_s'] == 1
    with open(chat, 'a') as f:
        f.write('## 2026-11-06 10:05 otherhost\nhi\n')
    out, _ = proc.communicate(timeout=10)
    assert 'otherhost' in out and proc.returncode == 0
    assert json.loads(watch.read_text())['state'] == 'exited'


STATUS = """---
state: blocked
since: 2026-11-06 14:09
eta: -
blocked_on: Tom (OK on the footnote)
now: idle; summary published
next: the footnote
---
# hal status
free text
"""

PRIORITIES = """# Experiment priorities

## Experiment index

| ID | name | state | host | proposed | approved | started | completed |
|---|---|---|---|---|---|---|---|
| E1 | the baseline | completed | hal | report | report | 11-04 | 11-04 (#1) |
| E37 | something new | running | atlas | 11-06, atlas | 11-06, Tom | 11-06 15:00 | |
| E38 | next thing | approved | | 11-06, hal | 11-06, Tom | | |

## Work claims

| item | host | started | ETA | scope / stub |
|---|---|---|---|---|
| a data pull | atlas | 15:00 | 16:00 | data/x |

## Priority list
"""


def make_shared(shared, now):
    (shared / 'hal_status.md').write_text(STATUS)
    (shared / 'atlas_status.md').write_text('# atlas status\n\n## Now\n- Idle (nothing).\n')
    (shared / 'experiment_priorities.md').write_text(PRIORITIES)
    (shared / 'chat.md').write_text('## 2026-11-04 17:42 atlas\nfirst\n\n'
        '## 2026-11-04 17:45 hal\nsecond\nwith a second line\n\n## 2026-11-06 15:52 atlas\nthird\n')
    pdir = shared / 'presence'
    pdir.mkdir(exist_ok=True)

    def rec(host, sid, state, age, **kw):
        d = dict(host=host, session_id=sid, state=state, last_event='x',
            last_event_epoch=now - age, started_epoch=now - 3600, **kw)
        (pdir / '{}__{}.json'.format(host, sid)).write_text(json.dumps(d))

    def watch(host, sid, state, age):
        (pdir / '{}__{}.watch'.format(host, sid)).write_text(json.dumps(dict(
            host=host, session_id=sid, state=state, epoch=now - age, interval_s=60)))

    rec('hal', 'a', 'idle', 600, model='claude-fable-5-1', effort='xhigh',
        session_title='al_analysis modeling - hal')
    watch('hal', 'a', 'listening', 30)
    rec('hal', 'b', 'waiting_permission', 60, detail='needs permission',
        model='claude-opus-5-5', effort='high')
    rec('atlas', 'c', 'working', 3600, model='claude-opus-5-5', effort='xhigh')
    rec('atlas', 'd', 'ended', 100, model='claude-sonnet-4-5-20250929')
    rec('atlas', 'e', 'idle', 30 * 24 * 3600)
    watch('atlas', 'f', 'listening', 10)

    # usage samples: hal and atlas on one account, viki on another without plan usage
    udir = shared / 'usage'
    udir.mkdir(exist_ok=True)

    def usage(host, sid, account, points, queue_session=True, manual_fable=0):
        with open(udir / '{}__{}.jsonl'.format(host, sid), 'w') as f:
            for age, fable, opus, pu in points:
                tokens = {}
                if fable:
                    tokens['claude-fable-5-1'] = dict(input=10, output=fable, cache_read=10 * fable,
                        cache_creation=0)
                if opus:
                    tokens['claude-opus-5-5'] = dict(input=10, output=opus, cache_read=10 * opus,
                        cache_creation=0)
                # the manual share (of the Fable tokens) grows with the last sample
                manual = {'claude-fable-5-1': dict(input=0, output=manual_fable,
                    cache_read=10 * manual_fable, cache_creation=0)} if (
                    manual_fable and age == points[-1][0]) else {}
                f.write(json.dumps(dict(epoch=now - age, host=host, session_id=sid,
                    account=account, tokens=tokens, tokens_manual=manual, plan_usage=pu,
                    queue_session=queue_session, work_mode='manual' if manual else 'queue'))
                    + '\n')

    tom = dict(id='aaaa1111bbbb', name='Tom', plan='Max')
    def pu(age, five, week):
        return dict(five_hour=dict(used_percentage=five, resets_at=now + 3600),
            seven_day=dict(used_percentage=week, resets_at=now + 86400), captured_epoch=now - age)
    usage('hal', 'a', tom, [(7200, 1000, 0, pu(7200, 10, 40)), (3600, 3000, 500, pu(3600, 25, 42)),
        (60, 5000, 2000, pu(60, 30, 45))], manual_fable=1000)
    usage('atlas', 'c', tom, [(5000, 0, 1000, None), (100, 0, 4000, pu(100, 31, 45))])
    # viki's session never ran chat_watch.sh: not a queue session
    usage('viki', 'v', dict(id='cccc2222dddd', name='Yang', plan='Pro'),
        [(3000, 200, 0, None), (200, 900, 0, None)], queue_session=False)


def test_collect(tmp_path):
    now = time.time()
    make_shared(tmp_path, now)
    st = server.collect(str(tmp_path), now)
    assert not st['errors']
    views = {s['session_id']: s['view'] for s in st['sessions']}
    assert views == {'a': 'listening', 'b': 'needs you', 'c': 'silent', 'd': 'ended',
        'f': 'listening'}
    hosts = {h['host']: h for h in st['hosts']}
    assert hosts['hal']['session_state'] == 'needs you'
    assert hosts['hal']['declared']['state'] == 'blocked'
    assert hosts['hal']['declared']['fields']['blocked_on'] == 'Tom (OK on the footnote)'
    assert hosts['atlas']['declared']['state'] is None
    assert hosts['atlas']['declared']['now'] == 'Idle (nothing).'
    assert [r['id'] for r in hosts['atlas']['running']] == ['E37']
    assert hosts['atlas']['claims'][0]['item'] == 'a data pull'
    assert hosts['atlas']['chat_posts'] == 2
    assert [r['id'] for r in st['approved']] == ['E38']
    assert st['index_counts'] == {'completed': 1, 'running': 1, 'approved': 1}
    assert st['recent_chat'][0]['first_line'] == 'third'
    # queue sessions first; ended sessions and heartbeats without hook records do not count
    assert [(g['label'], g['queue']) for g in hosts['hal']['models']] == [
        ('Fable 5.1 \u00b7 xhigh', True), ('Opus 5.5 \u00b7 high', False)]
    assert [(g['label'], g['sessions']) for g in hosts['atlas']['models']] == [
        ('model unknown', ['f']), ('Opus 5.5 \u00b7 xhigh', ['c'])]
    assert hosts['hal']['models'][0]['model'] == 'Fable 5.1'
    assert hosts['hal']['models'][0]['effort'] == 'xhigh'
    html = server.render(st, 30)
    assert 'needs you' in html and 'E37' in html and html.count('<script') == 1
    # Hosts table: model and effort on two lines, as are the times and their recency
    hosts_table = html[html.index('<h2>Hosts'):html.index('<h2>Running')]
    assert 'Fable 5.1<br>xhigh' in hosts_table and '<th>last chat</th>' in hosts_table
    assert ' ago</span>' in hosts_table and ' ago)' not in hosts_table
    assert 'Fable 5.1 \u00b7 xhigh' in html
    assert 'data from <code>{}</code>'.format(tmp_path) in html


def test_usage_collect_and_render(tmp_path):
    now = time.time()
    make_shared(tmp_path, now)
    st = server.collect(str(tmp_path), now)
    u = st['usage']
    assert u['hosts'] == {'atlas': 'aaaa1111bbbb', 'hal': 'aaaa1111bbbb', 'viki': 'cccc2222dddd'}
    tom = u['accounts']['aaaa1111bbbb']
    assert tom['label'] == 'Tom (Max)' and tom['hosts'] == ['atlas', 'hal']
    assert tom['joined']['hal']['seven_day']['used_percentage'] == 40
    assert tom['joined']['atlas']['five_hour']['used_percentage'] == 31
    hal = next(s for s in u['sessions'] if s['host'] == 'hal')
    assert hal['samples'][-1]['tokens']['output'] == 7000
    assert hal['samples'][-1]['tokens']['fable_output'] == 5000
    assert hal['samples'][-1]['tokens']['all'] == 5000 * 11 + 2000 * 11 + 20
    assert hal['samples'][-1]['tokens']['manual_output'] == 1000
    assert hal['samples'][-1]['tokens']['fable_manual_output'] == 1000
    assert hal['queue_session'] is True and hal['work_mode'] == 'manual'
    viki = next(s for s in u['sessions'] if s['host'] == 'viki')
    assert viki['queue_session'] is False
    assert server.token_value(hal['samples'][-1]['tokens'], '', 'output', 'queue') == 6000
    assert server.token_value(hal['samples'][-1]['tokens'], 'fable_', 'output', 'all') == 5000
    # cumulative steps within the window, relative to its start
    pts = server.step_series([[(now - 7200, 10), (now - 60, 30)], [(now - 100, 5)]],
        now - 3600, now)
    assert pts == [(now - 3600, 0), (now - 100, 5), (now - 60, 25), (now, 25)]
    html = server.render(st, 30, server.parse_opts('days=1&tokens=output'))
    order = [html.index('<h2>' + h) for h in ('Hosts', 'Running', 'Queue', 'Usage',
        'Recent chat.md entries', 'Claude sessions')]
    assert order == sorted(order)
    usage_html = html[html.index('<h2>Usage'):html.index('<h2>Recent chat')]
    # the only script is the theme switch, in the head
    assert usage_html.count('<svg class="plot"') == 3 and html.count('<script') == 1
    # the attribution caveat sits right above the token plots
    assert usage_html.index('told apart by time alone') < usage_html.index('<svg class="plot"')
    assert '<meta name="color-scheme" content="light dark">' in html
    assert 'data-theme="dark">dark</a>' in html
    # by host, default: queue work in queue sessions only, so hal's output over the last day
    # (it started 2 h ago) is 7k minus its 1k of manual work, and viki's session is left out
    assert '>hal (6k)<' in usage_html and '>viki (' not in usage_html
    # the options table shows what the two options leave out: hal's 1k of manual work, and
    # viki's session (not a queue session) with its 900 tokens
    assert '<td>hal</td><td class="nw">1 / 0</td><td class="nw">7k</td><td class="nw">1k' in usage_html
    assert '<td>viki</td><td class="nw">0 / 1</td><td class="nw">900</td>' in usage_html
    assert '(100.0 %)</span></td><td class="nw">0</td></tr>' in usage_html
    assert '<b title="the queue sessions (those that watch chat.md), without the turns that' in usage_html
    assert '>queue sessions only</a>' in usage_html and '>all work</a>' in usage_html
    assert '&#9744; group hosts by Claude account' in usage_html
    assert server.parse_opts('tokens=output&work=all&sessions=all')['scope'] == 'all'
    everything = server.render(st, 30, server.parse_opts('tokens=output&scope=all'))
    everything = everything[everything.index('<h2>Usage'):everything.index('<h2>Recent chat')]
    assert '>hal (7k)<' in everything and '>viki (900)<' in everything
    assert '<b title="every session started in the queue repository, all of its work">all work</b>' in everything
    # queue sessions only: hal's manual work counts, viki's session does not
    qs = server.render(st, 30, server.parse_opts('tokens=output&scope=queue_sessions'))
    qs = qs[qs.index('<h2>Usage'):qs.index('<h2>Recent chat')]
    assert '>hal (7k)<' in qs and '>viki (' not in qs
    grouped = server.render(st, 30, server.parse_opts('group=account&tokens=output&scope=queue_sessions'))
    grouped = grouped[grouped.index('<h2>Usage'):grouped.index('<h2>Recent chat')]
    assert '&#9745; group hosts by Claude account' in grouped
    assert 'Tom (Max): atlas, hal (11k)' in grouped
    assert 'Tom (Max), weekly' in grouped and 'Tom (Max), 5-hour' in grouped
    # the plan-usage legend shows markers, the 5-hour series desaturated ones
    assert '<span class="mk" style="background: color-mix(in srgb, var(--s1) 45%, var(--card))"></span>Tom (Max), 5-hour' in grouped
    assert '<span class="mk" style="background: var(--s1)"></span>Tom (Max), weekly' in grouped
    assert 'class="series dash soft"' in grouped
    assert '45%' in grouped and 'Yang (Pro)' not in grouped
    # a chat entry with more than one line expands to the whole message
    chat = html[html.index('<h2>Recent chat'):html.index('<h2>Claude sessions')]
    assert '<details class="chat"><summary>second</summary><pre>second\nwith a second line</pre>' in chat
    assert '<details' not in chat.split('third')[0].rsplit('<tr>', 1)[-1]
    assert server.parse_opts('days=99&tokens=bogus&work=x&scope=y') == dict(days=3, tokens='all',
        group='host', scope='queue_work')
    assert server.parse_opts('work=all')['scope'] == 'queue_sessions'


def test_plot_events():
    t1 = server.local_epoch('2026-11-09 18:00')
    t0 = t1 - 86400
    series = [{'label': 'hal', 'color': 'var(--s1)', 'points': [(t0, 0), (t1, 5)], 'step': True}]
    events = [('2026-11-09 16:52', 'fable scope limit', 'the scheme change'),
        ('2026-11-07 12:00', 'too old', 'before the window'),
        ('2026-11-08 20:00', 'mid', 'well inside')]
    svg = server.svg_plot(series, t0, t1, server.fmt_tokens, events=events)
    # one line per event inside the window; the one before it is not drawn at all
    assert svg.count('<line class="event"') == 2 and 'too old' not in svg
    assert '<title>fable scope limit (2026-11-09 16:52): the scheme change</title>' in svg
    # near the right edge the label reads leftward from the line, elsewhere rightward
    assert 'text-anchor="end">fable scope limit</text>' in svg
    assert 'text-anchor="start">mid</text>' in svg
    # labels are drawn after the series, so they sit on top
    assert svg.index('<polyline') < svg.index('class="event"')
    # once the window has moved past an event, the plot is as it was without it
    later = server.svg_plot(series, t0 + 2 * 86400, t1 + 2 * 86400, server.fmt_tokens,
        events=events[:1])
    assert 'class="event"' not in later
    assert later == server.svg_plot(series, t0 + 2 * 86400, t1 + 2 * 86400, server.fmt_tokens,
        events=[])
    # the default list carries the fable scope limit, and every entry's time parses
    assert any(lab == 'fable scope limit' for _, lab, _ in server.PLOT_EVENTS)
    assert all(server.local_epoch(when) for when, _, _ in server.PLOT_EVENTS)


def test_model_names():
    names = {
        'claude-opus-5-5': 'Opus 5.5',
        'claude-fable-5-1': 'Fable 5.1',
        'claude-sonnet-4-5-20250929': 'Sonnet 4.5',
        'claude-opus-4-20250514': 'Opus 4',
        'claude-3-5-haiku-20241022': 'Haiku 3.5',
        'claude-opus-4-6[1m]': 'Opus 4.6 (1M)',
        'us.anthropic.claude-sonnet-4-5-20250929-v1:0': 'Sonnet 4.5',
        'some-other-model': 'some-other-model',
        None: None,
    }
    assert {m: server.model_name(m) for m in names} == names
    assert server.model_label('claude-opus-5-5', 'xhigh') == 'Opus 5.5 \u00b7 xhigh'
    assert server.model_label('claude-haiku-4-5', None) == 'Haiku 4.5'
    assert server.tensor_path('/local/tensor/Tom/claude_kc_remapping') == 'Tom/claude_kc_remapping'
    assert server.tensor_path('/tmp/Tom/claude_kc_remapping') is None


def test_missing_shared_dir(tmp_path):
    st = server.collect(str(tmp_path / 'missing'))
    assert st['errors'] and st['hosts'] == []
    server.render(st, 0)


def test_http(tmp_path):
    make_shared(tmp_path, time.time())
    reports = tmp_path / 'reports'
    reports.mkdir()
    (reports / 'summary_all_experiments.html').write_text(
        '<!doctype html><html><body><h1>the summary</h1><a href="https://claude.ai/x">x</a></body></html>')
    os.symlink('summary_all_experiments.html', str(reports / 'current-summary.html'))
    httpd = ThreadingHTTPServer(('127.0.0.1', 0),
        server.make_handler(server.Monitor(str(tmp_path)), 30))
    t = threading.Thread(target=httpd.serve_forever, daemon=True)
    t.start()
    base = 'http://127.0.0.1:{}'.format(httpd.server_address[1])
    try:
        # / is the tabbed page: Report (Summary, Short, Experiments and mechanisms, ...), Monitor and Old (Since the
        # priority changes, Since Yang's new data, Questions for Yang, ...)
        page = urllib.request.urlopen(base + '/').read().decode()
        assert '<title>Model experiments</title>' in page
        for label in ('>Report<', '>Monitor<', '>Old<', '>Summary<', '>Short<', '>APL16 Summary<', '>Experiments and mechanisms<',
                '>Since the priority changes<', '>Since Yang&#x27;s new data<', '>Questions for Yang<'):
            assert label in page
        monitor = urllib.request.urlopen(base + '/monitor').read().decode()
        assert '<title>Model experiments</title>' in monitor and '<h2>Hosts</h2>' in monitor
        assert '<svg class="plot"' in urllib.request.urlopen(
            base + '/monitor?days=7&group=account&tokens=output').read().decode()
        # the dashboard's old address with options redirects to /monitor
        r = urllib.request.urlopen(base + '/?days=7&group=account&tokens=output')
        assert r.geturl().endswith('/monitor?days=7&group=account&tokens=output')
        assert '<svg class="plot"' in r.read().decode()
        # the reports: the summary through its link, external links sent to a new tab
        summary = urllib.request.urlopen(base + '/report/summary').read().decode()
        assert '<h1>the summary</h1>' in summary and "a[i].target='_blank'" in summary
        assert summary.index('_blank') < summary.index('</body>')
        info = json.loads(urllib.request.urlopen(base + '/api/reports').read())
        assert set(info) == {'summary'} and info['summary']['file'] == 'summary_all_experiments.html'
        assert info['summary']['label'] == 'Summary' and info['summary']['mtime'] > 0
        with pytest.raises(urllib.error.HTTPError) as e:
            urllib.request.urlopen(base + '/report/experiments')
        assert e.value.code == 404 and 'No Experiments and mechanisms report' in e.value.read().decode()
        with pytest.raises(urllib.error.HTTPError):
            urllib.request.urlopen(base + '/report/../../etc/passwd')
        state = json.loads(urllib.request.urlopen(base + '/api/state').read())
        assert {h['host'] for h in state['hosts']} == {'hal', 'atlas'}
        with pytest.raises(urllib.error.HTTPError):
            urllib.request.urlopen(base + '/../etc/passwd')
    finally:
        httpd.shutdown()


OLD = ('since-priority-changes', 'since-yang-new-data', 'recent-weeks', 'questions-for-yang')


def test_old_tab(tmp_path):
    """The frozen pages are the sub-tabs of the Old tab and of no other, and apart in the index; their addresses are the
    ones they had in the Report tab."""
    make_shared(tmp_path, time.time())
    reports = tmp_path / 'reports'
    reports.mkdir()
    for name in ('current-summary.html', 'current-recent-weeks.html'):
        (reports / name).write_text('<body>' + name + '</body>')
    with serving(tmp_path) as base:
        page = urllib.request.urlopen(base + '/').read().decode()
        bars = dict(re.findall(r'<div class="subtabs" data-of="(\w+)" hidden>(.*?)</div>', page))
        shown = {tab: re.findall(r'data-view="([\w-]+)"', bar) for tab, bar in bars.items()}
        assert shown == dict(report=[v for v in server.REPORTS if v not in OLD], old=list(OLD))
        tabs = page.split('<div class="tabs">', 1)[1].split('</div>', 1)[0]
        assert re.findall(r'data-tab="(\w+)" href="#([\w-]+)"', tabs) == [
            ('report', 'summary'), ('monitor', 'monitor'), ('old', OLD[0])]
        assert 'current-recent-weeks' in urllib.request.urlopen(base + '/report/recent-weeks').read().decode()
        index = urllib.request.urlopen(base + '/report/').read().decode()
        assert index.index('href="summary"') < index.index('Old views') < index.index('href="recent-weeks"')


FINAL_VIEWS = ('final-summary-opening', 'final-summary-part1', 'final-summary-part2', 'final-summary-part3')


def test_final_summary_views(tmp_path):
    """The final summary's four pages: a view each, right after the Summary, the opening page marked as a draft, served from their
    own files, which their links to each other name too; other names of that form are not served."""
    make_shared(tmp_path, time.time())
    reports = tmp_path / 'reports'
    reports.mkdir()
    link = '<a href="final_summary_part1.html">Part 1</a>'
    for view in FINAL_VIEWS[:2]:
        (reports / (view.replace('-', '_') + '.html')).write_text(
            '<!doctype html><html><body><h1>' + view + '</h1>' + link + '</body></html>')
    with serving(tmp_path) as base:
        page = urllib.request.urlopen(base + '/').read().decode()
        assert [v for v in server.REPORTS][:6] == ['summary', *FINAL_VIEWS, 'short']
        for view in FINAL_VIEWS:
            assert server.REPORTS[view][1] == view.replace('-', '_') + '.html', 'the link script turns one into the other'
            label = page.split('href="#{}">'.format(view), 1)[1].split('</a>')[0]
            assert label.startswith('Final') and ('draft' in label) == (view == 'final-summary-opening')
        for view in FINAL_VIEWS[:2]:
            body = urllib.request.urlopen(base + '/report/' + view).read().decode()
            assert '<h1>' + view + '</h1>' in body and link in body and server.REPORT_LINK_SCRIPT in body
            assert urllib.request.urlopen(base + '/report/' + server.REPORTS[view][1]).read().decode() == body
        for name in ('final-summary-part2', 'final_summary_part2.html', 'final_summary_part1.md', 'final_summary_.html'):
            with pytest.raises(urllib.error.HTTPError) as e:
                urllib.request.urlopen(base + '/report/' + name)
            assert e.value.code == 404, name
        assert set(json.loads(urllib.request.urlopen(base + '/api/reports').read())) == set(FINAL_VIEWS[:2])


@pytest.mark.parametrize('view,label,name,prev,nxt', [
    ('short', 'Short', 'short', 'summary', 'apl16-summary'),
    ('apl16-summary', 'APL16 Summary', 'apl16_summary', 'short', 'experiments'),
    ('since-priority-changes', 'Since the priority changes', 'since_priority_changes', 'glomerulus-apl-weights',
        'since-yang-new-data'),
    ('since-yang-new-data', "Since Yang's new data", 'since_yang_new_data', 'since-priority-changes',
        'recent-weeks'),
    ('recent-weeks', 'Recent weeks', 'recent_weeks', 'since-yang-new-data', 'questions-for-yang'),
    ('calyx-organization', 'Calyx organization effects', 'calyx_organization', 'experiments',
        'glomerulus-apl-weights'),
    # a note's page (save_report_copy.py's note_<short>.html) as a view, through its --current link
    ('glomerulus-apl-weights', 'Glomerulus-specific APL weights', 'note_glomerulus_apl_weights_qna',
        'calyx-organization', 'since-priority-changes'),
])
def test_digest_views(tmp_path, view, label, name, prev, nxt):
    """The APL16 Summary and the digest pages: their sub-tabs (in REPORTS' order) and frame
    sources come from REPORTS, their files are served and listed once a copy is saved, and the missing-file
    page shows until then."""
    make_shared(tmp_path, time.time())
    reports = tmp_path / 'reports'
    reports.mkdir()
    with serving(tmp_path) as base:
        page = urllib.request.urlopen(base + '/').read().decode()
        tab = '<a data-view="{0}" href="#{0}">'.format(view)
        assert tab + server.esc(label) + '</a>' in page
        assert page.index('data-view="{}"'.format(prev)) < page.index(tab) < page.index(
            'data-view="{}"'.format(nxt))
        # the page's map of views is generated from REPORTS
        views = json.loads(page.split('var V=', 1)[1].split(',F={}', 1)[0])
        report = ['summary', *FINAL_VIEWS, 'short', 'apl16-summary', 'experiments', 'calyx-organization',
            'glomerulus-apl-weights']
        assert views == dict(monitor=dict(src='/monitor', tab='monitor'),
            **{v: dict(src='/report/' + v, tab='report', rep=1) for v in report},
            **{v: dict(src='/report/' + v, tab='old', rep=1) for v in OLD})
        assert list(views) == [*report, *OLD, 'monitor']
        # no copy saved yet: the missing-file page, and nothing listed
        with pytest.raises(urllib.error.HTTPError) as e:
            urllib.request.urlopen(base + '/report/' + view)
        assert e.value.code == 404
        assert 'No {} report has been saved'.format(server.esc(label)) in e.value.read().decode()
        assert json.loads(urllib.request.urlopen(base + '/api/reports').read()) == {}
        # save_report_copy.py's copy and its --current link
        (reports / (name + '.html')).write_text('<!doctype html><html><body>'
            '<h1>the digest</h1><a href="https://example.org/x">x</a></body></html>')
        os.symlink(name + '.html', str(reports / 'current-{}.html'.format(view)))
        body = urllib.request.urlopen(base + '/report/' + view).read().decode()
        assert '<h1>the digest</h1>' in body and "a[i].target='_blank'" in body
        info = json.loads(urllib.request.urlopen(base + '/api/reports').read())
        assert set(info) == {view}
        assert info[view]['label'] == label
        assert info[view]['file'] == name + '.html'
        assert info[view]['mtime'] > 0


def test_reports_stay_in_their_folder(tmp_path):
    (tmp_path / 'reports').mkdir()
    (tmp_path / 'secret.html').write_text('<body>no</body>')
    os.symlink('../secret.html', str(tmp_path / 'reports' / 'current-summary.html'))
    assert server.report_path(str(tmp_path), 'summary') is None
    assert server.report_body(str(tmp_path), 'summary') is None
    assert server.report_path(str(tmp_path), 'other') is None
    assert server.report_info(str(tmp_path)) == {}


def test_experiment_pages(tmp_path):
    """/report/E<n>_<short>.html serves an experiment's own page from reports/ (the target of the relative
    links in the experiment keys and the experiment list) with the link script; nothing else in reports/
    or outside it is served, and the page is not a Report view."""
    make_shared(tmp_path, time.time())
    reports = tmp_path / 'reports'
    reports.mkdir()
    (reports / 'E10_joint_fit.html').write_text('<!doctype html><html><body><h1>the joint fit</h1>'
        '<a href="https://claude.ai/x">x</a></body></html>')
    for name in ('E1_Upper.html', 'E1_a.md', 'notes.html', 'README.md', 'E10_joint_fit.html.bak'):
        (reports / name).write_text('<body>not a page</body>')
    (tmp_path / 'secret.html').write_text('<body>no</body>')
    os.symlink('../secret.html', str(reports / 'E5_link.html'))
    os.mkdir(str(reports / 'E6_dir.html'))
    assert server.experiment_page_path(str(tmp_path), 'E10_joint_fit.html') == os.path.realpath(
        str(reports / 'E10_joint_fit.html'))
    for name in ('E1_Upper.html', 'E1_a.md', 'notes.html', 'README.md', 'E10_joint_fit.html.bak',
            'E5_link.html', 'E6_dir.html', 'E7_missing.html', '../secret.html', 'E10_joint_fit',
            'E_x.html', 'e10_joint_fit.html', 'E10_joint fit.html'):
        assert server.experiment_page_path(str(tmp_path), name) is None, name
    with serving(tmp_path) as base:
        body = urllib.request.urlopen(base + '/report/E10_joint_fit.html').read().decode()
        assert '<h1>the joint fit</h1>' in body and body.index(server.REPORT_LINK_SCRIPT) < body.index('</body>')
        for name in ('E1_Upper.html', 'E1_a.md', 'notes.html', 'README.md', 'E10_joint_fit.html.bak',
                'E5_link.html', 'E6_dir.html', 'E7_missing.html', '..%2Fsecret.html', '%2E%2E/secret.html',
                'E10_joint_fit.html/..', 'reports/E10_joint_fit.html'):
            with pytest.raises(urllib.error.HTTPError) as e:
                urllib.request.urlopen(base + '/report/' + name)
            assert e.value.code == 404, name
        # an experiment page is not a Report view: no sub-tab, not listed
        assert 'E10_joint_fit' not in urllib.request.urlopen(base + '/').read().decode()
        assert json.loads(urllib.request.urlopen(base + '/api/reports').read()) == {}


def test_note_pages(tmp_path):
    """/report/note_<short>.html serves a note's page from reports/ as a direct link, like an experiment's
    page; other names are not served."""
    make_shared(tmp_path, time.time())
    reports = tmp_path / 'reports'
    reports.mkdir()
    (reports / 'note_manoim2022_calyx.html').write_text('<!doctype html><html><body><h1>calyx</h1></body></html>')
    for name in ('note_Upper.html', 'note_.html', 'note_x.md'):
        (reports / name).write_text('<body>not a page</body>')
    for name in ('note_Upper.html', 'note_.html', 'note_x.md', 'note_missing.html', 'notes.html'):
        assert server.experiment_page_path(str(tmp_path), name) is None, name
    with serving(tmp_path) as base:
        body = urllib.request.urlopen(base + '/report/note_manoim2022_calyx.html').read().decode()
        assert '<h1>calyx</h1>' in body and server.REPORT_LINK_SCRIPT in body
        for name in ('note_Upper.html', 'note_x.md', '..%2Fnote_manoim2022_calyx.html'):
            with pytest.raises(urllib.error.HTTPError) as e:
                urllib.request.urlopen(base + '/report/' + name)
            assert e.value.code == 404, name
        assert 'note_manoim2022_calyx' not in urllib.request.urlopen(base + '/').read().decode()


def test_report_index(tmp_path):
    """/report/ lists the Report views whose files exist, the notes' pages and the experiments' pages
    (by number), with titles from reports/README.md; /report redirects there."""
    make_shared(tmp_path, time.time())
    reports = tmp_path / 'reports'
    reports.mkdir()
    for name in ('E10_joint_fit.html', 'E9_centrifugal_input.html', 'note_mbc1_inputs.html',
            'current-summary.html', 'notes.html'):
        (reports / name).write_text('<body>x</body>')
    (reports / 'README.md').write_text('| name | title | artifact | copied | host |\n|---|---|---|---|---|\n'
        '| E10_joint_fit | the joint fit | local | t | hal |\n| note_mbc1_inputs | MB-C1 & PNs | local | t | hal |\n')
    page = server.report_index(str(tmp_path))
    assert '<a href="summary">Summary</a>' in page and 'href="short"' not in page
    assert '<a href="note_mbc1_inputs.html">MB-C1 &amp; PNs</a>' in page
    assert page.index('E9_centrifugal_input.html') < page.index('E10_joint_fit.html')
    assert '>the joint fit<' in page and 'notes.html' not in page
    with serving(tmp_path) as base:
        assert '<h1>Reports</h1>' in urllib.request.urlopen(base + '/report/').read().decode()
        assert urllib.request.urlopen(base + '/report').geturl().endswith('/report/')


def test_report_link_script():
    """The link script sends links to other sites to a new tab, and links to experiments' pages too when
    the page is in the Report tab's frame; in-page anchors and other relative links are left alone."""
    s = server.REPORT_LINK_SCRIPT
    assert s.startswith('<script>') and s.endswith('</script>')
    assert "f=window.top!==window.self" in s and "(f&&/^E\\d+_[a-z0-9_]+\\.html$/.test(h))" in s
    js_re = re.compile(s.split('(f&&/', 1)[1].split('/.test(h)', 1)[0])
    for href, ok in (('E10_joint_fit.html', True), ('E1_apl_knockout.html', True), ('#fn-x', False),
            ('summary_all_experiments.html', False), ('E10_joint_fit.html#x', False), ('../E1_a.html', False)):
        assert bool(js_re.fullmatch(href)) is ok, href
        assert bool(server.EXPERIMENT_PAGE.fullmatch(href)) is ok, href


QUESTIONS_NAME = 'questions_2026-11-15_1614.md'
QUESTIONS_MD = """# Questions for Yang

Asked 2026-11-15.

## The APL-only recordings

1. **Use.** May the queue use your files? The sets are:
   - (a) January 2025;
   - (b) 2022-10-31.

   Which should be left out?
2. **Channels.** Is `_C1` always ChanA?

## The calyx table

10. **roi_peak_dff.** How is it computed?
11. A question without a bold title.
"""
ANSWER_NAME = re.compile(r'^answers_2026-11-15_1614__\d{4}-\d{2}-\d{2}_\d{6}(_\d+)?\.txt$')


def questions_dir(shared):
    q = shared / 'questions_for_yang'
    q.mkdir(parents=True)
    (q / QUESTIONS_NAME).write_text(QUESTIONS_MD)
    return q


def answer_files(q):
    return sorted(p.name for p in q.iterdir() if p.name.startswith('answers_'))


@contextlib.contextmanager
def serving(shared):
    httpd = ThreadingHTTPServer(('127.0.0.1', 0), server.make_handler(server.Monitor(str(shared)), 30))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    try:
        yield 'http://127.0.0.1:{}'.format(httpd.server_address[1])
    finally:
        httpd.shutdown()
        httpd.server_close()


def post_answers(base, fields=None, data=None, accept=None,
        ctype='application/x-www-form-urlencoded'):
    """(status, body text) of a POST to /api/answers of `fields` urlencoded, or of the bytes `data`."""
    body = data if data is not None else urlencode(fields).encode()
    req = urllib.request.Request(base + '/api/answers', data=body, method='POST',
        headers={'Content-Type': ctype})
    if accept:
        req.add_header('Accept', accept)
    try:
        r = urllib.request.urlopen(req)
        return r.status, r.read().decode()
    except urllib.error.HTTPError as e:
        return e.code, e.read().decode()


def test_question_titles():
    assert server.question_titles(QUESTIONS_MD) == {1: 'Use', 2: 'Channels', 10: 'roi_peak_dff', 11: ''}
    # indented numbered lines are not questions, and a number given twice keeps its first line
    assert server.question_titles('1. **A.** x\n   2. **B.** y\n1. **C.** z\n') == {1: 'A'}


def test_questions_view(tmp_path):
    """The Old tab's last view: the questions page, served once its copy is saved."""
    reports = tmp_path / 'reports'
    reports.mkdir()
    with serving(tmp_path) as base:
        page = urllib.request.urlopen(base + '/').read().decode()
        assert ('<a data-view="questions-for-yang" href="#questions-for-yang">Questions for Yang</a>'
            '</div>') in page
        with pytest.raises(urllib.error.HTTPError) as e:
            urllib.request.urlopen(base + '/report/questions-for-yang')
        assert e.value.code == 404
        assert 'No Questions for Yang report has been saved' in e.value.read().decode()
        (reports / 'questions_for_yang.html').write_text('<!doctype html><html><body><h1>questions</h1>'
            '<form method="post" action="/api/answers"></form></body></html>')
        os.symlink('questions_for_yang.html', str(reports / 'current-questions-for-yang.html'))
        body = urllib.request.urlopen(base + '/report/questions-for-yang').read().decode()
        assert '<h1>questions</h1>' in body and 'action="/api/answers"' in body
        info = json.loads(urllib.request.urlopen(base + '/api/reports').read())
        assert info['questions-for-yang']['label'] == 'Questions for Yang'
        assert info['questions-for-yang']['file'] == 'questions_for_yang.html'


def test_answers_closed(tmp_path):
    """The questions page is frozen: a valid submission is refused with the reason, as a page or as JSON, and writes
    nothing."""
    q = questions_dir(tmp_path)
    fields = [('questions_file', QUESTIONS_NAME), ('answer_1', 'yes')]
    with serving(tmp_path) as base:
        status, body = post_answers(base, fields)
        assert status == 410 and 'Answers not saved' in body and 'frozen since 2026-12-30' in body
        status, body = post_answers(base, fields, accept='application/json')
        assert status == 410 and json.loads(body) == dict(ok=False, error=server.ANSWERS_CLOSED)
    assert answer_files(q) == []


@pytest.fixture
def answers_open(monkeypatch):
    """The answers form as before the page was frozen."""
    monkeypatch.setattr(server, 'ANSWERS_CLOSED', None)


def test_answers_saved(tmp_path, answers_open):
    """A valid submission writes exactly one new file, named with both times, with the header and the
    non-empty answers under their questions' titles; the page's script gets JSON instead of a page."""
    q = questions_dir(tmp_path)
    with serving(tmp_path) as base:
        status, body = post_answers(base, [('questions_file', QUESTIONS_NAME), ('name', ' Yang\n Z '),
            ('answer_1', 'Yes, all of them.\r\nLeave out fly 2.'), ('answer_2', '  \r\n '),
            ('answer_10', 'The peak of the ROI trace.'), ('answer_11', 'No title, still saved.')])
        assert status == 200
        files = answer_files(q)
        assert len(files) == 1 and ANSWER_NAME.match(files[0]), files
        assert 'Answers saved' in body and 'questions_for_yang/' + files[0] in body
        assert 'href="/report/questions-for-yang"' in body
        path = q / files[0]
        assert stat.S_IMODE(path.stat().st_mode) == 0o664
        text = path.read_text()
        head, _, rest = text.partition('\n\n')
        lines = head.split('\n')
        assert lines[0] == 'Answers to questions_for_yang/' + QUESTIONS_NAME
        assert re.match(r'^received: \d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2}$', lines[1])
        assert lines[2:] == ['name: Yang Z', 'from: 127.0.0.1']
        assert rest == ('Question 1: Use\nYes, all of them.\nLeave out fly 2.\n\n'
            'Question 10: roi_peak_dff\nThe peak of the ROI trace.\n\n'
            'Question 11\nNo title, still saved.\n')
        # the page's script asks for JSON; a second submission is a second file
        status, body = post_answers(base, [('questions_file', QUESTIONS_NAME), ('answer_2', 'Yes.')],
            accept='application/json')
        reply = json.loads(body)
        assert status == 200 and reply['ok'] and reply['answers'] == 1
        files = answer_files(q)
        assert len(files) == 2 and reply['file'] == 'questions_for_yang/' + [
            f for f in files if f != path.name][0]
        new = (q / reply['file'].split('/')[1]).read_text()
        assert 'name: (not given)' in new and new.endswith('Question 2: Channels\nYes.\n')
        assert path.read_text() == text
        # only the questions folder is written to
        assert sorted(p.name for p in tmp_path.iterdir()) == ['questions_for_yang']


def test_answers_refused(tmp_path, monkeypatch, answers_open):
    """Refused submissions write nothing: a bad or missing questions file, no answer, an answer to a
    question the file does not have, a body over the limit, another content type, too many files."""
    q = questions_dir(tmp_path)
    (tmp_path / 'questions_2026-11-15_1614.md').write_text(QUESTIONS_MD)
    ok = [('answer_1', 'yes')]
    with serving(tmp_path) as base:
        for bad in ('../' + QUESTIONS_NAME, QUESTIONS_NAME + '\n', 'questions_2026-11-15_1614.txt',
                'answers.md', '', '/etc/passwd', 'questions_2026-11-16_0900.md'):
            status, body = post_answers(base, [('questions_file', bad)] + ok)
            assert status == 400 and 'Unknown questions file' in body, bad
        status, body = post_answers(base, ok)
        assert status == 400 and 'Unknown questions file' in body
        # a link in the folder that leads out of it counts as no file
        os.symlink('../questions_2026-11-15_1614.md', str(q / 'questions_2026-11-15_1615.md'))
        status, _ = post_answers(base, [('questions_file', 'questions_2026-11-15_1615.md')] + ok)
        assert status == 400
        status, body = post_answers(base, [('questions_file', QUESTIONS_NAME), ('name', 'Yang'),
            ('answer_1', ''), ('answer_2', ' \r\n')], accept='application/json')
        assert status == 400 and json.loads(body) == dict(ok=False,
            error='Nothing was saved: every answer box was empty.')
        status, body = post_answers(base, [('questions_file', QUESTIONS_NAME), ('answer_3', 'x')])
        assert status == 400 and 'has no question 3' in body
        status, body = post_answers(base, [('questions_file', QUESTIONS_NAME), ('answer_1', 'a'),
            ('answer_1', 'b')])
        assert status == 400 and 'more than once' in body
        status, body = post_answers(base, [('questions_file', QUESTIONS_NAME),
            ('answer_1', 'x' * (server.ANSWER_MAX_CHARS + 1))])
        assert status == 400 and 'longer than' in body
        big = urlencode([('questions_file', QUESTIONS_NAME), ('answer_1', 'x' * (300 * 1024))]).encode()
        status, body = post_answers(base, data=big)
        assert status == 413 and 'larger than 256 KB' in body
        status, _ = post_answers(base, data=urlencode([('questions_file', QUESTIONS_NAME)] + ok).encode(),
            ctype='multipart/form-data; boundary=x')
        assert status == 415
        assert answer_files(q) == []
        # the cap on answer files per questions file
        monkeypatch.setattr(server, 'ANSWERS_MAX_FILES', 2)
        for k in range(2):
            assert post_answers(base, [('questions_file', QUESTIONS_NAME)] + ok)[0] == 200
        status, body = post_answers(base, [('questions_file', QUESTIONS_NAME)] + ok)
        assert status == 429 and len(answer_files(q)) == 2
        # other paths take no POST, and /api/answers no GET
        req = urllib.request.Request(base + '/api/state', data=b'x=1', method='POST')
        with pytest.raises(urllib.error.HTTPError) as e:
            urllib.request.urlopen(req)
        assert e.value.code == 404
        with pytest.raises(urllib.error.HTTPError) as e:
            urllib.request.urlopen(base + '/api/answers')
        assert e.value.code == 404


def test_answers_never_overwrite(tmp_path):
    """Two submissions in the same second, or a file already there by that name, get new names."""
    q = questions_dir(tmp_path)
    now = datetime(2026, 11, 15, 16, 40, 12)
    stem = 'answers_2026-11-15_1614__2026-11-15_164012'
    (q / (stem + '.txt')).write_text('already here')
    fields = dict(questions_file=[QUESTIONS_NAME], answer_1=['first'])
    p2, n = server.save_answers(str(tmp_path), fields, '10.0.0.5', now)
    assert os.path.basename(p2) == stem + '_2.txt' and n == 1
    fields['answer_1'] = ['second']
    p3, _ = server.save_answers(str(tmp_path), fields, '10.0.0.5', now)
    assert os.path.basename(p3) == stem + '_3.txt'
    assert (q / (stem + '.txt')).read_text() == 'already here'
    assert 'first' in Path(p2).read_text() and 'second' in Path(p3).read_text()
    assert 'from: 10.0.0.5' in Path(p3).read_text()
    with pytest.raises(server.AnswerError) as e:
        server.save_answers(str(tmp_path), dict(questions_file=[QUESTIONS_NAME]), now=now)
    assert e.value.status == 400
    assert answer_files(q) == [stem + '.txt', stem + '_2.txt', stem + '_3.txt']


def test_dashboard_updates_in_place(tmp_path):
    make_shared(tmp_path, time.time())
    st = server.collect(str(tmp_path))
    html = server.render(st, 30)
    # no page reload (it blinked and closed anything full screen): the content is swapped in place
    assert 'http-equiv="refresh"' not in html
    assert 'var R=30*1000' in html and 'fullscreenElement' in html and 'frameElement' in html
    assert 'updates every 30 s' in html
    off = server.render(st, 0)
    assert 'var R=' not in off and 'updates every' not in off


def usage_line(mid, model, out, sidechain=False, ts=None):
    d = dict(type='assistant', isSidechain=sidechain, message=dict(id=mid,
        model=model, usage=dict(input_tokens=1, output_tokens=out, cache_read_input_tokens=100,
        cache_creation_input_tokens=10)))
    if ts:
        d['timestamp'] = ts
    return json.dumps(d) + '\n'


def prompt_line(text, ts, kind='human', source='typed'):
    """A transcript line of a prompt as Claude Code writes it (`origin.kind` 'human' and
    `promptSource` 'typed' for one a person typed)."""
    return json.dumps(dict(type='user', timestamp=ts, origin=dict(kind=kind), promptSource=source,
        message=dict(role='user', content=text))) + '\n'


def test_session_tokens(tmp_path):
    import presence_hook
    transcript = tmp_path / 's.jsonl'
    # one message written as three content-block lines, and a tool result between messages
    transcript.write_text(usage_line('m1', 'claude-fable-5-1', 5) + usage_line('m1',
        'claude-fable-5-1', 7) + '{"type":"user","message":{"content":"x"}}\n' + usage_line(
        'm2', 'claude-fable-5-1', 3) + usage_line('m2', 'claude-fable-5-1', 3) + usage_line(
        'e', '<synthetic>', 99) + '{"type":"assistant","message":{"id":"m3","us')
    sub = tmp_path / 's' / 'subagents'
    sub.mkdir(parents=True)
    (sub / 'agent-1.jsonl').write_text(usage_line('x1', 'claude-opus-5-5', 20))
    files = {}
    tok, manual = presence_hook.session_tokens(str(transcript), files)
    assert manual == {}
    assert tok == {'claude-fable-5-1': dict(input=2, output=10, cache_read=200, cache_creation=20),
        'claude-opus-5-5': dict(input=1, output=20, cache_read=100, cache_creation=10)}
    # incremental: the cut-off line completes, m3 counts once, m2 stays counted once
    with open(transcript, 'a') as f:
        f.write('age":{"output_tokens":4}}}\n' + usage_line('m3', 'claude-fable-5-1', 4))
    files = json.loads(json.dumps(files))
    tok, _ = presence_hook.session_tokens(str(transcript), files)
    assert tok['claude-fable-5-1']['output'] == 14


def test_work_mode_attribution(tmp_path):
    import presence_hook as ph
    T = '2026-11-08T10:{:02d}:00.000Z'
    transcript = tmp_path / 's.jsonl'
    # queue work until Tom types a request at 10:10; the title tick and a task notification do
    # not change the mode; "ok" and the join command are queue commands
    transcript.write_text(
        prompt_line('join experiment work queue', T.format(0))
        + usage_line('m1', 'claude-fable-5-1', 5, ts=T.format(1))
        + prompt_line('__set_session_title__ hal', T.format(2), kind=None, source='system')
        + usage_line('m2', 'claude-fable-5-1', 6, ts=T.format(3))
        + prompt_line('please check the hook', T.format(10))
        + usage_line('m3', 'claude-fable-5-1', 7, ts=T.format(11))
        + prompt_line('<task-notification>x</task-notification>', T.format(12),
            kind='task-notification', source='system')
        + usage_line('m4', 'claude-fable-5-1', 8, ts=T.format(13))
        + prompt_line('ok', T.format(20))
        + usage_line('m5', 'claude-fable-5-1', 9, ts=T.format(21)))
    sub = tmp_path / 's' / 'subagents'
    sub.mkdir(parents=True)
    (sub / 'agent-1.jsonl').write_text(usage_line('x1', 'claude-opus-5-5', 20, ts=T.format(12)))
    files, bounds = {}, []
    tok, manual = ph.session_tokens(str(transcript), files, bounds)
    assert [(b[1], b[2]) for b in bounds] == [('queue', 'prompt'), ('manual', 'prompt'),
        ('queue', 'prompt')]
    assert tok['claude-fable-5-1']['output'] == 35 and tok['claude-opus-5-5']['output'] == 20
    # m3, m4 and the subagent's message fall in the manual segment (10:10 to 10:20)
    assert manual['claude-fable-5-1']['output'] == 15 and manual['claude-opus-5-5']['output'] == 20
    # a mark ends a manual segment early: re-read with the mark at 10:12
    files, bounds = {}, []
    ph.add_bound(bounds, ph.line_epoch({'timestamp': T.format(12)}), 'queue', 'mark')
    tok, manual = ph.session_tokens(str(transcript), files, bounds)
    assert manual['claude-fable-5-1']['output'] == 7 and 'claude-opus-5-5' not in manual
    assert ph.mode_at(bounds, ph.line_epoch({'timestamp': T.format(5)})) == 'queue'
    assert ph.mode_at(bounds, ph.line_epoch({'timestamp': T.format(11)})) == 'manual'
    assert ph.prompt_mode('Ok.') == 'queue' and ph.prompt_mode('what is the ETA?') == 'manual'


def test_rescan_after_work_mode_split(tmp_path):
    import presence_hook as ph
    T = '2026-11-08T10:{:02d}:00.000Z'
    transcript = tmp_path / 's.jsonl'
    transcript.write_text(prompt_line('please check the hook', T.format(10))
        + usage_line('m3', 'claude-fable-5-1', 7, ts=T.format(11)))
    # a state saved by the hook before the split: the lines consumed, totals kept, no manual
    # share, no boundaries, no scan version
    files = {}
    tok, _ = ph.session_tokens(str(transcript), files)
    for f in files.values():
        f.pop('manual', None)
    st = {'files': files, 'bounds': [], 'sampled_epoch': 0}
    files2 = ph.refresh_scan_state(st)
    assert files2 == {} and st['scan_version'] == ph.SCAN_VERSION
    tok2, manual = ph.session_tokens(str(transcript), files2, st['bounds'])
    assert tok2 == tok and manual['claude-fable-5-1']['output'] == 7
    assert [(b[1], b[2]) for b in st['bounds']] == [('manual', 'prompt')]
    # a state at the current version keeps its offsets; a rebuild keeps --mark boundaries only
    st2 = dict(st, files=files2)
    assert ph.refresh_scan_state(st2) is files2
    st3 = {'files': files2, 'bounds': [[1.0, 'queue', 'mark', ''], [2.0, 'manual', 'prompt', 'x']]}
    assert ph.refresh_scan_state(st3) == {} and st3['bounds'] == [[1.0, 'queue', 'mark', '']]


def test_rebuild_samples(dirs, tmp_path):
    import presence_hook as ph
    shared, env = dirs
    T = '2026-11-08T10:{:02d}:00.000Z'
    e = lambda m: ph.line_epoch({'timestamp': T.format(m)})
    transcript = tmp_path / 's7.jsonl'
    transcript.write_text(prompt_line('join experiment work queue', T.format(0))
        + usage_line('m1', 'claude-fable-5-1', 5, ts=T.format(1))
        + prompt_line('please check the hook', T.format(10))
        + usage_line('m2', 'claude-fable-5-1', 7, ts=T.format(11))
        + usage_line('m3', 'claude-fable-5-1', 9, ts=T.format(21)))
    cache = Path(env['KC_PRESENCE_CACHE'])
    cache.mkdir(exist_ok=True)
    (cache / 's7.json').write_text(json.dumps(dict(session_id='s7', host=HOST,
        transcript_path=str(transcript))))
    # the request was ended with --mark queue --at 10:20, after the samples were written
    (cache / 's7.usage.json').write_text(json.dumps(dict(bounds=[[e(20), 'queue', 'mark', 'at']])))
    udir = shared / 'usage'
    udir.mkdir(exist_ok=True)
    fable = lambda out: {'claude-fable-5-1': dict(input=1, output=out, cache_read=100, cache_creation=10)}
    old = [dict(version=2, epoch=e(m), time='t', host=HOST, session_id='s7', reason='watch',
        tokens=fable(out), tokens_manual={}, work_mode='queue') for m, out in ((5, 5), (15, 12), (25, 21))]
    path = udir / '{}__s7.jsonl'.format(HOST)
    path.write_text(''.join(json.dumps(s) + '\n' for s in old) + 'not json\n')
    r = subprocess.run([sys.executable, '-I', str(HERE / 'presence_hook.py'), '--rebuild', 's7'],
        env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert '2 of 4 samples rewritten from 3 messages' in r.stdout
    lines = path.read_text().splitlines()
    assert lines[-1] == 'not json'
    new = [json.loads(x) for x in lines[:3]]
    assert new[0]['tokens_manual'] == {} and new[0]['work_mode'] == 'queue' and new[0]['tokens'] == fable(5)
    # m2 (10:11) falls in the request (10:10 to the 10:20 mark); m3 (10:21) is queue work again
    assert new[1]['tokens_manual']['claude-fable-5-1']['output'] == 7 and new[1]['work_mode'] == 'manual'
    assert new[2]['tokens_manual']['claude-fable-5-1']['output'] == 7 and new[2]['work_mode'] == 'queue'
    # totals are rebuilt from the messages too (three of them by 10:25)
    assert new[2]['tokens'] == {'claude-fable-5-1': dict(input=3, output=21, cache_read=300, cache_creation=30)}
    assert new[2]['reason'] == 'watch'
    st = json.loads((cache / 's7.usage.json').read_text())
    assert [(b[1], b[2]) for b in st['bounds']] == [('queue', 'prompt'), ('manual', 'prompt'), ('queue', 'mark')]
    assert st['scan_version'] == ph.SCAN_VERSION


def test_hook_writes_usage_samples(dirs, tmp_path):
    shared, env = dirs
    home = tmp_path / 'home'
    home.mkdir()
    (home / '.claude.json').write_text(json.dumps(dict(oauthAccount=dict(accountUuid='u-1',
        displayName='Tom', planDisplayName='Max', emailAddress='x@y'))))
    env = dict(env, HOME=str(home))
    transcript = tmp_path / 'proj-claude-pair-remapping-experiments' / 's5.jsonl'
    transcript.parent.mkdir()
    transcript.write_text(usage_line('m1', 'claude-fable-5-1', 50))
    kw = dict(sid='s5', transcript_path=str(transcript))
    path = shared / 'usage' / '{}__s5.jsonl'.format(HOST)
    def samples():
        return [json.loads(x) for x in path.read_text().splitlines()]

    hook(env, 'SessionStart', source='startup', **kw)
    s = samples()
    assert len(s) == 1 and s[0]['reason'] == 'SessionStart' and s[0]['plan_usage'] is None
    assert s[0]['tokens'] == {'claude-fable-5-1': dict(input=1, output=50, cache_read=100,
        cache_creation=10)}
    assert s[0]['tokens_manual'] == {} and s[0]['work_mode'] == 'queue'
    assert s[0]['queue_session'] is False
    assert s[0]['account']['name'] == 'Tom' and s[0]['account']['plan'] == 'Max'
    assert len(s[0]['account']['id']) == 12 and 'x@y' not in path.read_text()
    hook(env, 'PreToolUse', tool_name='Bash', **kw)
    assert len(samples()) == 1
    # the status line's first plan-usage reading is sampled at the next event
    r = subprocess.run([sys.executable, '-I', str(HERE / 'statusline_capture.py')],
        input=json.dumps(dict(session_id='s5', rate_limits=dict(five_hour=dict(
        used_percentage=23.5, resets_at=time.time() + 3600), seven_day=dict(used_percentage=41.2,
        resets_at=time.time() + 86400)))), env=env, capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.startswith('5h 24% (to ') and 'week 41%' in r.stdout
    hook(env, 'PostToolUse', tool_name='Bash', **kw)
    s = samples()
    assert len(s) == 2 and s[1]['plan_usage']['seven_day']['used_percentage'] == 41.2
    rec = json.loads((Path(env['KC_PRESENCE_CACHE']) / 's5.json').read_text())
    assert rec['tokens']['total'] == 161 and rec['tokens']['output'] == 50
    # chat_watch.sh's --sample: nothing until 15 min have passed
    run = [sys.executable, '-I', str(HERE / 'presence_hook.py'), '--sample', 's5']
    subprocess.run(run, env=env, check=True)
    assert len(samples()) == 2
    state = Path(env['KC_PRESENCE_CACHE']) / 's5.usage.json'
    st = json.loads(state.read_text())
    st['sampled_epoch'] -= 16 * 60
    state.write_text(json.dumps(st))
    subprocess.run(run, env=env, check=True)
    s = samples()
    assert len(s) == 3 and s[2]['reason'] == 'watch'
    # the watcher's sample makes it a queue session
    assert s[2]['queue_session'] is True
    assert json.loads((Path(env['KC_PRESENCE_CACHE']) / 's5.json').read_text())['queue_session']
    # the agent marks Tom's request as done (session ID from the environment)
    r = subprocess.run([sys.executable, '-I', str(HERE / 'presence_hook.py'), '--mark', 'manual'],
        env=dict(env, CLAUDE_CODE_SESSION_ID='s5'), capture_output=True, text=True)
    assert r.returncode == 0 and 'manual work from' in r.stdout
    rec = json.loads((Path(env['KC_PRESENCE_CACHE']) / 's5.json').read_text())
    assert rec['work_mode'] == 'manual' and record(shared, 's5')['work_mode'] == 'manual'
    # the harness's own prompts (a background task's notification, a peer message) are not
    # requests and leave the hint alone; a typed "ok" is a queue command
    hook(env, 'UserPromptSubmit', prompt='<task-notification>\n<task-id>b1</task-id>', **kw)
    assert record(shared, 's5')['work_mode'] == 'manual'
    hook(env, 'UserPromptSubmit', prompt='Another Claude session sent a message:\n<cross-session-message from="x">hi</cross-session-message>', **kw)
    assert record(shared, 's5')['work_mode'] == 'manual'
    hook(env, 'UserPromptSubmit', prompt='ok', **kw)
    assert record(shared, 's5')['work_mode'] == 'queue'
    hook(env, 'UserPromptSubmit', prompt='please look at the fits', **kw)
    assert record(shared, 's5')['work_mode'] == 'manual'
    # a mark in the past: inserted in order, the transcript re-read at the next sample
    r = subprocess.run([sys.executable, '-I', str(HERE / 'presence_hook.py'), '--mark', 'queue',
        's5', '--at', '2026-11-08T02:31:00-08:00'], env=env, capture_output=True, text=True)
    assert r.returncode == 0 and 'queue work from 2026-11-08T02:31:00' in r.stdout
    assert '(now manual work, since' in r.stdout
    st = json.loads(state.read_text())
    assert st['files'] == {} and [(b[1], b[2], b[3]) for b in st['bounds']] == [
        ('queue', 'mark', 'at'), ('manual', 'mark', '')]
    assert json.loads((Path(env['KC_PRESENCE_CACHE']) / 's5.json').read_text())['work_mode'] == 'manual'
    r = subprocess.run([sys.executable, '-I', str(HERE / 'presence_hook.py'), '--mark', 'queue',
        's5', '--at', 'yesterday'], env=env, capture_output=True, text=True)
    assert r.returncode != 0 and 'ISO 8601' in r.stderr
    hook(env, 'SessionEnd', reason='other', **kw)
    assert samples()[-1]['reason'] == 'SessionEnd' and samples()[-1]['work_mode'] == 'manual'
    assert samples()[-1]['tokens'] == s[0]['tokens']
    r = subprocess.run([sys.executable, '-I', str(HERE / 'presence_hook.py'), '--mark', 'bogus',
        's5'], env=env, capture_output=True, text=True)
    assert r.returncode != 0


def test_statusline_runs_users_own_command(tmp_path):
    cfg = tmp_path / 'cfg'
    cfg.mkdir()
    (cfg / 'settings.json').write_text(json.dumps(dict(statusLine=dict(type='command',
        command='jq -r .session_id 2>/dev/null || python3 -c "print(\'mine\')"'))))
    env = dict(os.environ, CLAUDE_CONFIG_DIR=str(cfg), KC_PRESENCE_CACHE=str(tmp_path / 'c'))
    r = subprocess.run([sys.executable, '-I', str(HERE / 'statusline_capture.py')],
        input=json.dumps(dict(session_id='s6')), env=env, capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.strip() in ('s6', 'mine')
    assert json.loads((tmp_path / 'c' / 's6.statusline.json').read_text())['rate_limits'] is None


def test_hook_reads_custom_title(dirs, tmp_path):
    shared, env = dirs
    transcript = tmp_path / 'proj-claude-pair-remapping-experiments' / 's3.jsonl'
    (tmp_path / 'proj-claude-pair-remapping-experiments' / 's3').mkdir(parents=True)
    transcript.write_text('{"type": "mode"}\n{"type": "user", '
        '"timestamp": "2026-11-05T00:31:50.890Z"}\n')
    (transcript.parent / 's3' / 'custom-title.json').write_text(
        '{"customTitle": "al_analysis modeling - hal"}')
    hook(env, 'Stop', sid='s3', transcript_path=str(transcript))
    r = record(shared, 's3')
    assert r['session_title'] == 'al_analysis modeling - hal'
    assert r['started_epoch'] == pytest.approx(1793838710.89)


def test_shared_dir_on_either_mount(tmp_path, monkeypatch):
    import presence_hook
    monkeypatch.delenv('KC_SHARED_DIR', raising=False)
    local, mnt = tmp_path / 'local', tmp_path / 'mnt'
    shared = mnt / 'Tom' / 'claude_kc_remapping'
    shared.mkdir(parents=True)
    monkeypatch.setattr(presence_hook, 'TENSOR_MOUNTS', (str(local), str(mnt)))
    monkeypatch.setattr(server, 'TENSOR_MOUNTS', (str(local), str(mnt)))
    assert presence_hook.shared_dir() == str(shared)
    assert server.default_shared() == str(shared)
    monkeypatch.setattr(presence_hook, 'TENSOR_MOUNTS', (str(local),))
    assert presence_hook.shared_dir() is None
