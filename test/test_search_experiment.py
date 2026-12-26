"""kcq/search_experiment.py on made-up files."""
import pytest

from kcq import search_experiment as X
from kcq import search_index as I

ROW = '| E7 | the fall | completed (none passes) | hal | 12-01 | 12-02 | 12-03 10:00 | 12-04 11:00 (#1) |'
FILES = {
    'E7_fall.md': '# E7 — A fall\n\nThe code.\n\n## Goal\n\nWhy.\n\n## In brief {#in-brief}\n\n- It is real.\n\n![A figure](a.png)\n\n### Part\n\nMore.\n'
                  '\n## Results\n\nThis was withdrawn.\n',
    'E9_next.md': '# E9 — Next\n\n## Results\n\nAs E7 had it.\n',
    'experiment_priorities.md': f'# Priorities\n\n{ROW}\n| E8 | the held one | proposed | viki | 12-05 | | | |\n',
    'proposed_experiments.md': '# Proposed\n\n### E8 — The held one (held)\n\nIts goal.\n'}
DECISIONS = ('# Decisions\n\n## 2026-12-03 08:00, Tom: before\n\nE7 may run.\n\n'
             '## 2026-12-09 08:00, Tom: after\n\nE7 stands; E11 is not run.\n')


@pytest.fixture
def db(tmp_path):
    shared, repo = tmp_path / 'shared', tmp_path / 'repo'
    (repo / 'docs').mkdir(parents=True)
    shared.mkdir()
    for name, text in FILES.items():
        (shared / name).write_text(text)
    (repo / 'docs' / 'decisions.md').write_text(DECISIONS)
    out = I.connect(tmp_path / 'index')
    I.update(out, I.queue_sources(shared, repo), model=None, root=tmp_path / 'index')
    return out


def test_a_completed_experiment(db):
    text = X.about(db, 'E7')
    assert text.startswith('E7 — A fall\n')
    assert 'State (experiment_priorities.md:3): completed (none passes)' in text
    assert '  host: hal\n' in text and '  completed: 12-04 11:00 (#1)' in text
    assert '"In brief" (E7_fall.md:9-18)' in text and '- It is real.' in text and 'More.' in text
    assert 'a.png' not in text and 'Why.' not in text, 'only the findings are shown'
    assert 'corrected or replaced:\n  E7_fall.md:' in text and 'withdrawn' in text
    after, before = text.index('Tom: after'), text.index('Tom: before')
    assert after < before and '(it was completed on 2026-12-04)' in text
    assert 'Later experiments whose notes name it: E9' in text


def test_one_that_was_not_run(db):
    text = X.about(db, '8')
    assert text.startswith('E8 — the held one') and ': proposed' in text
    assert 'It has no note.' in text and 'proposed_experiments.md:' in text and 'Its goal.' in text


def test_one_that_only_a_ruling_names(db):
    text = X.about(db, 'E11')
    assert 'no row in the experiment index' in text and 'Tom: after' in text


def test_the_section_that_says_what_was_found():
    assert X.findings('# T\n\n## Goal\n\na\n\n## Results\n\nb\n\n## Summary\n\nc\n') == (11, 14, 'Summary')
    assert X.findings('# T\n\n```\n## Results\n```\n\n## Setup\n\na\n')[2] == 'Setup', 'no heading inside a code block'
    assert X.findings('# T\n\nonly text\n') is None


def test_index_rows():
    row = X.index_row(ROW)
    assert row['host'] == 'hal' and row['completed'].startswith('12-04')
    assert row['name'] == 'the fall' and row['state'] == 'completed (none passes)'
