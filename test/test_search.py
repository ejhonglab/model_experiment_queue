"""kcq/search_index.py and kcq/search.py on a small made-up queue; no model file is needed."""
import re

import numpy as np
import pytest

from kcq import papers as P
from kcq import search as S
from kcq import search_index as I

NOTE = """# E7 — A made-up fall over the pulse (completed 2026-11-04)

## Results

The boutons keep 0.68 of their responders late in the pulse.

| odor | early | late |
|---|---|---|
| 2h | 0.50 | 0.30 |

## Caveats

- The late window's value was 0.71 until it was corrected 2026-11-09.
"""
PRIORITIES = """# Experiment priorities

## Experiment index

| ID | what | state | host | proposed | approved | started | completed |
|---|---|---|---|---|---|---|---|
| E7 | a fall over the pulse | completed | hal | - | - | 11-04 09:00 | 11-04 10:00 (#1) |
| E8 | a second look at 1-8ol | proposed | - | - | - | - | - |

## Completed

1. **E7 — A made-up fall over the pulse.** It follows E3.
   - 2026-11-04 10:00, hal: done, with noise-corrected distances.
"""
DECISIONS = """# Decisions

## 2026-11-10 09:00, Tom: no fits of many glomerulus weights

Fits with one weight per glomerulus wait.

## 2026-12-14 08:00, Tom: glomerulus weights may be fitted again

Fits with one weight per glomerulus are allowed, for E7 as well.
"""
SUMMARY = """# Summary

??? Experiment key
- E7: a made-up fall over the pulse (completed)
???

## What was found

### A made-up fall over the pulse {#fall}

The flies' calyx makes most of it.
"""


class FakeEmbedder:
    """Vectors from hashed words, so that texts with the same words are near each other."""
    made = 0

    def embed(self, texts):
        out = np.zeros((len(texts), I.MODELS['small'].dim), np.float32)
        for row, t in zip(out, texts):
            for w in re.findall(r'\w+', t.lower()):
                row[sum(map(ord, w)) % len(row)] += 1
            row /= np.linalg.norm(row)
        FakeEmbedder.made += len(texts)
        return out

    def query(self, text):
        return self.embed([text])[0]


@pytest.fixture
def queue(tmp_path):
    shared, repo = tmp_path / 'shared', tmp_path / 'repo'
    for d in (shared / 'notes', shared / 'add_to_reports', repo / 'docs'):
        d.mkdir(parents=True)
    (shared / 'E7_fall.md').write_text(NOTE)
    (shared / 'experiment_priorities.md').write_text(PRIORITIES)
    (shared / 'chat.md').write_text('## 2026-11-04 10:00 hal\nnot indexed\n')
    (shared / 'add_to_reports' / 'summary_all_experiments.md').write_text(SUMMARY)
    (repo / 'docs' / 'decisions.md').write_text(DECISIONS)
    return shared, repo


@pytest.fixture
def index(queue, tmp_path):
    root = tmp_path / 'index'
    db = I.connect(root)
    I.update(db, I.queue_sources(*queue), root=root, embedder=FakeEmbedder())
    return db, root, queue


class FakeReranker:
    """Scores a passage by how many of the query's words it has, less one."""

    def score(self, query, passages):
        words = set(re.findall(r'\w+', query.lower()))
        return np.array([len(words & set(re.findall(r'\w+', p.lower()))) - 1.0 for p in passages])


def searcher(db, root):
    return S.Searcher(db, root=root, embedder=FakeEmbedder(), reranker=FakeReranker())


def test_sources_leave_out_chat(queue):
    assert [s.name for s in I.queue_sources(*queue)] == [
        'E7_fall.md', 'experiment_priorities.md', 'docs/decisions.md', 'add_to_reports/summary_all_experiments.md']


def test_split_keeps_lines_headings_and_dates():
    ps = I.split_markdown(NOTE, file_exp='E7', completed={'E7': '2026-11-04'}, today='2026-12-23')
    lines = NOTE.split('\n')
    for p in ps:
        assert p.text == '\n'.join(x for x in lines[p.start - 1:p.end] if x.strip()).strip() or '\n' in p.text
        assert lines[p.start - 1] in p.text and lines[p.end - 1] in p.text
    assert [p.heading.split(' > ')[-1] for p in ps] == ['Results', 'Caveats']
    assert {p.exp for p in ps} == {'E7'}
    assert (ps[0].date, ps[0].date_from, ps[0].flag) == ('2026-11-04', 'completed', '')
    assert (ps[1].date, ps[1].date_from) == ('2026-11-09', 'text')
    assert 'corrected 2026-11-09' in ps[1].flag


def test_entries_and_index_rows_are_their_own_passages():
    ps = I.split_markdown(PRIORITIES, 'entry', completed=I.completion_dates(PRIORITIES), today='2026-12-23')
    rows = [p for p in ps if p.text.startswith('| E')]
    assert [p.exp for p in rows] == ['E7', 'E8']
    entry = next(p for p in ps if p.text.startswith('1. **E7'))
    assert (entry.exp, entry.mentions, entry.date) == ('E7', 'E3 E7', '2026-11-04 10:00')
    assert entry.flag == '', 'noise-corrected is a statistic, not a correction'
    assert I.completion_dates(PRIORITIES) == {'E7': '2026-11-04'}


def test_the_summary_key_gives_its_sections_their_experiment():
    ps = I.split_markdown(SUMMARY, 'summary', today='2026-12-23')
    assert next(p for p in ps if 'calyx' in p.text).exp == 'E7'


def test_a_long_table_is_cut_between_rows_and_keeps_its_header():
    text = '# T\n\n| odor | rate |\n|---|---|\n' + '\n'.join(f'| odor{i} | {i / 7:.6f} |' for i in range(300))
    ps = I.split_markdown(text, today='2026-12-23')
    assert len(ps) > 2
    assert all(p.text.startswith('| odor | rate |') and len(p.text) <= I.MAX_CHARS + 100 for p in ps)
    assert sum(len(re.findall(r'\| odor\d+ ', p.text)) for p in ps) == 300


def test_a_long_paragraph_loses_nothing():
    text = '# T\n\n' + ' '.join(f'Sentence number {i} says something.' for i in range(400)) + ' ' + 'x' * 5000
    ps = I.split_markdown(text, today='2026-12-23')
    assert max(len(p.text) for p in ps) <= I.MAX_CHARS + 50
    assert ''.join(''.join(p.text.split()) for p in ps) == ''.join(text[4:].split())


def test_update_reads_only_what_changed(index):
    db, root, (shared, repo) = index
    sources = I.queue_sources(shared, repo)
    assert I.update(db, sources, root=root, embedder=FakeEmbedder())['files'] == 0
    before = FakeEmbedder.made
    (shared / 'E7_fall.md').write_text(NOTE + '\n## New\n\nOne more passage about depletion.\n')
    n = I.update(db, sources, root=root, embedder=FakeEmbedder())
    assert (n['files'], n['vectors'], FakeEmbedder.made - before) == (1, 1, 1)
    (shared / 'E7_fall.md').unlink()
    n = I.update(db, I.queue_sources(shared, repo), root=root, embedder=FakeEmbedder())
    assert n['dropped'] == 1
    assert not db.execute("SELECT 1 FROM words WHERE words MATCH 'depletion'").fetchall()
    assert db.execute('SELECT count(*) FROM vectors').fetchone()[0] == db.execute(
        'SELECT count(DISTINCT sha) FROM passages').fetchone()[0]


def test_a_second_process_does_not_update_at_the_same_time(index):
    db, root, queue = index
    with I._update_lock(root) as mine:
        assert mine
        assert I.update(db, I.queue_sources(*queue), root=root) == {'busy': 1}


def test_match_expression():
    assert S.match_expression('What is the KC-KC scale for 1-8ol in E174?') == '"KC KC" OR "scale" OR "1 8ol" OR "E174"'
    assert S.match_expression('the "of" *') == ''


@pytest.mark.parametrize('mode', S.MODES)
def test_search_finds_the_passage(index, mode):
    db, root, _ = index
    hits = searcher(db, root).search('responders the boutons keep late in the pulse', 3, mode)
    assert 'keep 0.68' in searcher(db, root).passage(hits[0].id)['body']


def test_a_named_experiment_comes_first_and_filters_hold(index):
    db, root, _ = index
    s = searcher(db, root)
    assert s.passage(s.search('E8', 1, 'words')[0].id)['exp'] == 'E8'
    keep = s.allowed(kinds={'ruling'}, since='2026-12-01')
    assert [s.passage(h.id)['start'] for h in s.search('fits with one weight per glomerulus', 5, keep=keep)] == [9]


def test_the_newest_ruling_comes_first(index):
    db, root, _ = index
    s = searcher(db, root)
    dates = [s.passage(h.id)['date'] for h in s.search('fits with one weight per glomerulus wait', 5, 'words')
             if s.passage(h.id)['kind'] == 'ruling']
    assert dates == ['2026-12-14 08:00', '2026-11-10 09:00']


def test_results_say_what_came_later(index):
    db, root, _ = index
    s = searcher(db, root)
    d = S.as_dict(s, s.search('responders the boutons keep late in the pulse', 1)[0])
    assert d['later'] and d['later'][0].startswith('docs/decisions.md:9 (2026-12-14) names E7')
    text = S.show(1, d)
    assert text.startswith('1. E7_fall.md:5-') and '! LATER: docs/decisions.md:9' in text


def test_a_repeated_passage_is_listed_once(index):
    db, root, (shared, repo) = index
    (shared / 'notes' / 'copy.md').write_text('# A copy\n\nThe boutons keep 0.68 of their responders late in the pulse.\n\n'
                                              '| odor | early | late |\n|---|---|---|\n| 2h | 0.50 | 0.30 |\n')
    I.update(db, I.queue_sources(shared, repo), root=root, embedder=FakeEmbedder())
    s = searcher(db, root)
    hits = s.search('responders the boutons keep late in the pulse', 10)
    assert sum('keep 0.68' in s.passage(h.id)['body'] for h in hits) == 1
    assert len(hits[0].copies) == 1


def test_a_far_worse_ruling_is_not_put_first_for_being_newer(index):
    db, root, _ = index
    hits = searcher(db, root).search('fits with one weight per glomerulus wait', 5)
    order = [h.id for h in hits]
    s = searcher(db, root)
    close = s._newest_ruling_first([S.Hit(i, x, None, None, None) for i, x in zip(order, (9.0, 8.0, 0.0, 0.0, 0.0))], 2.0)
    far = s._newest_ruling_first([S.Hit(i, x, None, None, None) for i, x in zip(order, (9.0, 1.0, 0.0, 0.0, 0.0))], 2.0)
    kinds = [s.passage(i)['kind'] for i in order[:2]]
    assert kinds == ['ruling', 'ruling']
    assert [s.passage(h.id)['date'][:10] for h in close[:2]] == ['2026-12-14', '2026-11-10']
    assert [h.id for h in far] == order


def test_a_search_sees_one_state_of_the_index(index):
    db, root, (shared, repo) = index
    s = searcher(I.connect(root), root)
    (shared / 'E7_fall.md').write_text(NOTE.replace('0.68', '0.70'))
    I.update(db, I.queue_sources(shared, repo), root=root, embedder=FakeEmbedder())
    hits = s.search('responders the boutons keep late in the pulse', 3)
    assert 'keep 0.68' in s.passage(hits[0].id)['body']


def test_shared_vectors_spare_a_new_host_the_work(index, tmp_path, monkeypatch):
    db, _, queue = index
    monkeypatch.setenv('KC_REMAPPING_SHARED', str(queue[0]))
    I.share_vectors(db)
    want = {r['sha']: np.frombuffer(r['v'], np.float32) for r in db.execute('SELECT sha, v FROM vectors')}
    got = I.shared_vectors('small', list(want) + ['unknown'])
    assert set(got) == set(want)
    assert all(np.allclose(got[x], want[x], atol=1e-3) for x in want)
    assert I.shared_vectors('base', want) == {}


JATS = b"""<article><front><article-meta><abstract><p>Odors are sparse.</p></abstract></article-meta></front><body>
<sec><title>Results</title><p>KCs respond to few odors<xref>1</xref>, as in <italic>vivo</italic>.</p>
<sec><title>APL</title><p>It was compared with FAFB there.</p><p>APL is graded.</p>
<fig><label>Figure 2.</label><caption><p>APL by depth.</p></caption></fig>
<table-wrap><label>Table 1.</label><caption><p>Rates.</p></caption><table><tr><th>odor</th><th>rate</th></tr>
<tr><td>2h</td><td>0.1</td></tr></table></table-wrap></sec></sec>
<sec><title>Acknowledgements</title><p>We thank everyone.</p></sec></body></article>"""


def test_a_paper_becomes_passages_with_its_citation(tmp_path):
    md = P.jats_markdown(JATS)
    assert '### APL' in md and '**Figure 2.** APL by depth.' in md and '| 2h | 0.1 |' in md
    assert 'We thank' not in md
    meta = dict(title='A made-up paper', authors='Doe J, Roe RA, Poe E', year='2020', doi='10.1/x')
    text = P.front_matter(meta) + md
    title, ps = P.split_paper(tmp_path / 'doe.md', text)
    assert title == 'Doe et al. 2020: A made-up paper'
    assert {(p.date, p.locator, p.exp) for p in ps} == {('2020', 'Doe et al. 2020, doi:10.1/x', '')}
    assert any('KCs respond to few odors' in p.text for p in ps)
    assert not any('title:' in p.text for p in ps)


def test_passages_that_name_a_barred_connectome_are_left_out(tmp_path):
    for name in ('FlyWire', 'FAFB', 'BANC', 'Full Adult Fly Brain'):
        text = P.front_matter(dict(title='T', authors='Doe J', year='2020')) + f'## A\n\nAs in {name}.\n\n## B\n\nAPL is graded.\n'
        assert [p.text for p in P.split_paper(tmp_path / 'x.md', text)[1]] == ['APL is graded.']


def test_a_pdf_passage_has_its_page(tmp_path):
    text = P.front_matter(dict(title='T', authors='Doe J, Roe R', year='2020')) + (
        '<!-- page 3 -->\n\n' + 'KCs are sparse. ' * 80 + '\n\nA short end.\n\n<!-- page 4 -->\n\n' + 'APL is graded. ' * 80 + '\n')
    ps = P.split_paper(tmp_path / 'x.md', text)[1]
    assert [(p.locator, 'KCs' in p.text, 'APL' in p.text) for p in ps] == [
        ('Doe and Roe 2020, p. 3', True, False), ('Doe and Roe 2020, pp. 3-4', False, True)]
    assert not any('<!--' in p.text for p in ps)
