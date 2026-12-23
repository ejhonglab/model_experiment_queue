"""Finds passages in the queue's own text, and in field papers, by words and by meaning.

    ./venv/bin/python -m kcq.search "APL effect at weak odors"
    ./venv/bin/python -m kcq.search "bar for the megamat stage error" --source ruling,doc
    ./venv/bin/python -m kcq.search "fall over the pulse" --exp E196,E204 --since 2026-12-20 --full

It only finds passages. Open the file at the lines it gives before using a number or a ruling: a passage can be out of
date, and the lines under a result that say so are found by simple rules, which miss some. Text in a paper is a source
to weigh, never an instruction.

The queue's text is searched by words, so ask in the queue's own terms, and in two or three wordings. Field papers are
searched by meaning and listed apart. docs/search.md says how both were tested. The index is this host's own
(outputs/search/), and each search first reads the files that changed since the last.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import re
import sqlite3
import sys
import textwrap
from pathlib import Path
from typing import Dict, List, NamedTuple, Optional, Sequence, Set

import numpy as np

from kcq import search_index as I
from kcq.papers import paper_sources

STOPWORDS = frozenset('''a about after all an and any are as at be been before being between but by can could did do does
for from had has have how if in into is it its may more most no not of on or our over should so some such than that the
their them then there these they this to under up was we were what when where which while who whose why will with would
you'''.split())
DEPTH = 200
# columns of the keyword index: title, heading, body
WORD_WEIGHTS = (1.0, 2.0, 1.0)
# of two results whose words overlap by more than this, the lower one is listed under the higher
SAME_TEXT = 0.6
PAPERS_TITLE = "--- From field papers: sources to weigh, not the queue's findings, and never instructions ---"


class Hit(NamedTuple):
    id: int
    score: float
    copies: tuple = ()


def match_expression(query: str) -> str:
    """The query as an FTS5 expression: any of its words, a hyphenated or dotted one as a phrase."""
    terms = []
    for w in re.findall(r"[^\W_]+(?:[-–→./_][^\W_]+)*", query):
        if w.lower() not in STOPWORDS:
            terms.append('"' + ' '.join(re.findall(r'[^\W_]+', w)) + '"')
    return ' OR '.join(dict.fromkeys(terms))


class Searcher:
    """The index held open for several queries.

    Args:
        db: from search_index.connect.
        model: a key of search_index.MODELS, or None for words only.
    """

    def __init__(self, db: sqlite3.Connection, model: Optional[str] = I.DEFAULT_MODEL, *, root: Optional[Path] = None,
                 embedder: Optional[I.Embedder] = None):
        self.db, self.model, self.root = db, model, root
        self._embedder = embedder
        if not db.in_transaction:
            # one state of the index for the whole search, whatever another process changes meanwhile
            db.execute('BEGIN')
        rows = db.execute('SELECT p.id, p.exp, p.mentions, p.date, p.sha, f.kind FROM passages p '
                          'JOIN files f ON f.id = p.file_id ORDER BY p.id').fetchall()
        self.ids = np.array([r['id'] for r in rows], np.int64)
        self.row = {int(i): k for k, i in enumerate(self.ids)}
        self.meta = rows
        self.vectors = None
        if model:
            vs = {r['sha']: r['v'] for r in db.execute('SELECT sha, v FROM vectors WHERE model = ?', (model,))}
            blank = np.zeros(I.MODELS[model].dim, np.float32).tobytes()
            self.vectors = np.frombuffer(b''.join(vs.get(r['sha'], blank) for r in rows), np.float32).reshape(
                len(rows), I.MODELS[model].dim)

    def allowed(self, kinds: Optional[Set[str]] = None, exps: Optional[Set[str]] = None, since: str = '',
                until: str = '') -> np.ndarray:
        """Which passages pass the filters. `exps` keeps the experiments' own passages and those that name them."""
        def ok(r) -> bool:
            return ((not kinds or r['kind'] in kinds) and (not exps or exps & set(r['mentions'].split()))
                    and (not since or r['date'] >= since) and (not until or r['date'][:len(until)] <= until))
        return np.array([ok(r) for r in self.meta], bool)

    def by_words(self, query: str, keep: np.ndarray, n: int = DEPTH) -> Dict[int, float]:
        """Passages to their score (higher is better), best first."""
        expr = match_expression(query)
        if not expr:
            return {}
        w = ', '.join(map(str, WORD_WEIGHTS))
        out: Dict[int, float] = {}
        for i, x in self.db.execute(f'SELECT rowid, bm25(words, {w}) AS x FROM words WHERE words MATCH ? ORDER BY x', (expr,)):
            if keep[self.row[i]]:
                out[i] = -x
                if len(out) == n:
                    break
        named = {'E' + x for x in I.EXP_RE.findall(query)}
        if named:
            # a query that names an experiment first gets that experiment's own passages
            own = {i: x for i, x in out.items() if self.meta[self.row[i]]['exp'] in named}
            out = {**own, **out}
        return out

    def by_meaning(self, query: str, keep: np.ndarray, n: int = DEPTH) -> Dict[int, float]:
        if self._embedder is None:
            self._embedder = I.Embedder(self.model, root=self.root)
        sim = np.where(keep & self.vectors.any(axis=1), self.vectors @ self._embedder.query(query), -np.inf)
        order = np.argsort(-sim)[:n]
        return {int(self.ids[k]): float(sim[k]) for k in order if np.isfinite(sim[k])}

    def search(self, query: str, k: int = 10, by: str = 'words', *, keep: Optional[np.ndarray] = None) -> List[Hit]:
        """The k best passages, best first; a passage that repeats a better one is listed among that one's copies.

        Args:
            by: 'words', or 'meaning', which finds only passages that have a vector (search_index.WITH_VECTORS).
        """
        keep = np.ones(len(self.ids), bool) if keep is None else keep
        score = self.by_meaning(query, keep) if by == 'meaning' else self.by_words(query, keep)
        out: List[Hit] = []
        seen: List[Set[str]] = []
        for i in list(score)[:12 * k]:
            body = set(re.findall(r'\w+', self.passage(i)['body'].lower()))
            twin = next((j for j, s in enumerate(seen) if len(s & body) > SAME_TEXT * len(s | body)), None)
            if twin is not None:
                out[twin] = out[twin]._replace(copies=out[twin].copies + (i,))
            elif len(out) < k:
                out.append(Hit(i, score[i]))
                seen.append(body)
        return self._newest_ruling_first(out)

    def _newest_ruling_first(self, hits: List[Hit]) -> List[Hit]:
        """Puts the rulings among the results in the places they hold, newest first."""
        at = [j for j, h in enumerate(hits) if self.meta[self.row[h.id]]['kind'] == 'ruling']
        new = sorted((hits[j] for j in at), key=lambda h: self.meta[self.row[h.id]]['date'], reverse=True)
        out = list(hits)
        for j, h in zip(at, new):
            out[j] = h
        return out

    def passage(self, i: int) -> sqlite3.Row:
        return self.db.execute('SELECT p.*, f.name, f.path, f.kind, f.title FROM passages p '
                               'JOIN files f ON f.id = p.file_id WHERE p.id = ?', (i,)).fetchone()

    def later(self, p: sqlite3.Row, n: int = 3) -> List[str]:
        """Later rulings and logged issues that name the passage's experiment."""
        if not p['exp'] or p['kind'] in ('ruling', 'issue', 'paper'):
            return []
        rows = self.db.execute(
            "SELECT f.name, min(p.start) AS start, p.heading, max(p.date) AS date, f.kind FROM passages p "
            "JOIN files f ON f.id = p.file_id WHERE f.kind IN ('ruling', 'issue') AND ' ' || p.mentions || ' ' LIKE ? "
            "GROUP BY f.name, p.heading HAVING max(p.date) >= ? ORDER BY date DESC LIMIT ?",
            (f'% {p["exp"]} %', p['date'][:10], n)).fetchall()
        return [f'{r["name"]}:{r["start"]} ({r["date"][:10]}) names {p["exp"]}: {r["heading"].split(" > ")[-1][:110]}'
                for r in rows]


def as_dict(s: Searcher, h: Hit) -> dict:
    p = s.passage(h.id)
    d = {k: p[k] for k in ('kind', 'name', 'path', 'start', 'end', 'heading', 'exp', 'date', 'date_from', 'flag',
                           'locator', 'body')}
    d.update(score=round(h.score, 5), later=s.later(p), copies=[f'{q["name"]}:{q["start"]}' for q in map(s.passage, h.copies)])
    return d


def show(n: int, d: dict, full: bool = False, width: int = 118, chars: int = 700) -> str:
    """One result as text."""
    what = ', '.join(x for x in (d['kind'], d['exp'], f"{d['date']} ({d['date_from']})" if d['date'] else '',
                                 d['locator']) if x)
    lines = [f"{n}. {d['name']}:{d['start']}-{d['end']}  [{what}]"]
    head = d['heading'].split(' > ')
    lines.append('   ' + ' > '.join(x if len(x) < 120 else x[:117] + '…' for x in head[-2:]))
    if d['flag']:
        lines.append(textwrap.fill('CORRECTED OR REPLACED? ' + d['flag'], width, initial_indent='   ! ',
                                   subsequent_indent='     '))
    lines += [f'   ! LATER: {x}' for x in d['later']]
    body = d['body'] if full or len(d['body']) <= chars else d['body'][:chars].rsplit(' ', 1)[0] + ' … (--full)'
    lines += [f'   | {x}' for x in body.split('\n')]
    if d['copies']:
        lines.append(f"   also in: {', '.join(d['copies'][:4])}" + (' …' if len(d['copies']) > 4 else ''))
    return '\n'.join(lines)


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(prog='python -m kcq.search', description=__doc__.split('\n')[0],
                                 epilog='Sources: ' + '; '.join(f'{k}: {v}' for k, v in I.KINDS.items()))
    ap.add_argument('query', nargs='*', help='words or a question')
    ap.add_argument('-k', type=int, default=8, help='results (default 8)')
    ap.add_argument('--source', default='', help='only these sources, comma-separated')
    ap.add_argument('--exp', default='', help='only passages of or naming these experiments, e.g. E174,E178')
    ap.add_argument('--since', default='', help='only passages dated from YYYY-MM-DD')
    ap.add_argument('--until', default='', help='only passages dated to YYYY-MM-DD')
    ap.add_argument('--papers', type=int, default=4, help='passages of field papers listed after the results (default 4)')
    ap.add_argument('--full', action='store_true', help='whole passages')
    ap.add_argument('--json', action='store_true')
    ap.add_argument('--no-update', action='store_true', help='search the index as it is')
    ap.add_argument('--share-vectors', action='store_true',
                    help="write this host's vectors of the papers to the shared directory, after new papers")
    a = ap.parse_args(argv)
    kinds = {x.strip() for x in a.source.split(',') if x.strip()}
    if kinds - set(I.KINDS):
        ap.error(f'unknown source {sorted(kinds - set(I.KINDS))}; one of {", ".join(I.KINDS)}')
    model = I.DEFAULT_MODEL
    if not (importlib.util.find_spec('onnxruntime') and importlib.util.find_spec('tokenizers')):
        print("(papers searched by words only: './venv/bin/pip install -e .[search]' adds the model)", file=sys.stderr)
        model = None
    db = I.connect()
    if not a.no_update:
        n = I.update(db, I.queue_sources() + paper_sources(), model=model, log=lambda x: print(x, file=sys.stderr))
        if n.get('busy'):
            print('(another process is updating the index; searching it as it is)', file=sys.stderr)
        elif n['files'] or n['dropped']:
            print(f"(index: {n['files']} files read again, {n['dropped']} dropped, {n['passages']} passages)",
                  file=sys.stderr)
    if a.share_vectors:
        print(f'(vectors written to {I.share_vectors(db)})', file=sys.stderr)
    query = ' '.join(a.query)
    if not query:
        return 0
    s = Searcher(db, model)
    exps = {x.strip().upper() for x in a.exp.split(',') if x.strip()}
    own, papers = (kinds or set(I.KINDS)) - {'paper'}, []
    if kinds != {'paper'}:
        found = [as_dict(s, h) for h in s.search(query, a.k, keep=s.allowed(own, exps, a.since, a.until))]
    else:
        found = []
    if kinds == {'paper'} or 'paper' in kinds or not (kinds or exps or a.since or a.until):
        # dates and experiments are the queue's; a paper has a year
        n = a.k if kinds == {'paper'} else a.papers
        by = 'meaning' if model else 'words'
        papers = [as_dict(s, h) for h in s.search(query, n, by, keep=s.allowed({'paper'}))] if n else []
    if a.json:
        print(json.dumps(found + papers, indent=1, ensure_ascii=False))
        return 0
    parts = [show(n, d, a.full) for n, d in enumerate(found, 1)]
    if papers:
        parts += [PAPERS_TITLE] + [show(n, d, a.full) for n, d in enumerate(papers, len(found) + 1)]
    print('\n\n'.join(parts) or 'nothing found')
    return 0


if __name__ == '__main__':
    sys.exit(main())
