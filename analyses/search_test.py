"""Tests `python -m kcq.search` on questions with known answers: how often a passage that answers is among the first 5
and the first 10 results, by words only, by meaning only, by both merged ('both'), and with the merged candidates put in
order by a model that reads each beside the question ('best', the default of the command).

    ./venv/bin/python -m analyses.search_test <questions.json>

A question's `answers` each name a file and a quote. A result is right if it, or a copy listed under it, holds one of
the quotes. A superseded question also has `stale` quotes, the statement that was replaced: `newest first` counts the
questions whose right passage comes before every stale one. Questions of type 'none' have no answer in the text; for
them the best result's score from that model is given, beside that of the questions that have one.

Questions of type 'paper' are asked of the field papers, the others of the queue's own text, as the command does.
"""
import argparse
import json
import re
from pathlib import Path
from typing import List, Optional

import numpy as np
import pandas as pd

from kcq import search as S
from kcq import search_index as I


def plain(text: str) -> str:
    """Lower case words only, so that line breaks and list or table marks inside a quote do not matter."""
    return ' '.join(re.findall(r'\w+', text.lower()))


def holds(body: str, quotes: List[str]) -> bool:
    return any(q in body for q in quotes)


def first_rank(bodies: List[List[str]], quotes: List[str]) -> Optional[int]:
    return next((r for r, group in enumerate(bodies, 1) if any(holds(b, quotes) for b in group)), None)


def run(questions: List[dict], searcher: S.Searcher, k: int = 10) -> pd.DataFrame:
    """One row per question and mode, with the rank of the first right passage and of the first stale one."""
    every = [plain(r['body']) for r in searcher.db.execute('SELECT body FROM passages')]
    papers = searcher.allowed({'paper'})
    rows = []
    for q in questions:
        right = [plain(a['quote']) for a in q['answers']]
        stale = [plain(a['quote']) for a in q.get('stale', [])]
        indexed = any(holds(b, right) for b in every)
        for mode in S.MODES:
            if mode != 'words' and not searcher.model:
                continue
            hits = searcher.search(q['question'], k, mode, keep=papers if q['type'] == 'paper' else ~papers)
            bodies = [[plain(searcher.passage(i)['body']) for i in (h.id,) + h.copies] for h in hits]
            rows.append(dict(id=q['id'], type=q['type'], mode=mode, indexed=indexed, rank=first_rank(bodies, right),
                             stale_rank=first_rank(bodies, stale) if stale else None,
                             top_score=max((h.score for h in hits), default=np.nan)))
    return pd.DataFrame(rows)


def table(df: pd.DataFrame) -> pd.DataFrame:
    """Hit rates per mode, over all questions with an answer and by type."""
    out = []
    asked = df[df['type'] != 'none']
    for mode, d in asked.groupby('mode', sort=False):
        for kind, e in [('all', d)] + list(d.groupby('type', sort=False)):
            r = e['rank'].astype(float)
            row = dict(mode=mode, type=kind, questions=len(e), in_first_5=int((r <= 5).sum()),
                       in_first_10=int((r <= 10).sum()), mean_reciprocal_rank=round((1 / r).fillna(0).mean(), 3))
            if kind == 'superseded':
                row['newest_first'] = int((r < e['stale_rank'].astype(float).fillna(np.inf)).sum())
            out.append(row)
    return pd.DataFrame(out)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('questions', type=Path)
    ap.add_argument('--model', default=I.DEFAULT_MODEL, choices=list(I.MODELS))
    ap.add_argument('--out', type=Path, help='write the row per question and mode here')
    ap.add_argument('--each', action='store_true', help='print the rank of every question')
    a = ap.parse_args()
    df = run(json.loads(a.questions.read_text()), S.Searcher(I.connect(), a.model))
    missing = sorted(set(df[(df['type'] != 'none') & ~df['indexed']]['id']))
    print(table(df).to_string(index=False))
    if missing:
        print(f'no indexed passage holds a quote of: {", ".join(missing)}')
    best = df[df['mode'] == 'best']
    found = np.where(best['type'] == 'none', 'no answer in the text', np.where(best['rank'].isna(), 'missed', 'found'))
    for what, v in best.groupby(found)['top_score']:
        print(f'score of the best result, {what}: {", ".join(f"{x:.1f}" for x in sorted(v))}')
    if a.each:
        print(df.pivot(index=['type', 'id'], columns='mode', values='rank').to_string())
    if a.out:
        df.to_csv(a.out, index=False)


if __name__ == '__main__':
    main()
