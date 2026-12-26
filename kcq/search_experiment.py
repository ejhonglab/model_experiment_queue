"""One experiment by its ID: its state, what its note found, and what has been ruled or logged about it since.

    ./venv/bin/python -m kcq.search --about E174

Put together from the search's index and the files themselves; nothing is judged or summarized here, so the note's own
words are what is shown. docs/search.md says how to use it.
"""
from __future__ import annotations

import re
import sqlite3
from typing import Dict, List, Optional, Tuple

from kcq import search as S
from kcq import search_index as I

COLUMNS = ('name', 'state', 'host', 'proposed', 'moved in', 'started', 'completed')
# the section that gives a note's findings, first choice first
FINDINGS = (r'in brief\b', r'summary\b', r'results?\b', r'')
MAX_FINDINGS = 3000
MAX_CELL = 500
MAX_LISTED = 8


def index_row(line: str) -> Dict[str, str]:
    """A row of the experiment index, by column."""
    return dict(zip(COLUMNS, (x.strip() for x in line.strip().split('|')[2:])))


def findings(text: str) -> Optional[Tuple[int, int, str]]:
    """First and last line, and heading, of the section of a note that says what was found; None without headings."""
    heads, fence = [], False
    lines = text.split('\n')
    for i, line in enumerate(lines, 1):
        if line.lstrip().startswith('```'):
            fence = not fence
        m = None if fence else I.HEADING_RE.match(line)
        if m and len(m.group(1)) > 1:
            heads.append((i, len(m.group(1)), m.group(2)))
    for want in FINDINGS:
        for k, (i, level, head) in enumerate(heads):
            if re.match(want, head, re.I):
                end = next((j - 1 for j, l, _ in heads[k + 1:] if l <= level), len(lines))
                return i, end, head
    return None


def _cut(text: str, n: int) -> str:
    text = text.strip()
    return text if len(text) <= n else text[:n].rsplit(' ', 1)[0] + ' … (cut)'


def about(db: sqlite3.Connection, exp: str) -> str:
    """What the queue holds on one experiment.

    Args:
        exp: 'E174', 'e174' or '174'.

    Raises:
        ValueError: if it is not one ID, or nothing names it.
    """
    m = re.fullmatch(r'\s*[Ee]?([1-9]\d{0,2})\s*', exp)
    if not m:
        raise ValueError(f"give one experiment's ID, as 'E174', not {exp!r}")
    exp = f'E{m.group(1)}'
    rows = db.execute(
        "SELECT p.*, f.name, f.path, f.kind, f.title FROM passages p JOIN files f ON f.id = p.file_id "
        "WHERE f.kind != 'paper' AND ' ' || p.mentions || ' ' LIKE ? ORDER BY f.name, p.start", (f'% {exp} %',)).fetchall()
    if not rows:
        raise ValueError(f'nothing in the queue names {exp}')
    own = [r for r in rows if r['exp'] == exp]
    note = next((r for r in own if r['kind'] == 'note'), None)
    row = next((r for r in own if r['kind'] == 'entry' and I.INDEX_ROW_RE.match(r['body'])), None)
    cells = index_row(row['body']) if row else {}
    out = [note['title'] if note else f"{exp} — {_cut(cells['name'], MAX_CELL)}" if cells else exp, '']

    completed = ''
    if cells:
        out.append(f"State ({row['name']}:{row['start']}): {_cut(cells.get('state', ''), MAX_CELL)}")
        out += [f'  {k}: {_cut(cells[k], 200)}' for k in ('host', 'started', 'completed') if cells.get(k)]
        completed = I.completion_dates(row['body']).get(exp, '')
    else:
        out.append(f'State: {exp} has no row in the experiment index, so it was never listed under this ID.')

    out.append('')
    if note:
        text = open(note['path'], errors='replace').read()
        found = findings(text)
        if found:
            start, end, head = found
            body = '\n'.join(x for x in text.split('\n')[start:end] if not x.startswith('!['))
            out += [f"What its note says, \"{head}\" ({note['name']}:{start}-{end}):", _cut(body, MAX_FINDINGS)]
        else:
            out.append(f"Its note has no sections: {note['name']}")
    else:
        text_of = next((r for kind in ('proposal', 'entry') for r in own if r['kind'] == kind and r is not row), None)
        out.append('It has no note.' + (f" Its text, from {text_of['name']}:{text_of['start']}:" if text_of else ''))
        if text_of:
            out.append(_cut(text_of['body'], 1200))

    flagged = [r for r in own if r['kind'] == 'note' and r['flag']]
    if flagged:
        out += ['', '! Its note says that something in it was corrected or replaced:']
        out += [f"  {r['name']}:{r['start']}-{r['end']}: {_cut(r['flag'], 220)}" for r in flagged[:MAX_LISTED]]
        out += _more(len(flagged))
    named = S.naming(db, exp)
    if named:
        out += ['', '! Rulings and logged issues that name it, newest first'
                + (f' (it was completed on {completed})' if completed else '') + ':']
        out += [f'  {x}' for x in named[:MAX_LISTED]] + _more(len(named))
    else:
        out += ['', 'No ruling and no logged issue names it.']

    n = int(exp[1:])
    citing = sorted({int(r['exp'][1:]) for r in rows if r['kind'] == 'note' and r['exp'] and int(r['exp'][1:]) > n})
    if citing:
        out += ['', 'Later experiments whose notes name it: ' + ', '.join(f'E{i}' for i in citing)]
    places: Dict[str, List[int]] = {}
    for r in own:
        if r['kind'] in ('entry', 'proposal', 'summary', 'planner') and r is not row:
            places.setdefault(r['name'], []).append(r['start'])
    if places:
        out += ['', 'Also about it, from the line given: ' + ', '.join(f'{k}:{min(v)}' for k, v in places.items())]
    return '\n'.join(out)


def _more(n: int) -> List[str]:
    return [f'  … and {n - MAX_LISTED} more'] if n > MAX_LISTED else []
