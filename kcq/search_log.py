"""This host's log of searches of the queue's text (kcq/search.py, kcq/search_mcp.py), to see which ones miss.

One JSON object a line in outputs/search/searches.jsonl, which is gitignored and never leaves the host: the time, the
session, whether the command or the MCP tool was used, its arguments, the places it returned and any error. Reads with
read_source are logged too, so a search whose results nobody opened shows. `python -m kcq.search --log` sums it up.
KC_SEARCH_LOG=0 turns the log off for a process, e.g. for a test of the search itself.
"""
from __future__ import annotations

import datetime
import json
import os
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

from kcq import search_index as I

NAME = 'searches.jsonl'


def log_path() -> Path:
    return I.INDEX_DIR / NAME


def record(via: str, tool: str, args: Dict[str, Any], *, places: Sequence[str] = (), error: str = '') -> None:
    """Adds one line. A log that cannot be written never stops a search.

    Args:
        via: 'mcp' or 'command'.
        tool: 'search', 'experiment' or 'read_source'.
        places: what was returned, as 'file:line', best first.
    """
    if os.environ.get('KC_SEARCH_LOG') == '0':
        return
    row = dict(time=datetime.datetime.now().isoformat(timespec='seconds'),
               session=os.environ.get('CLAUDE_CODE_SESSION_ID') or f'pid{os.getppid()}', via=via, tool=tool, args=args)
    row.update({k: v for k, v in dict(places=list(places), error=error).items() if v})
    try:
        path = log_path()
        path.parent.mkdir(parents=True, exist_ok=True)
        # one write of a whole line, so that processes appending at once do not mix theirs
        fd = os.open(path, os.O_WRONLY | os.O_APPEND | os.O_CREAT, 0o600)
        try:
            os.write(fd, (json.dumps(row, ensure_ascii=False, default=str) + '\n').encode())
        finally:
            os.close(fd)
    except OSError:
        pass


def read(path: Optional[Path] = None) -> List[dict]:
    path = path or log_path()
    if not path.is_file():
        return []
    out = []
    for line in path.read_text(errors='replace').split('\n'):
        try:
            row = json.loads(line)
        except ValueError:
            continue
        if isinstance(row, dict) and 'tool' in row:
            out.append(row)
    return out


def opened(rows: Sequence[dict]) -> Dict[int, List[int]]:
    """Each search made with the MCP tool to the ranks (from 1) of its results that the session then read.

    A read counts for the session's latest search before it that returned that file. The command's searches are left
    out, since a session opens their results with other tools.
    """
    out: Dict[int, List[int]] = {}
    latest: Dict[str, List[int]] = {}
    for i, r in enumerate(rows):
        if r['via'] != 'mcp':
            continue
        if r['tool'] == 'search' and not r.get('error'):
            out[i] = []
            latest.setdefault(r['session'], []).append(i)
        elif r['tool'] == 'read_source' and not r.get('error'):
            for j in reversed(latest.get(r['session'], [])):
                files = [x.rsplit(':', 1)[0] for x in rows[j].get('places', [])]
                if r['args'].get('file') in files:
                    # of a file's several passages, the one that starts nearest to where the read starts
                    start = r['args'].get('start') or 1
                    near = min((k for k, f in enumerate(files) if f == r['args']['file']),
                               key=lambda k: abs(int(rows[j]['places'][k].rsplit(':', 1)[1]) - start))
                    out[j] = sorted(set(out[j]) | {near + 1})
                    break
    return out


def summary(rows: Sequence[dict], last: int = 15) -> str:
    """The log in a few lines, then the latest searches that found nothing or whose results were not opened."""
    if not rows:
        return 'no searches logged on this host yet'
    searches = [r for r in rows if r['tool'] == 'search']
    nothing = [r for r in searches if not r.get('places') and not r.get('error')]
    read_ranks = opened(rows)
    ranks = Counter(k for x in read_ranks.values() for k in x)
    lines = [f"{len(searches)} searches from {rows[0]['time'][:10]} to {rows[-1]['time'][:10]} "
             f"({sum(r['via'] == 'mcp' for r in searches)} with the MCP tool), "
             f"{sum(r['tool'] == 'experiment' for r in rows)} lookups of an experiment, "
             f"{sum(r['tool'] == 'read_source' for r in rows)} reads",
             f"{len(nothing)} searches found nothing; {sum(bool(r.get('error')) for r in rows)} calls had an error",
             f"{sum(bool(x) for x in read_ranks.values())} of {len(read_ranks)} searches with the MCP tool had a result "
             'opened with read_source'
             + (', at ranks ' + ', '.join(f'{k} (x{n})' for k, n in sorted(ranks.items())) if ranks else '')]
    missed = [(i, r) for i, r in enumerate(rows) if r['tool'] == 'search' and not r.get('error')
              and (not r.get('places') or i in read_ranks and not read_ranks[i])]
    if missed:
        lines += ['', "Latest searches that found nothing, or of which nothing was opened (not always a miss: the "
                      'answer may have been enough):']
        for _, r in missed[-last:]:
            filters = ', '.join(f'{k}={v}' for k, v in r['args'].items() if k != 'query' and v)
            lines.append(f"  {r['time'][:16]}  {'nothing found' if not r.get('places') else 'none opened'}: "
                         f"{r['args'].get('query', '')}" + (f'  ({filters})' if filters else ''))
    return '\n'.join(lines)
