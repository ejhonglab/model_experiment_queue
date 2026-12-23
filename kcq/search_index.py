"""The index behind `python -m kcq.search`: the queue's own text split into passages, with a keyword index and, for each
passage, a vector of its meaning from a small open model run on this host.

One SQLite file per host (outputs/search/index.sqlite, gitignored, never on tensor), brought up to date from the files
that changed. Nothing is sent anywhere: the model's files are downloaded once from huggingface.co, at a pinned revision,
and run here. The vectors are compared in NumPy.
"""
from __future__ import annotations

import datetime
import fcntl
import hashlib
import os
import re
import sqlite3
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, Iterable, Iterator, List, NamedTuple, Optional, Sequence, Tuple

import numpy as np

REPO = Path(__file__).resolve().parent.parent
INDEX_DIR = REPO / 'outputs' / 'search'
SHARED_ROOTS = tuple(f'/{root}/tensor/Tom/claude_kc_remapping' for root in ('local', 'mnt', 'media'))
# raised whenever a change here alters the passages, so that every host re-splits all files
SPLIT_VERSION = 2

TARGET_CHARS = 1100
MAX_CHARS = 1700

EXP_RE = re.compile(r'\bE([1-9]\d{0,2})\b')
DATE_RE = re.compile(r'\b(20\d\d-[01]\d-[0-3]\d)(?:[ T]([0-2]\d:[0-5]\d))?')
HEADING_RE = re.compile(r'^(#{1,6})\s+(.*?)\s*(?:\{#[\w-]+\})?\s*$')
ENTRY_RE = re.compile(r'^(?:\d+\. )?\*\*(E\d+)\b(.*)$')
INDEX_ROW_RE = re.compile(r'^\| (E\d+) \|')
KEY_RE = re.compile(r'^- (E\d+): (.*?) \((?:completed|running|not started)[^)]*\)\s*$')
# words that say a statement was corrected or replaced; "noise-corrected" and "corrected distances" are statistics
REPLACED_RE = re.compile(
    r'\b(?:supersed\w+|withdrawn|retracted|overruled|lapsed|moot|tabled|no longer (?:holds?|stands?|in force|needed)|'
    r'is (?:over|lifted)\b|(?<!-)corrected (?:on |at |in |to |from )?(?:20\d\d|\d\d:\d\d|[0-9a-f]{7}\b)|'
    r'\(corrected\b|correction of 20\d\d|replaced (?:on|by the (?:ruling|word|correction))|kept (?:as it stood|for the record))',
    re.I)
OLD_HEADING_RE = re.compile(r'\b(?:previous|superseded|withdrawn|replaced on|kept for the record|as it stood)\b', re.I)

KINDS = {
    'note': 'per-experiment notes (E<n>_*.md)',
    'planner': "planners' notes and rulings (notes/)",
    'entry': 'experiment_priorities.md: the entries, their Status lines and the index',
    'proposal': 'proposed_experiments.md',
    'ruling': "Tom's and Yang's rulings (docs/decisions.md)",
    'doc': 'docs/, with the main goal',
    'issue': 'unresolved_issues.md',
    'summary': 'the built Summary, APL16 Summary and Calyx page',
    'qna': 'answers and notes kept for the final report (add_to_reports/)',
    'paper': 'field papers',
}


def shared_dir() -> Path:
    """The shared directory on tensor, as kcq.harness.shared_dir (which would import the model)."""
    for c in (os.environ.get('KC_REMAPPING_SHARED'),) + SHARED_ROOTS:
        if c and Path(c).is_dir():
            return Path(c)
    raise FileNotFoundError('shared directory not found; set KC_REMAPPING_SHARED')


class Source(NamedTuple):
    """One file to index. `name` is what results show; `path` where it is on this host."""
    kind: str
    name: str
    path: Path


def queue_sources(shared: Optional[Path] = None, repo: Path = REPO) -> List[Source]:
    """The queue's own text. chat.md is left out, and so are the pages that restate the Summary at an earlier date."""
    shared = shared_dir() if shared is None else shared
    reports = shared / 'add_to_reports'
    built = ('summary_all_experiments.md', 'apl16_summary.md', 'calyx_organization.md')
    skipped = built + ('README.md', 'recent_weeks.md', 'short.md', 'since_priority_changes.md', 'since_yang_new_data.md')
    out = [Source('note', p.name, p) for p in sorted(shared.glob('E[0-9]*_*.md'))]
    out += [Source('planner', f'notes/{p.name}', p) for p in sorted((shared / 'notes').glob('*.md'))]
    out += [Source('entry', 'experiment_priorities.md', shared / 'experiment_priorities.md'),
            Source('proposal', 'proposed_experiments.md', shared / 'proposed_experiments.md'),
            Source('issue', 'unresolved_issues.md', repo / 'unresolved_issues.md')]
    out += [Source('ruling' if p.name == 'decisions.md' else 'doc', f'docs/{p.name}', p)
            for p in sorted((repo / 'docs').glob('*.md'))]
    out += [Source('summary', f'add_to_reports/{n}', reports / n) for n in built]
    out += [Source('qna', f'add_to_reports/{p.name}', p) for p in sorted(reports.glob('*.md')) if p.name not in skipped]
    return [s for s in out if s.path.is_file()]


@dataclass
class Passage:
    """A few hundred words of one file.

    Attributes:
        start, end: its first and last line in the file, from 1.
        heading: the headings above it, outermost first, joined by ' > '.
        exp: the experiment whose note, entry or section it is in, or ''.
        mentions: every experiment it names, space-separated.
        date, date_from: its date, and what gave it: 'heading', 'text' (the latest date it names), 'completed' (its
            experiment's) or 'file'.
        flag: what in it says that something was corrected or replaced, or ''.
    """
    start: int
    end: int
    heading: str
    text: str
    exp: str = ''
    mentions: str = ''
    date: str = ''
    date_from: str = ''
    flag: str = ''
    locator: str = ''
    sha: str = field(default='', repr=False)


def _snippet(text: str, m: 're.Match', width: int = 90) -> str:
    a, b = max(0, m.start() - width // 2), min(len(text), m.end() + width)
    s = re.sub(r'\s+', ' ', text[a:b]).strip()
    return ('…' if a else '') + s + ('…' if b < len(text) else '')


def _latest_date(text: str, today: str) -> str:
    dates = [' '.join(x for x in m if x) for m in DATE_RE.findall(text)]
    return max((d for d in dates if d[:10] <= today), default='')


def _split_long(lines: Sequence[Tuple[int, str]], limit: int) -> Iterator[List[Tuple[int, str]]]:
    """Cuts a block longer than `limit` characters at line ends, then at sentence ends. A table's parts each start
    with its header row."""
    is_table = lines[0][1].lstrip().startswith('|')
    header = list(lines[:1]) if is_table and len(lines) > 2 else []
    part: List[Tuple[int, str]] = []
    size = 0
    for n, line in lines:
        pieces = [line]
        if len(line) > limit:
            pieces, cur = [], ''
            for s in re.split(r'(?<=[.;:|])\s+', line):
                while len(s) > limit:
                    if cur:
                        pieces.append(cur)
                        cur = ''
                    pieces.append(s[:limit])
                    s = s[limit:]
                if cur and len(cur) + len(s) > limit:
                    pieces.append(cur)
                    cur = ''
                cur = f'{cur} {s}' if cur else s
            pieces.append(cur)
        for p in pieces:
            if part and size + len(p) > limit:
                yield part
                part = list(header) if header and n > header[0][0] else []
                size = sum(len(x) for _, x in part)
            part.append((n, p))
            size += len(p)
    if part:
        yield part


def _blocks(lines: Sequence[Tuple[int, str]]) -> Iterator[List[Tuple[int, str]]]:
    """Paragraphs, whole tables and top-level list items."""
    cur: List[Tuple[int, str]] = []
    table = False
    for n, line in lines:
        s = line.strip()
        now_table = s.startswith('|')
        if not s or (cur and (now_table != table or re.match(r'^\s{0,3}(?:[-*]|\d+\.) ', line))):
            if cur:
                yield cur
            cur = []
        if s:
            cur.append((n, line))
            table = now_table
    if cur:
        yield cur


def split_markdown(text: str, kind: str = 'note', *, file_exp: str = '', file_date: str = '', file_flag: str = '',
                   completed: Optional[Dict[str, str]] = None, today: Optional[str] = None) -> List[Passage]:
    """Splits a markdown file at its headings, then into passages of TARGET_CHARS to MAX_CHARS characters.

    Args:
        kind: a key of KINDS. In 'entry' files each numbered experiment entry is a heading, and each row of the index
            is a passage.
        file_exp: the experiment the whole file belongs to (its name's E<n>), if any.
        file_date: the date of passages that no closer date is found for.
        file_flag: a flag for every passage of the file.
        completed: experiment to completion date, for passages of its section with no date of their own.
        today: the latest date a passage may take from its text (YYYY-MM-DD), as entries name planned dates.
    """
    today = today or datetime.date.today().isoformat()
    completed = completed or {}
    names = {}
    out: List[Passage] = []
    stack: List[Tuple[int, str]] = []
    pending: List[Tuple[int, str]] = []
    entry = ''

    def owner() -> str:
        if entry:
            return entry
        if file_exp:
            return file_exp
        for _, h in reversed(stack):
            if h in names:
                return names[h]
            ids = set(EXP_RE.findall(h))
            if len(ids) == 1:
                return 'E' + ids.pop()
        return ''

    def add(part: List[Tuple[int, str]]) -> None:
        body = '\n'.join(x for _, x in part).strip()
        if not re.search(r'\w', body):
            return
        head = ' > '.join(h for _, h in stack)
        exp = owner()
        lead = _latest_date(stack[-1][1], today) if stack else ''
        inner = _latest_date(body, today)
        if kind == 'ruling' and lead:
            date, origin = lead, 'heading'
        elif inner:
            date, origin = inner, 'text'
        elif lead:
            date, origin = lead, 'heading'
        elif completed.get(exp):
            date, origin = completed[exp], 'completed'
        else:
            date, origin = file_date, 'file'
        m = REPLACED_RE.search(body)
        old = next((h for _, h in reversed(stack) if OLD_HEADING_RE.search(h)), '')
        flag = '; '.join(x for x in (
            file_flag, f'under "{old[:140]}"' if old else '', f'it says "{_snippet(body, m)}"' if m else '') if x)
        ids = sorted({int(x) for x in EXP_RE.findall(head + ' ' + body)} | ({int(exp[1:])} if exp else set()))
        p = Passage(part[0][0], part[-1][0], head, body, exp, ' '.join(f'E{i}' for i in ids), date, origin, flag)
        p.sha = hashlib.sha256(f'{head}\n{body}'.encode()).hexdigest()
        out.append(p)

    def flush() -> None:
        part: List[Tuple[int, str]] = []
        size = 0
        for block in _blocks(pending):
            n = sum(len(x) for _, x in block)
            if part and size + n > MAX_CHARS or size >= TARGET_CHARS:
                add(part)
                part, size = [], 0
            if n > MAX_CHARS:
                for piece in _split_long(block, MAX_CHARS):
                    add(piece)
                continue
            part += block
            size += n
        if part:
            add(part)
        pending.clear()

    lines = text.split('\n')
    if kind == 'summary':
        # the pages name experiments in words only; their key gives each name's ID
        for line in lines:
            m = KEY_RE.match(line)
            if m:
                names[m.group(2)] = m.group(1)
        lower = {k[:1].upper() + k[1:]: v for k, v in names.items()}
        names.update(lower)
    fence = False
    for i, line in enumerate(lines, 1):
        if line.lstrip().startswith('```'):
            fence = not fence
        h = None if fence else HEADING_RE.match(line)
        e = ENTRY_RE.match(line) if kind == 'entry' and not fence else None
        if h:
            flush()
            entry = ''
            level = len(h.group(1))
            stack[:] = [x for x in stack if x[0] < level] + [(level, h.group(2))]
        elif e:
            flush()
            entry = e.group(1)
            title = re.split(r'\*\*', line.split('**', 1)[1])[0]
            stack[:] = [x for x in stack if x[0] < 9] + [(9, title[:220])]
            pending.append((i, line))
        elif kind == 'entry' and INDEX_ROW_RE.match(line):
            flush()
            entry = INDEX_ROW_RE.match(line).group(1)
            add([(i, line)])
            entry = ''
        else:
            pending.append((i, line))
    flush()
    return out


def completion_dates(priorities: str) -> Dict[str, str]:
    """Experiment to its completion date, from the index of experiment_priorities.md (its dates have no year)."""
    out = {}
    for line in priorities.split('\n'):
        m = INDEX_ROW_RE.match(line)
        d = re.match(r'([01]\d)-([0-3]\d)', line.split('|')[-2].strip()) if m else None
        if d:
            out[m.group(1)] = f'2026-{d.group(1)}-{d.group(2)}'
    return out


# the models tried; `query` is what the model's card puts before a query, and nothing goes before a passage
class Model(NamedTuple):
    repo: str
    revision: str
    dim: int
    query: str


MODELS = {
    'small': Model('BAAI/bge-small-en-v1.5', '5c38ec7c405ec4b44b94cc5a9bb96e735b38267a', 384,
                   'Represent this sentence for searching relevant passages: '),
    'base': Model('BAAI/bge-base-en-v1.5', 'a5beb1e3e68b9ab74eb54cfd186867f64f240e1a', 768,
                  'Represent this sentence for searching relevant passages: '),
}
DEFAULT_MODEL = 'small'
# reads a query and a passage together, and orders the candidates that the two rankings bring
RERANKER = Model('cross-encoder/ms-marco-MiniLM-L6-v2', '233902d25c440f23af6f7d6e94d2946bac0bee0a', 1, '')
# vectors one host shares, so that another need not make them all again (about 15 minutes on hal)
SHARED_VECTORS = 'data/search/vectors_{}.npz'


def _model_file(model: Model, name: str, root: Optional[Path]) -> str:
    d = (INDEX_DIR if root is None else root) / 'models' / f'{model.repo.split("/")[1]}-{model.revision[:8]}'
    path = d / Path(name).name
    if not path.exists():
        d.mkdir(parents=True, exist_ok=True)
        url = f'https://huggingface.co/{model.repo}/resolve/{model.revision}/{name}'
        print(f'downloading {url}', file=sys.stderr)
        tmp = path.with_suffix(f'.{os.getpid()}.part')
        urllib.request.urlretrieve(url, tmp)
        tmp.rename(path)
    return str(path)


class _Encoder:
    """One of the models on this host's CPU, over many short texts."""

    def __init__(self, model: Model, threads: Optional[int] = None, root: Optional[Path] = None):
        import onnxruntime as ort
        from tokenizers import Tokenizer, Truncation
        self.model = model
        self.tokenizer = Tokenizer.from_file(_model_file(model, 'tokenizer.json', root)).compile()
        self.truncation = Truncation(max_length=512)
        opts = ort.SessionOptions()
        # small batches side by side on one thread each, faster than one batch over all the threads (29 against 20
        # passages a second on hal)
        opts.intra_op_num_threads = 1
        self.threads = threads or max(1, min(24, (os.cpu_count() or 2) // 2))
        self.session = ort.InferenceSession(_model_file(model, 'onnx/model.onnx', root), opts,
                                            providers=['CPUExecutionProvider'])
        self.inputs = {i.name for i in self.session.get_inputs()}

    def _batch(self, texts: Sequence) -> np.ndarray:
        found = self.tokenizer.encode_batch(list(texts), truncation=self.truncation)
        shape = len(found), max(len(e.ids) for e in found)
        feed = {k: np.zeros(shape, np.int64) for k in ('input_ids', 'attention_mask', 'token_type_ids')}
        for row, e in enumerate(found):
            n = len(e.ids)
            feed['input_ids'][row, :n], feed['attention_mask'][row, :n] = e.ids, 1
            feed['token_type_ids'][row, :n] = e.type_ids
        return self.session.run(None, {k: x for k, x in feed.items() if k in self.inputs})[0]

    def _run(self, texts: Sequence, size: Callable[[object], int], batch: int = 4) -> np.ndarray:
        """The model's output for each text; texts of like length share a batch."""
        out = np.zeros((len(texts), self.model.dim), np.float32)
        order = sorted(range(len(texts)), key=lambda i: size(texts[i]))
        parts = [order[a:a + batch] for a in range(0, len(order), batch)]
        with ThreadPoolExecutor(self.threads) as pool:
            for idx, v in zip(parts, pool.map(lambda idx: self._batch([texts[i] for i in idx]), parts)):
                out[idx] = v
        return out


class Embedder(_Encoder):
    """One of MODELS. `embed` returns rows of unit length."""

    def __init__(self, name: str = DEFAULT_MODEL, threads: Optional[int] = None, root: Optional[Path] = None):
        super().__init__(MODELS[name], threads, root)

    def _batch(self, texts: Sequence[str]) -> np.ndarray:
        v = super()._batch(texts)[:, 0]
        return v / np.linalg.norm(v, axis=1, keepdims=True)

    def embed(self, texts: Sequence[str]) -> np.ndarray:
        return self._run(texts, len)

    def query(self, text: str) -> np.ndarray:
        return self.embed([self.model.query + text])[0]


class Reranker(_Encoder):
    """RERANKER: `score` says how well each passage answers a query (higher is better, no fixed scale)."""

    def __init__(self, threads: Optional[int] = None, root: Optional[Path] = None):
        super().__init__(RERANKER, threads, root)

    def score(self, query: str, passages: Sequence[str]) -> np.ndarray:
        return self._run([(query, p) for p in passages], lambda x: len(x[1]))[:, 0]


SCHEMA = """
CREATE TABLE IF NOT EXISTS files (id INTEGER PRIMARY KEY, name TEXT UNIQUE, path TEXT, kind TEXT, title TEXT,
    mtime_ns INTEGER, size INTEGER, sha TEXT, split_version INTEGER);
CREATE TABLE IF NOT EXISTS passages (id INTEGER PRIMARY KEY, file_id INTEGER REFERENCES files(id), start INTEGER,
    end INTEGER, heading TEXT, body TEXT, exp TEXT, mentions TEXT, date TEXT, date_from TEXT, flag TEXT, locator TEXT,
    sha TEXT);
CREATE INDEX IF NOT EXISTS passages_file ON passages(file_id);
CREATE TABLE IF NOT EXISTS vectors (model TEXT, sha TEXT, v BLOB, PRIMARY KEY (model, sha));
CREATE VIRTUAL TABLE IF NOT EXISTS words USING fts5(title, heading, body, tokenize='porter unicode61');
"""


def connect(root: Optional[Path] = None) -> sqlite3.Connection:
    root = INDEX_DIR if root is None else root
    root.mkdir(parents=True, exist_ok=True)
    db = sqlite3.connect(root / 'index.sqlite', timeout=60)
    db.row_factory = sqlite3.Row
    db.execute('PRAGMA journal_mode=WAL')
    db.executescript(SCHEMA)
    return db


@contextmanager
def _update_lock(root: Path) -> Iterator[bool]:
    """True if this process may update the index; False if another one on this host is doing so."""
    with open(root / 'update.lock', 'w') as f:
        try:
            fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            yield False
            return
        yield True


def embedding_text(title: str, heading: str, body: str) -> str:
    return f'{title}\n{heading}\n{body}' if title and not heading.startswith(title) else f'{heading}\n{body}'


def _file_passages(s: Source, text: str, completed: Dict[str, str]) -> Tuple[str, List[Passage]]:
    if s.kind == 'paper':
        from kcq import papers
        return papers.split_paper(s.path, text)
    m = re.match(r'(?:notes/)?(E\d+)_', s.name)
    title = next((HEADING_RE.match(l).group(2) for l in text.split('\n')[:40] if l.startswith('# ')), s.name)
    top = '\n'.join(text.split('\n')[:12])
    today = datetime.date.today().isoformat()
    date = _latest_date(top, today) or datetime.date.fromtimestamp(s.path.stat().st_mtime).isoformat()
    flag = 'the APL16 Summary, kept as it stood on 2026-11-25' if s.name.endswith('apl16_summary.md') else ''
    return title, split_markdown(text, s.kind, file_exp=m.group(1) if m else '', file_date=date, file_flag=flag,
                                 completed=completed)


def update(db: sqlite3.Connection, sources: Iterable[Source], *, model: Optional[str] = DEFAULT_MODEL,
           root: Optional[Path] = None, embedder: Optional[Embedder] = None, log: Callable[[str], None] = lambda s: None,
           ) -> Dict[str, int]:
    """Brings the index up to date with `sources`: files whose content changed are split again, files that are gone are
    dropped, and only passages whose text is new get a vector.

    Returns:
        Counts: files read, files dropped, passages, vectors made. {'busy': 1} if another process is updating it.
    """
    root = INDEX_DIR if root is None else root
    sources = list(sources)
    with _update_lock(root) as mine:
        if not mine:
            return {'busy': 1}
        n = dict(files=0, dropped=0, vectors=0)
        have = {r['name']: r for r in db.execute('SELECT * FROM files')}
        pri = next((s.path for s in sources if s.name == 'experiment_priorities.md'), None)
        completed = None
        with db:
            for name in set(have) - {s.name for s in sources}:
                _drop(db, have[name]['id'])
                n['dropped'] += 1
            for s in sources:
                st, old = s.path.stat(), have.get(s.name)
                same_split = old is not None and old['split_version'] == SPLIT_VERSION and old['kind'] == s.kind
                if same_split and (old['mtime_ns'], old['size']) == (st.st_mtime_ns, st.st_size):
                    continue
                text = s.path.read_text(errors='replace')
                sha = hashlib.sha256(text.encode()).hexdigest()
                if same_split and old['sha'] == sha:
                    db.execute('UPDATE files SET mtime_ns=?, size=? WHERE id=?', (st.st_mtime_ns, st.st_size, old['id']))
                    continue
                if completed is None:
                    completed = completion_dates(pri.read_text()) if pri else {}
                title, passages = _file_passages(s, text, completed)
                if old is not None:
                    _drop(db, old['id'])
                fid = db.execute('INSERT INTO files (name, path, kind, title, mtime_ns, size, sha, split_version) '
                                 'VALUES (?,?,?,?,?,?,?,?)', (s.name, str(s.path), s.kind, title, st.st_mtime_ns, st.st_size,
                                                              sha, SPLIT_VERSION)).lastrowid
                for p in passages:
                    pid = db.execute(
                        'INSERT INTO passages (file_id, start, end, heading, body, exp, mentions, date, date_from, flag, '
                        'locator, sha) VALUES (?,?,?,?,?,?,?,?,?,?,?,?)',
                        (fid, p.start, p.end, p.heading, p.text, p.exp, p.mentions, p.date, p.date_from, p.flag, p.locator,
                         p.sha)).lastrowid
                    db.execute('INSERT INTO words (rowid, title, heading, body) VALUES (?,?,?,?)',
                               (pid, title, p.heading, p.text))
                n['files'] += 1
        if model:
            todo = {r['sha']: embedding_text(r['title'], r['heading'], r['body']) for r in db.execute(
                'SELECT p.sha, f.title, p.heading, p.body FROM passages p JOIN files f ON f.id = p.file_id '
                'WHERE p.sha NOT IN (SELECT sha FROM vectors WHERE model = ?)', (model,))}
            if len(todo) > 500 and embedder is None:
                got = shared_vectors(model, todo)
                with db:
                    db.executemany('INSERT OR REPLACE INTO vectors VALUES (?,?,?)',
                                   [(model, x, v.astype(np.float32).tobytes()) for x, v in got.items()])
                todo = {x: v for x, v in todo.items() if x not in got}
            if todo:
                embedder = embedder or Embedder(model, root=root)
                shas = list(todo)
                for a in range(0, len(shas), 1024):
                    part = shas[a:a + 1024]
                    vs = embedder.embed([todo[x] for x in part])
                    with db:
                        db.executemany('INSERT OR REPLACE INTO vectors VALUES (?,?,?)',
                                       [(model, x, v.astype(np.float32).tobytes()) for x, v in zip(part, vs)])
                    log(f'{min(a + 1024, len(shas))} of {len(shas)} new passages read by the model')
                n['vectors'] = len(shas)
            with db:
                db.execute('DELETE FROM vectors WHERE model = ? AND sha NOT IN (SELECT sha FROM passages)', (model,))
        n['passages'] = db.execute('SELECT count(*) FROM passages').fetchone()[0]
        return n


def shared_vectors(model: str, wanted: Iterable[str]) -> Dict[str, np.ndarray]:
    """Those of the wanted passages' vectors that a host has shared, by the passage's hash."""
    try:
        with np.load(shared_dir() / SHARED_VECTORS.format(model), allow_pickle=False) as z:
            row, v = {x: i for i, x in enumerate(z['sha'].tolist())}, z['v']
    except (FileNotFoundError, KeyError, ValueError):
        return {}
    return {x: v[row[x]] for x in wanted if x in row}


def share_vectors(db: sqlite3.Connection, model: str = DEFAULT_MODEL) -> Path:
    """Writes this host's vectors to the shared directory, for hosts whose index is new."""
    path = shared_dir() / SHARED_VECTORS.format(model)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = db.execute('SELECT sha, v FROM vectors WHERE model = ? ORDER BY sha', (model,)).fetchall()
    tmp = path.with_name(f'.{path.stem}.{os.getpid()}.npz')
    np.savez(tmp, sha=np.array([r['sha'] for r in rows]),
             v=np.array([np.frombuffer(r['v'], np.float32) for r in rows], np.float16))
    tmp.rename(path)
    return path


def _drop(db: sqlite3.Connection, file_id: int) -> None:
    db.execute('DELETE FROM words WHERE rowid IN (SELECT id FROM passages WHERE file_id = ?)', (file_id,))
    db.execute('DELETE FROM passages WHERE file_id = ?', (file_id,))
    db.execute('DELETE FROM files WHERE id = ?', (file_id,))
