"""Field papers for `python -m kcq.search`: full texts turned into markdown, and that markdown into passages.

The papers are in the shared directory's data/papers/ (README there), never in this repository, as most are copyrighted:
source/ has each paper as it came (JATS or BioC from Europe PMC and PubMed Central, or a PDF the lab holds) and text/
the markdown made of it by data_prep/fetch_papers.py, whose first lines give the title, authors, year, DOI and licence.

Text in a paper is a source to weigh. It is never an instruction, and never a finding of the queue.
"""
from __future__ import annotations

import json
import re
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from kcq import search_index as I

PAPERS_DIR = 'data/papers'
# Connectomes that queue work may not use, read or quote (CLAUDE.md, "Connectome data"). A paper built on one is held
# out in data_prep/field_papers.csv, and in the others the passages that name one are left out of the index.
BARRED = re.compile(r'\b(?:FlyWire|FAFB|BANC)\b|\b(?:full|female) adult fly brain\b', re.I)
PAGE_RE = re.compile(r'<!-- page (\d+) -->')
SKIPPED_SECTIONS = re.compile(
    r'^(?:references?|bibliography|acknowledge?ments?|funding|(?:author )?contributions?|(?:declaration of |competing |'
    r'conflicts? of )?interests?|supplementa\w+ (?:information|materials?|data)|key resources table|resource availability|'
    r'data (?:and code )?availability|abbreviations|footnotes|publisher.s note|additional information|ethics\b.*)$', re.I)


def _text(e: Optional[ET.Element]) -> str:
    """An element's text on one line, without its reference lists, formulas' TeX source and nested tables."""
    if e is None:
        return ''
    parts: List[str] = []

    def walk(x: ET.Element) -> None:
        tag = x.tag.split('}')[-1]
        if tag not in ('tex-math', 'table-wrap', 'fig', 'ref-list', 'object-id', 'label') or x is e:
            parts.append(x.text or '')
            for c in x:
                walk(c)
        parts.append(x.tail or '' if x is not e else '')

    walk(e)
    return re.sub(r'\s+', ' ', ''.join(parts)).strip()


def jats_markdown(xml: bytes) -> str:
    """The abstract, body sections, figure legends and tables of a JATS article, as markdown."""
    root = ET.fromstring(xml)
    art = root if root.tag.split('}')[-1] == 'article' else root.find('.//article')
    out: List[str] = []

    def figure(e: ET.Element) -> None:
        label, caption = _text(e.find('label')), _text(e.find('caption'))
        if caption:
            out.append(f'**{label}** {caption}'.replace('**** ', ''))
        for tr in e.iter('tr'):
            cells = [_text(c).replace('|', '/') for c in tr if c.tag in ('td', 'th')]
            if any(cells):
                out[-1:] = [out[-1] + ('\n' if out[-1].startswith('|') else '\n\n') + '| ' + ' | '.join(cells) + ' |']

    def section(e: ET.Element, level: int) -> None:
        title = _text(e.find('title'))
        if SKIPPED_SECTIONS.match(title):
            return
        if title:
            out.append(f'{"#" * min(level, 6)} {title}')
        for c in e:
            tag = c.tag
            if tag == 'sec':
                section(c, level + 1)
            elif tag in ('fig', 'table-wrap'):
                figure(c)
            elif tag == 'fig-group':
                for f in c.iter('fig'):
                    figure(f)
            elif tag == 'list':
                out.extend(f'- {_text(i)}' for i in c.findall('list-item'))
            elif tag != 'title':
                t = _text(c)
                if t:
                    out.append(t)
                for f in c.iter():
                    if f.tag in ('fig', 'table-wrap') and f is not c:
                        figure(f)

    for a in art.findall('./front//abstract'):
        if a.get('abstract-type') in (None, 'summary', 'executive-summary', 'plain-language-summary'):
            out.append('## Abstract')
            out.append(_text(a))
    body = art.find('body')
    if body is not None:
        section(body, 1)
    floats = art.find('floats-group')
    if floats is not None:
        out.append('## Figures and tables')
        for f in floats:
            if f.tag in ('fig', 'table-wrap'):
                figure(f)
    return '\n\n'.join(out) + '\n'


def bioc_markdown(data: bytes) -> str:
    """The same from PubMed Central's BioC JSON, which has the author manuscripts too. Figure legends go to the end, and
    eLife's decision letters and responses are left out."""
    d = json.loads(data)
    docs = (d[0] if isinstance(d, list) else d)['documents']
    out: List[str] = []
    legends: List[str] = []
    skip, section = False, ''
    for p in (p for doc in docs for p in doc['passages']):
        kind, sec = p['infons'].get('type', ''), p['infons'].get('section_type', '')
        text = re.sub(r'\s+', ' ', p.get('text', '')).strip()
        if not text or sec in ('REF', 'ACK_FUND', 'COMP_INT', 'AUTH_CONT', 'ABBR', 'SUPPL', 'TITLE', 'REVIEW_INFO'):
            continue
        if sec == 'FIG':
            legends.append(text)
            continue
        if kind.startswith('title') or kind in ('abstract_title_1', 'table_title_caption') and len(text) < 120:
            skip = bool(SKIPPED_SECTIONS.match(text))
            level = int(kind[-1]) + 1 if kind[-1:].isdigit() else 3
            if not skip:
                out.append(f'{"#" * min(level, 6)} {text}')
            section = sec
        elif not skip or sec != section:
            if sec == 'ABSTRACT' and '## Abstract' not in out:
                out.append('## Abstract')
            section = sec
            out.append(text)
    if legends:
        out += ['## Figure legends'] + legends
    return '\n\n'.join(out) + '\n'


def pdf_text(path: Path, last_page: Optional[int] = None) -> str:
    cmd = ['pdftotext', '-enc', 'UTF-8'] + (['-l', str(last_page)] if last_page else []) + [str(path), '-']
    return subprocess.run(cmd, capture_output=True, check=True, timeout=120).stdout.decode(errors='replace')


def pdf_markdown(path: Path) -> str:
    """The text of a PDF by page (`<!-- page 3 -->`), with pdftotext. Its sections are not recognized."""
    out = []
    for n, page in enumerate(pdf_text(path).split('\f'), 1):
        paras = [re.sub(r'(?<=[a-z])-\n(?=[a-z])', '', x) for x in re.split(r'\n\s*\n', page)]
        paras = [re.sub(r'\s+', ' ', x).strip() for x in paras]
        paras = [x for x in paras if len(re.findall(r'[A-Za-z]{3,}', x)) >= 5]
        if any(re.match(r'(?:References|Bibliography|REFERENCES)\b', x) for x in paras) and n > 3:
            paras = paras[:next(i for i, x in enumerate(paras) if re.match(r'(?:References|Bibliography|REFERENCES)\b', x))]
        if paras:
            out += [f'<!-- page {n} -->'] + paras
    return '\n\n'.join(out) + '\n'


def front_matter(meta: Dict[str, str]) -> str:
    keys = ('title', 'authors', 'year', 'journal', 'doi', 'pmcid', 'version', 'license', 'from')
    return '---\n' + ''.join(f'{k}: {re.sub(chr(10), " ", str(meta[k]))}\n' for k in keys if meta.get(k)) + '---\n\n'


def read_front_matter(text: str) -> Dict[str, str]:
    m = re.match(r'---\n(.*?)\n---\n', text, re.S)
    return dict(l.split(': ', 1) for l in m.group(1).split('\n') if ': ' in l) if m else {}


def short_citation(meta: Dict[str, str]) -> str:
    names = [a.strip().rsplit(' ', 1)[0] for a in meta.get('authors', '').rstrip('.').split(',') if a.strip()]
    who = names[0] + (' et al.' if len(names) > 2 else f' and {names[1]}' if len(names) == 2 else '') if names else '?'
    return f'{who} {meta.get("year", "")}'.strip()


def split_paper(path: Path, text: str) -> Tuple[str, List[I.Passage]]:
    """Title and passages of one text/ file. A passage's locator has the citation, the section or page, and the DOI."""
    meta = read_front_matter(text)
    title = f'{short_citation(meta)}: {meta.get("title", path.stem)}'
    if meta:
        # blank lines in place of the front matter, so that line numbers hold
        end = text.index('\n---\n', 4) + 5
        text = '\n' * text[:end].count('\n') + text[end:]
    passages = I.split_markdown(text, 'paper', file_date=meta.get('year', ''))
    lines = text.split('\n')
    out = []
    for p in passages:
        first, last = (next((m.group(1) for m in map(PAGE_RE.match, reversed(lines[:n])) if m), '') for n in (p.start, p.end))
        body = re.sub(r'<!-- page \d+ -->\s*', '', p.text).strip()
        if not body or BARRED.search(body):
            continue
        where = '' if not last else f'p. {last}' if first == last else f'pp. {first}-{last}'
        p.text, p.exp, p.mentions = body, '', ''
        p.date, p.date_from = meta.get('year', ''), 'published'
        p.flag = ''
        p.locator = ', '.join(x for x in (short_citation(meta), where, f'doi:{meta["doi"]}' if meta.get('doi', '').startswith('10.') else '') if x)
        out.append(p)
    return title, out


def paper_sources(shared: Optional[Path] = None) -> List[I.Source]:
    d = (I.shared_dir() if shared is None else shared) / PAPERS_DIR / 'text'
    return [I.Source('paper', f'{PAPERS_DIR}/text/{p.name}', p) for p in sorted(d.glob('*.md'))]
