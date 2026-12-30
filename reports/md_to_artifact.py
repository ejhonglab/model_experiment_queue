#!/usr/bin/env python3
"""Converts one of our markdown notes into a self-contained artifact page (HTML).

Handles the markdown our notes use: `#` / `##` / `###` headings, paragraphs and list items
wrapped over several lines (joined, so no line breaks mid-sentence), numbered and bulleted
lists (continuation lines indented or simply following the item until a blank line or the
next item), pipe tables (every row before the `|---|` separator is a header row, a header
cell ending in `{span=N}` spans N columns centered; a column whose body cells are mostly
numbers is right-aligned as a whole, header included, and kept narrow so values sit close
together; `<br>` inside a cell is a line break, used to put each parameter of a header that
lists parameters on its own line; a table whose first header cell is "statistic" and whose
other columns are all numeric is a table of statistics compared across columns: its first
column is right-aligned, next to the numbers, and the table is centered on the page, up to
the full window width, scrolling sideways only if wider), figures written as
`![caption](path.png)` on their own line (embedded as data URIs, so the page is one file;
clicking one opens it full screen, closed by a click, Esc or the x), buttons in table cells
written `!button[label](path.png)` (a button that opens that figure full screen in the same way,
the image embedded in the button; the summary's best-models table uses them for each column's
distance matrices),
`---` rules, collapsible blocks (a line `??? Title` opens one, a line `???` closes it; rendered
as <details>, collapsed by default), hover definitions (a block opened by a line `%%% hover` and
closed by `%%%`, each line `term: definition`; every whole-word occurrence of the term in
paragraphs, list items and table cells gets a dotted underline and shows the definition on
hover; headings and captions are left alone), heading anchors (a heading ending in `{#id}` gets
that id; others get a slug of their text) and internal links `[text](#id)` besides http links,
a table of contents (a line `[TOC]` is replaced by a two-level nested list of the page's
`##` and `###` headings, linked to their anchors), and inline `code`, **bold**, *italic*. The
first paragraph after the title is styled as the byline. After converting, `lint` fails on anything that still looks
like markdown (leftover `#`, `**`, backticks, `](`), which is how the "### heading" and
split-sentence defects of hand-converted pages are caught.

Usage: ./venv/bin/python reports/md_to_artifact.py note.md page.html [--figdir DIR] [--title T]
A line `%%% html <path>` (relative to --figdir) inserts that file's HTML verbatim (the summary's
progress plot from summary_progress_plot.py); lint ignores <script> blocks.
Import: convert_markdown(md_text, figdir) -> html; lint(html) -> list of problems.
`convert_markdown(..., nested_items=True)` (not the command line; off by default, so other pages are
unchanged) keeps a numbered list with indented sub-bullets or indented paragraphs under an item as one
list, those blocks inside the item (the questions page, build_questions_page.py).
`--experiment-pages DIR` (`convert_markdown(..., experiment_pages=experiment_pages(DIR))`; off by default)
links the ID at the start of each item of an experiment key (a fold whose title starts with "Experiment
key", items `E<n>: name (state)`) to that experiment's own page in DIR, the shared directory's reports/
(`E<n>_<short>.html`, as a relative link, so it works from that folder and from the queue monitor's
/report/); an experiment without a page keeps its ID as plain text. build_summary.py's pages pass it.
The command line embeds each distinct figure of the table buttons once (`convert_markdown(..., embed_once=True)`; off
by default, for the pages that bring their own script for the buttons, yang_summary.py's): the buttons then name it
(`data-fig`) in a list of data URIs written once before the page's script, where a page whose tables open the same
figures from many rows (the Summary's APL16 distance matrices) would otherwise hold each copy.
"""
from __future__ import annotations

import argparse
import base64
import html as html_mod
import re
import sys
import textwrap
from pathlib import Path
from typing import Dict, List, Optional, Tuple

CSS = """
  :root { --ink: #1f2328; --muted: #57606a; --line: #d8dee4; --bg: #ffffff; --soft: #f6f8fa; --accent: #2a78d6; }
  @media (prefers-color-scheme: dark) { :root { --ink: #e6edf3; --muted: #9da7b3; --line: #30363d; --bg: #0d1117; --soft: #161b22; } }
  body { margin: 0; background: var(--bg); color: var(--ink); font: 15.5px/1.55 -apple-system, "Segoe UI", Helvetica, Arial, sans-serif; }
  main { max-width: 920px; margin: 0 auto; padding: 32px 22px 70px; }
  h1 { font-size: 1.7em; line-height: 1.25; margin: 0 0 6px; }
  h2 { font-size: 1.25em; margin: 36px 0 10px; padding-top: 12px; border-top: 1px solid var(--line); }
  h3 { font-size: 1.05em; margin: 24px 0 6px; }
  p { margin: 9px 0; }
  p.meta { color: var(--muted); font-size: 0.9em; }
  table { border-collapse: collapse; width: 100%; font-size: 0.84em; margin: 12px 0 16px; }
  th, td { border-bottom: 1px solid var(--line); padding: 5px 7px; text-align: left; vertical-align: bottom; }
  th { color: var(--muted); font-weight: 600; }
  th.num, td.num { text-align: right; font-variant-numeric: tabular-nums; white-space: nowrap; width: 1%; padding-left: 14px; }
  th.span { text-align: center; border-bottom: 1px solid var(--line); }
  tr.subhead th { border-top: 0; }
  div.statwrap { margin: 12px calc(50% - 50vw + 8px) 16px; overflow-x: auto; }
  div.statwrap table.stats { width: auto; margin: 0 auto; }
  table.stats th.num, table.stats td.num { width: auto; }
  table.stats td:first-child, table.stats th:first-child { text-align: right; }
  table.stats td:first-child { min-width: 12em; }
  ol, ul { padding-left: 24px; } li { margin: 5px 0; }
  code { font-size: 0.9em; background: var(--soft); padding: 1px 4px; border-radius: 4px; }
  figure { margin: 18px 0; }
  figure img { width: 100%; height: auto; border: 1px solid var(--line); border-radius: 6px; background: #fff; }
  figcaption { color: var(--muted); font-size: 0.86em; margin-top: 6px; }
  figure img.zoomable { cursor: zoom-in; }
  button.zoombtn { font: inherit; font-size: 0.85em; padding: 2px 9px; border: 1px solid var(--line); border-radius: 6px; background: var(--soft); color: var(--accent); cursor: zoom-in; white-space: nowrap; }
  button.zoombtn:hover { border-color: var(--accent); }
  .zoom-overlay { display: none; position: fixed; inset: 0; z-index: 1000; background: rgba(0, 0, 0, 0.92); cursor: zoom-out; align-items: center; justify-content: center; }
  .zoom-overlay.open { display: flex; }
  .zoom-overlay img { width: 98vw; height: 98vh; object-fit: contain; background: #fff; border-radius: 4px; }
  .zoom-close { position: absolute; top: 10px; right: 12px; z-index: 1; width: 38px; height: 38px; border-radius: 50%; font-size: 26px; line-height: 36px; padding: 0; color: #fff; background: rgba(0, 0, 0, 0.65); border: 1px solid rgba(255, 255, 255, 0.5); cursor: pointer; }
  hr { border: 0; border-top: 1px solid var(--line); margin: 24px 0; }
  details.fold { margin: 10px 0 18px; border: 1px solid var(--line); border-radius: 8px; padding: 6px 12px; background: var(--soft); }
  details.fold summary { cursor: pointer; font-weight: 600; color: var(--muted); }
  details.fold ul { margin: 8px 0 4px; }
  a { color: var(--accent); }
  span.def { border-bottom: 1px dotted var(--muted); cursor: help; text-decoration: none; }
  span.pv { cursor: help; border-bottom: 1px dotted rgba(127, 127, 127, 0.25); }
  nav.toc { margin: 10px 0 18px; padding: 10px 14px; border: 1px solid var(--line); border-radius: 8px; background: var(--soft); font-size: 0.92em; }
  nav.toc ol { margin: 0; padding-left: 20px; } nav.toc li { margin: 2px 0; } nav.toc > ol > li { margin: 4px 0; }
  nav.toc a { text-decoration: none; } nav.toc a:hover { text-decoration: underline; }
"""

_ITEM_RE = re.compile(r'^(\d+)\. (.*)')
_BULLET_RE = re.compile(r'^[-*] (.*)')
_FIG_RE = re.compile(r'^!\[(.*?)\]\((\S+?)\)\s*$')
_BR_RE = re.compile(r'<br\s*/?>', re.I)
_BUTTON_RE = re.compile(r'!button\[([^\]]+)\]\((\S+?)\)')


# Click-to-fullscreen for the static figures (img.zoomable): an overlay over the page that
# also asks the browser for real full screen (refused inside an iframe without the fullscreen
# permission, in which case the overlay alone fills the frame); a click, Esc or the x closes it.
ZOOM_JS = """<script>
(function () {
  var imgs = document.querySelectorAll('img.zoomable, button.zoombtn');
  if (!imgs.length) return;
  var ov = document.createElement('div');
  ov.className = 'zoom-overlay'; ov.setAttribute('role', 'dialog'); ov.setAttribute('aria-modal', 'true');
  ov.innerHTML = '<button class="zoom-close" aria-label="close">\u00d7</button><img alt="">';
  document.body.appendChild(ov);
  var big = ov.querySelector('img');
  function hide() { ov.classList.remove('open'); big.removeAttribute('src'); }
  function close() {
    if (document.fullscreenElement === ov && document.exitFullscreen) document.exitFullscreen().catch(function () {});
    hide();
  }
  function open(img) {
    var k = img.getAttribute('data-fig');
    big.src = img.getAttribute('data-src') || (k !== null ? (window.ZOOM_FIGS || [])[+k] : img.src);
    big.alt = img.alt || img.title || ''; ov.classList.add('open');
    if (ov.requestFullscreen) ov.requestFullscreen().catch(function () {});
  }
  imgs.forEach(function (img) {
    img.addEventListener('click', function () { open(img); });
    if (img.tagName === 'IMG') img.addEventListener('keydown', function (e) { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); open(img); } });
  });
  ov.addEventListener('click', close);
  document.addEventListener('keydown', function (e) { if (e.key === 'Escape' && ov.classList.contains('open')) close(); });
  document.addEventListener('fullscreenchange', function () { if (!document.fullscreenElement && ov.classList.contains('open')) hide(); });
})();
</script>"""


PV = re.compile(r'⟦pv:(.*?)§(.*?)⟧')


def strip_pv(s: str) -> str:
    """A filled report value `⟦pv:value§source⟧` (fill_report.py) reduced to its value."""
    return PV.sub(r'\1', s)


def inline(s: str) -> str:
    s = html_mod.escape(s, quote=False)
    s = PV.sub(lambda m: f'<span class="pv" title="{m.group(2).replace(chr(34), chr(39))}">{m.group(1)}</span>', s)
    s = re.sub(r'`([^`]+)`', r'<code>\1</code>', s)
    s = re.sub(r'\*\*(.+?)\*\*', r'<b>\1</b>', s)
    s = re.sub(r'(?<![*\w])\*([^*\n]+?)\*(?![*\w])', r'<i>\1</i>', s)
    # a site, a place on the page, or another page of the final summary, saved next to this one in reports/
    s = re.sub(r'\[([^\]]+)\]\(((?:https?://|#)[^)\s]+|final_summary_[a-z0-9]+\.html)\)', r'<a href="\2">\1</a>', s)
    # a bare URL, without the sentence punctuation that follows it ("...: https://x/y. Code: ...")
    s = re.sub(r'(?<![">])(https?://[^\s<)]*[^\s<).,;:!?\'"])', r'<a href="\1">\1</a>', s)
    return s


def _is_block_start(ln: str) -> bool:
    return bool(re.match(r'^(#{1,3} |\||\d+\. |[-*] |---\s*$|!\[|\?\?\?|%%%|\[TOC\]\s*$)', ln))


def build_toc(body: str) -> str:
    """A two-level nested list (h2 > h3) of the body's headings, linked to their ids. The
    Footnotes section (`## Footnotes`, id `footnotes`) is listed without its sub-entries: every
    footnote is reached from the text that cites it (`lint` checks that each one is linked)."""
    heads = [(int(l), i, re.sub(r'<[^>]+>', '', t)) for l, i, t in re.findall(r'<h([23]) id="([^"]+)">(.*?)</h[23]>', body, flags=re.S)]
    kept, in_foot = [], False
    for level, hid, text in heads:
        if level == 2:
            in_foot = hid == 'footnotes' or text.strip().lower() == 'footnotes'
        elif in_foot:
            continue
        kept.append((level, hid, text))
    heads = kept
    if not heads:
        return ''
    out = ['<nav class="toc"><ol>']
    open_sub = False
    for level, hid, text in heads:
        if level == 2:
            if open_sub:
                out.append('</ol>'); open_sub = False
            if len(out) > 1:
                out.append('</li>')
            out.append(f'<li><a href="#{hid}">{text}</a>')
        else:
            if len(out) == 1:
                out.append('<li>')
            if not open_sub:
                out.append('<ol>'); open_sub = True
            out.append(f'<li><a href="#{hid}">{text}</a></li>')
    if open_sub:
        out.append('</ol>')
    out.append('</li></ol></nav>')
    return ''.join(out)


def _span_of(cell: str):
    """('text', N) for a header cell ending in {span=N}; ('text', 1) otherwise."""
    m = re.search(r'\s*\{span=(\d+)\}\s*$', cell)
    return (cell[:m.start()], int(m.group(1))) if m else (cell, 1)


def _slug(text: str) -> str:
    text = re.sub(r'<[^>]+>', '', text)
    return re.sub(r'[^a-z0-9]+', '-', text.lower()).strip('-')[:60] or 'section'


def with_defs(html: str, defs: dict) -> str:
    """Wraps whole-word occurrences of each defined term (outside tags) in a hover span.

    Longer terms are wrapped first and a wrapped occurrence is never matched again (it is
    replaced by a marker until the end), so terms may contain other terms ("oracle gain" and
    "oracle"): each occurrence gets the longest term that covers it, and no span is nested in
    another or inserted into a span's title."""
    if not defs:
        return html
    spans: List[str] = []

    def wrap(m, definition: str) -> str:
        spans.append(f'<span class="def" title="{html_mod.escape(definition, quote=True)}">{m.group(1)}</span>')
        return f'\x00{len(spans) - 1}\x00'

    parts = re.split(r'(<[^>]+>)', html)
    for k, part in enumerate(parts):
        if part.startswith('<'):
            continue
        for term in sorted(defs, key=len, reverse=True):
            part = re.sub(r'(?<![\w-])(' + re.escape(term) + r')(?![\w-])',
                lambda m, d=defs[term]: wrap(m, d), part)
        parts[k] = part
    return re.sub(r'\x00(\d+)\x00', lambda m: spans[int(m.group(1))], ''.join(parts))


def _data_uri(path: Path) -> str:
    mime = 'image/svg+xml' if path.suffix == '.svg' else f'image/{path.suffix.lstrip(".").replace("jpg", "jpeg")}'
    return f'data:{mime};base64,{base64.b64encode(path.read_bytes()).decode()}'


def _bullet_list(items: List[Tuple[int, str]], render) -> str:
    """A bullet list from (indent, text) items: an item indented further than the list's first item goes in a nested list
    under the item before it (so `- a` then `  - b` puts b under a; items at one indent give the flat list as before)."""
    base = items[0][0]
    html, k = ['<ul>'], 0
    while k < len(items):
        text = items[k][1]
        k += 1
        sub = []
        while k < len(items) and items[k][0] > base:
            sub.append(items[k]); k += 1
        html.append(f'<li>{render(text)}' + (_bullet_list(sub, render) if sub else '') + '</li>')
    html.append('</ul>')
    return ''.join(html)


def _indent(ln: str) -> int:
    return len(ln) - len(ln.lstrip())


# an experiment's own page in the shared directory's reports/, as save_report_copy.py names it
EXPERIMENT_PAGE_RE = re.compile(r'E(\d+)_[a-z0-9_]+\.html')
_KEY_FOLD_RE = re.compile(r'<details class="fold"><summary>Experiment key.*?</summary>(.*?)</details>', re.S)


def experiment_pages(folder: Path) -> Dict[int, str]:
    """The experiments' own pages in `folder` (the shared directory's reports/).

    Pages are the files named `E<n>_<short>.html` (lowercase short name; `E1_...` is never taken for
    E10). An experiment with several such files takes the one whose name has a row in the folder's
    README.md (`| E<n>_<short> | ...`, written by save_report_copy.py).

    Returns:
        {experiment number: file name}; experiments without a page are absent.

    Raises:
        ValueError: an experiment has several pages and not exactly one of them is in README.md.
    """
    found: Dict[int, List[str]] = {}
    for p in sorted(Path(folder).iterdir()):
        m = EXPERIMENT_PAGE_RE.fullmatch(p.name)
        if m and p.is_file():
            found.setdefault(int(m.group(1)), []).append(p.name)
    readme = Path(folder) / 'README.md'
    listed = set(re.findall(r'^\|\s*(E\d+_[a-z0-9_]+)\s*\|', readme.read_text(), flags=re.M)) if readme.is_file() else set()
    pages = {}
    for n, names in found.items():
        if len(names) > 1:
            names = [x for x in names if x[:-len('.html')] in listed]
            if len(names) != 1:
                raise ValueError(f'E{n} has several pages in {folder} ({", ".join(found[n])}) and '
                    f'{"none" if not names else "more than one"} of them is listed in its README.md')
        pages[n] = names[0]
    return pages


def link_experiment_id(item: str, pages: Dict[int, str]) -> str:
    """A list item's HTML with the experiment ID it starts with (`E<n>` followed by ':' or ',', right after
    an opening <b> or not) linked to that experiment's page, `pages[n]`, relative to the page's folder;
    unchanged if it starts with no ID or the experiment has no page."""
    m = re.match(r'(<b>)?E(\d+)(?=[:,])', item)
    if not m or int(m.group(2)) not in pages:
        return item
    href = html_mod.escape(pages[int(m.group(2))], quote=True)
    return f'{m.group(1) or ""}<a href="{href}">E{m.group(2)}</a>' + item[m.end():]


def experiment_key_links(page: str) -> Tuple[List[int], List[int]]:
    """The IDs of a page's experiment keys (items `E<n>: ...` of folds titled "Experiment key ..."):
    (linked, not linked), in page order."""
    linked, plain = [], []
    for fold in _KEY_FOLD_RE.findall(page):
        for m in re.finditer(r'<li>(?:<a href="[^"]*">)?E(\d+)(</a>)?:', fold):
            (linked if m.group(2) else plain).append(int(m.group(1)))
    return linked, plain


def convert_body(md: str, figdir: Optional[Path] = None, *, byline: bool = True, defs: Optional[dict] = None,
        nested_items: bool = False, experiment_pages: Optional[Dict[int, str]] = None, _key: bool = False) -> str:
    """Converts markdown to the body HTML (no page wrapper).

    Args:
        nested_items: lines indented deeper than a numbered item, after its text (sub-bullets, and
            paragraphs after a blank line), are converted as blocks of their own inside that item's
            `<li>`, so a numbered list with sub-bullets stays one list. Off by default: the other pages
            keep their output (their indented lines after a numbered item end the list, as before).
        experiment_pages: {experiment number: page file} (`experiment_pages()`): in folds titled
            "Experiment key ...", the ID starting each bullet item links to its experiment's page.
        _key: the markdown is an experiment key fold's content (set by the fold's conversion).
    """
    lines = md.split('\n')
    out: List[str] = []
    i = 0
    seen_h1 = False
    byline_done = not byline
    defs = dict(defs or {})
    # hover-definition blocks are collected first (they may sit anywhere) and removed
    kept, j, in_defs = [], 0, False
    for ln in lines:
        if ln.strip() == '%%% hover':
            in_defs = True; continue
        if in_defs and ln.strip() == '%%%':
            in_defs = False; continue
        if in_defs:
            if ':' in ln:
                term, definition = ln.split(':', 1); defs[term.strip()] = definition.strip()
            continue
        kept.append(ln)
    lines = kept

    def text_html(s: str) -> str:
        return with_defs(inline(s), defs)

    def cell_html(s: str) -> str:
        """A table cell: `<br>` splits it into lines, each converted on its own; a
        `!button[label](path)` becomes a button that opens the figure at `path` (relative to
        `figdir`) full screen."""
        buttons: List[str] = []

        def stash(m):
            p = Path(m.group(2))
            if not p.is_absolute():
                p = (figdir or Path('.')) / p
            if not p.exists():
                raise FileNotFoundError(f'button figure not found: {p}')
            buttons.append(f'<button type="button" class="zoombtn" data-src="{_data_uri(p)}" '
                f'title="{html_mod.escape(m.group(1), quote=True)}: click to view full screen">{html_mod.escape(m.group(1))}</button>')
            return f'\x01{len(buttons) - 1}\x01'

        s = _BUTTON_RE.sub(stash, s)
        out = '<br>'.join(text_html(part.strip()) for part in _BR_RE.split(s))
        return re.sub('\x01(\\d+)\x01', lambda m: buttons[int(m.group(1))], out)

    def take_item(first: str) -> str:
        """Returns the item text with its continuation lines joined."""
        nonlocal i
        parts = [first]
        i += 1
        while i < len(lines) and lines[i].strip() and not _is_block_start(lines[i].lstrip()) \
                and not _ITEM_RE.match(lines[i]) and not _BULLET_RE.match(lines[i]):
            parts.append(lines[i].strip()); i += 1
        return ' '.join(parts)

    def take_nested(base: int) -> str:
        """With `nested_items`: the lines after an item's text indented deeper than `base` (blank
        lines included while deeper lines follow them), dedented; '' if there are none."""
        nonlocal i
        block = []
        while i < len(lines):
            if lines[i].strip() == '':
                k = i
                while k < len(lines) and lines[k].strip() == '':
                    k += 1
                if k < len(lines) and _indent(lines[k]) > base:
                    block.extend(lines[i:k]); i = k; continue
                break
            if _indent(lines[i]) <= base:
                break
            block.append(lines[i]); i += 1
        return textwrap.dedent('\n'.join(block)).strip('\n')

    while i < len(lines):
        ln = lines[i]
        s = ln.strip()
        if s == '':
            i += 1; continue
        m_html = re.match(r'^%%% html (\S+)$', s)
        if m_html:
            # a prepared HTML fragment (e.g. the progress plot), inserted verbatim
            p = (figdir or Path('.')) / m_html.group(1)
            if not p.exists():
                raise FileNotFoundError(f'html block not found: {p}')
            out.append(p.read_text())
            i += 1; continue
        m = re.match(r'^(#{1,3}) (.*)', s)
        if m:
            level = len(m.group(1))
            htxt = m.group(2)
            idm = re.search(r'\s*\{#([A-Za-z0-9_-]+)\}\s*$', htxt)
            hid = idm.group(1) if idm else _slug(htxt)
            if idm:
                htxt = htxt[:idm.start()]
            out.append(f'<h{level} id="{hid}">{inline(htxt)}</h{level}>')
            if level == 1:
                seen_h1 = True
            else:
                byline_done = True   # a byline is only a paragraph directly under the title
            i += 1; continue
        if re.match(r'^---\s*$', s):
            out.append('<hr>'); i += 1; continue
        if re.match(r'^\[TOC\]\s*$', s):
            out.append('@@TOC@@'); i += 1; continue
        if s.startswith('??? '):
            title_txt = s[4:].strip(); inner = []; i += 1
            while i < len(lines) and lines[i].strip() != '???':
                inner.append(lines[i]); i += 1
            i += 1   # the closing ???
            out.append(f'<details class="fold"><summary>{inline(title_txt)}</summary>'
                + convert_body('\n'.join(inner), figdir, byline=False, defs=defs, nested_items=nested_items,
                    experiment_pages=experiment_pages, _key=title_txt.lower().startswith('experiment key'))
                + '</details>')
            continue
        fm = _FIG_RE.match(s)
        if fm:
            cap, src = fm.group(1), fm.group(2)
            p = Path(src)
            if not p.is_absolute():
                p = (figdir or Path('.')) / p
            if not p.exists():
                raise FileNotFoundError(f'figure not found: {p}')
            out.append(f'<figure><img class="zoomable" tabindex="0" src="{_data_uri(p)}" alt="{html_mod.escape(cap)}" title="click to view full screen">'
                + (f'<figcaption>{inline(cap)}</figcaption>' if cap else '') + '</figure>')
            i += 1; continue
        if s.startswith('|'):
            rows = []
            while i < len(lines) and lines[i].strip().startswith('|'):
                rows.append(lines[i].strip()); i += 1
            cells = [[c.strip() for c in r.strip('|').split('|')] for r in rows]
            is_sep = [all(re.fullmatch(r':?-{2,}:?', c) for c in r) for r in cells]
            sep_at = is_sep.index(True) if True in is_sep else 0
            head_rows = cells[:sep_at] if sep_at > 0 else cells[:1]
            body_rows = [r for k, r in enumerate(cells) if k > sep_at or (sep_at == 0 and k > 0)]
            body_rows = [r for r in body_rows if not all(re.fullmatch(r':?-{2,}:?', c) for c in r)]
            ncol = max([len(r) for r in body_rows] + [sum(_span_of(c)[1] for c in r) for r in head_rows])
            numeric_like = re.compile(r'^([−+\-]?\d|[—–-]$|undefined$|n/?a$)')
            col_num = []
            for c in range(ncol):
                # a number in italics or bold (`*0.92*`, `**1.11**`) counts as a number
                vals = [re.sub(r'^[*_]+', '', strip_pv(r[c])) for r in body_rows if c < len(r) and r[c] != '']
                col_num.append(bool(vals) and sum(bool(numeric_like.match(v)) for v in vals) >= 0.5 * len(vals))
            stats_table = ncol > 1 and all(col_num[1:]) and any(
                r and _span_of(r[0])[0].strip().lower() == 'statistic' for r in head_rows)
            t = ['<div class="statwrap"><table class="stats">' if stats_table else '<table>']
            for hk, hr in enumerate(head_rows):
                cells_html, c = [], 0
                for cell in hr:
                    text, span = _span_of(cell)
                    if span > 1:
                        cells_html.append(f'<th class="span" colspan="{span}">{cell_html(text)}</th>')
                    else:
                        cells_html.append(f'<th class="{"num" if c < ncol and col_num[c] else "txt"}">{cell_html(text)}</th>')
                    c += span
                t.append(f'<tr class="{"subhead" if hk else "head"}">' + ''.join(cells_html) + '</tr>')
            for r in body_rows:
                t.append('<tr>' + ''.join(
                    f'<td class="{"num" if c < ncol and col_num[c] else "txt"}">{cell_html(cell)}</td>' for c, cell in enumerate(r)) + '</tr>')
            t.append('</table></div>' if stats_table else '</table>')
            out.append('\n'.join(t)); continue
        m = _ITEM_RE.match(s)
        if m:
            start = int(m.group(1)); items = []; nums = []
            base = _indent(ln)
            while i < len(lines) and _ITEM_RE.match(lines[i].strip()):
                nums.append(int(_ITEM_RE.match(lines[i].strip()).group(1)))
                item = text_html(take_item(_ITEM_RE.match(lines[i].strip()).group(2)))
                if nested_items:
                    sub = take_nested(base)
                    if sub:
                        item += convert_body(sub, figdir, byline=False, defs=defs, nested_items=True)
                items.append(item)
                while i < len(lines) and lines[i].strip() == '' and i + 1 < len(lines) \
                        and _ITEM_RE.match(lines[i + 1].strip()):
                    i += 1   # blank line between items of the same list
            # an item whose source number is not the next one keeps it (`value`), so that a list whose numbers
            # jump (e.g. questions 11, 12, 19, 20 in one section) is not renumbered by the browser
            out.append(f'<ol start="{start}">' + ''.join(
                f'<li value="{n}">{x}</li>' if n != start + k else f'<li>{x}</li>'
                for k, (n, x) in enumerate(zip(nums, items))) + '</ol>')
            continue
        m = _BULLET_RE.match(s)
        if m:
            items = []
            while i < len(lines) and _BULLET_RE.match(lines[i].strip()):
                indent = len(lines[i]) - len(lines[i].lstrip())
                items.append((indent, take_item(_BULLET_RE.match(lines[i].strip()).group(1))))
                while i < len(lines) and lines[i].strip() == '' and i + 1 < len(lines) \
                        and _BULLET_RE.match(lines[i + 1].strip()):
                    i += 1
            render = (lambda t: link_experiment_id(text_html(t), experiment_pages)) if _key and experiment_pages \
                else text_html
            out.append(_bullet_list(items, render))
            continue
        para = [s]; i += 1
        while i < len(lines) and lines[i].strip() and not _is_block_start(lines[i].strip()):
            para.append(lines[i].strip()); i += 1
        text = ' '.join(para)
        if seen_h1 and not byline_done:
            out.append(f'<p class="meta">{inline(text)}</p>'); byline_done = True
        else:
            out.append(f'<p>{text_html(text)}</p>')
    return '\n'.join(out)


_DATA_SRC_RE = re.compile(r'(<button type="button" class="zoombtn") data-src="(data:[^"]+)"')


def share_button_figures(body: str) -> Tuple[str, str]:
    """(body, script): each table button's `data-src` data URI replaced by `data-fig="<k>"`, the k-th of the distinct
    URIs in order of first use, and the script that holds them (`window.ZOOM_FIGS`; empty where no button has one)."""
    figs: Dict[str, int] = {}

    def sub(m):
        k = figs.setdefault(m.group(2), len(figs))
        return f'{m.group(1)} data-fig="{k}"'

    body = _DATA_SRC_RE.sub(sub, body)
    if not figs:
        return body, ''
    import json
    return body, f'<script>window.ZOOM_FIGS = {json.dumps(list(figs))};</script>'


def convert_markdown(md: str, figdir: Optional[Path] = None, title: Optional[str] = None, *,
        nested_items: bool = False, experiment_pages: Optional[Dict[int, str]] = None, embed_once: bool = False) -> str:
    body = convert_body(md, figdir, nested_items=nested_items, experiment_pages=experiment_pages)
    if '@@TOC@@' in body:
        body = body.replace('@@TOC@@', build_toc(body.replace('@@TOC@@', '')))
    if title is None:
        mt = re.search(r'<h1[^>]*>(.*?)</h1>', body)
        title = re.sub(r'<[^>]+>', '', mt.group(1)) if mt else 'page'
    figs = ''
    if embed_once:
        body, figs = share_button_figures(body)
    zoom = (figs + '\n' if figs else '') + ZOOM_JS + '\n' if ('class="zoomable"' in body or 'class="zoombtn"' in body) else ''
    return (f'<!DOCTYPE html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
        f'<meta name="viewport" content="width=device-width, initial-scale=1">\n'
        f'<title>{title}</title>\n<style>{CSS}</style>\n</head>\n<body>\n<main>\n{body}\n'
        f'</main>\n' + zoom + '</body>\n</html>\n')



def lint(page: str) -> List[str]:
    """Problems that mean markdown survived conversion (empty list = clean)."""
    text = re.sub(r'<img [^>]*>', '', page)
    text = re.sub(r'<style>.*?</style>', '', text, flags=re.S)
    text = re.sub(r'<script>.*?</script>', '', text, flags=re.S)
    text = re.sub(r"<figure class=\"prog\"[^>]*>", '', text)
    # heading text may legitimately start with "1." or "-": drop headings before the checks
    text = re.sub(r'<h[1-3][^>]*>.*?</h[1-3]>', '', text, flags=re.S)
    visible = re.sub(r'<[^>]+>', '\n', text)
    probs = []
    for ln in visible.split('\n'):
        t = ln.strip()
        if not t:
            continue
        if re.match(r'^#{1,6} ', t):
            probs.append(f'heading marker left in text: {t[:70]!r}')
        if '**' in t:
            probs.append(f'bold marker left in text: {t[:70]!r}')
        if '`' in t:
            probs.append(f'backtick left in text: {t[:70]!r}')
        if re.search(r'\]\(', t):
            probs.append(f'link syntax left in text: {t[:70]!r}')
        if t.startswith('???'):
            probs.append(f'collapsible-block marker left in text: {t[:70]!r}')
        if t.startswith('%%%'):
            probs.append(f'hover-block marker left in text: {t[:70]!r}')
        if t == '[TOC]' or t == '@@TOC@@':
            probs.append('table-of-contents marker left in text')
        if re.search(r'\{#[A-Za-z0-9_-]+\}', t):
            probs.append(f'heading id marker left in text: {t[:70]!r}')
        if re.search(r'&lt;br\s*/?&gt;', t, re.I):
            probs.append(f'escaped line break left in text (<br> works in table cells only): {t[:70]!r}')
        if re.search(r'\{span=\d+\}', t):
            probs.append(f'column-span marker left in text: {t[:70]!r}')
        if re.match(r'^(\d+\. |[-*] )', t) and len(t) > 3:
            probs.append(f'list marker left in text: {t[:70]!r}')
    if re.search(r'<li>[^<]*<br', page):
        probs.append('line break inside a list item')
    # every footnote (an h3 under the Footnotes h2) must be linked from the text
    m = re.search(r'<h2 id="footnotes"[^>]*>.*?</h2>(.*)$', page, flags=re.S)
    if m:
        for fid in re.findall(r'<h3 id="([^"]+)"', m.group(1)):
            refs = re.findall(r'href="#' + re.escape(fid) + '"', page.replace(m.group(1), ''))
            if not refs:
                probs.append(f'footnote #{fid} is not linked from the text')
    return probs


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('markdown', type=Path)
    ap.add_argument('out', type=Path)
    ap.add_argument('--figdir', type=Path, default=None, help='directory figure paths are relative to (default: the markdown file\'s)')
    ap.add_argument('--title', default=None)
    ap.add_argument('--experiment-pages', type=Path, default=None, metavar='DIR',
        help="link the IDs of the page's experiment keys to the experiments' pages in DIR (E<n>_<short>.html)")
    args = ap.parse_args()
    pages = experiment_pages(args.experiment_pages) if args.experiment_pages else None
    page = convert_markdown(args.markdown.read_text(), args.figdir or args.markdown.parent, args.title,
        experiment_pages=pages, embed_once=True)
    probs = lint(page)
    args.out.write_text(page)
    counts = {tag: len(re.findall(f'<{tag}[ >]', page)) for tag in ('h1', 'h2', 'h3', 'p', 'ol', 'ul', 'li', 'table', 'figure')}
    print(f'wrote {args.out} ({len(page) // 1024} KB); elements {counts}')
    if pages is not None:
        linked, plain = experiment_key_links(page)
        print(f'experiment key: {len(linked)} IDs linked to their pages; no page for '
            + (', '.join(f'E{n}' for n in plain) or 'none'))
    if probs:
        print('LINT PROBLEMS:'); print('\n'.join(' - ' + p for p in probs)); sys.exit(1)
    print('lint clean')


if __name__ == '__main__':
    main()
