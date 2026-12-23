"""Fetches the field papers that `python -m kcq.search` indexes, and turns them into markdown.

    ./venv/bin/python -m data_prep.fetch_papers            # what is new in the list, or was refused before
    ./venv/bin/python -m data_prep.fetch_papers --remake   # the markdown again from the copies on hand

The list is data_prep/field_papers.csv: the papers that the thesis and the queue's text cite, and the lab's own. For
each DOI it asks Europe PMC for the title, authors and licence, then takes the full text from Europe PMC's open-access
set or PubMed Central's text-mining service (BioC, which adds the author manuscripts), or from a PDF the lab holds:
those in HELD, and any put in data/papers/given/, matched to the list by the DOI or the title on its first pages.
Nothing else is tried (bioRxiv refuses scripts): a paper with no such copy is listed as missing. Only DOIs and PMC IDs
are sent.

Written to the shared directory's data/papers/ (copyrighted text, for use in the lab only, never in this repository):
source/<name>.xml, .json or .pdf, text/<name>.md, catalog.csv (every paper of the list, with where its text came from)
and missing.md (those without one).
"""
import argparse
import csv
import html
import json
import re
import shutil
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Dict, List, Tuple

from kcq import papers as P
from kcq import search_index as I

LIST = Path(__file__).with_name('field_papers.csv')
EUROPE_PMC = 'https://www.ebi.ac.uk/europepmc/webservices/rest'
BIOC = 'https://www.ncbi.nlm.nih.gov/research/bionlp/RESTful/pmcoa.cgi/BioC_json/{}/unicode'
# PDFs on the NAS, relative to the shared directory
HELD = {
    '10.1016/j.cub.2022.08.025': 'data/zocchi_plus_supplement.pdf',
    'thesis:oconnell-2026': '../oconnell_thomas_2026_thesis_2026-08-31.pdf',
}
CATALOG = ('doi', 'title', 'authors', 'year', 'journal', 'pmcid', 'license', 'cited_in', 'hold', 'from', 'name', 'words')


def get(url: str, tries: int = 3) -> Tuple[int, bytes]:
    """Status and content; 0 if the server could not be reached."""
    for n in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.status, r.read()
        except urllib.error.HTTPError as e:
            if e.code not in (429, 502, 503):
                return e.code, b''
        except OSError:
            pass
        time.sleep(3 * (n + 1))
    return 0, b''


def metadata(doi: str) -> Dict[str, str]:
    q = urllib.parse.urlencode(dict(query=f'DOI:"{doi}"', format='json', resultType='core', pageSize=5))
    status, data = get(f'{EUROPE_PMC}/search?{q}')
    found = json.loads(data)['resultList']['result'] if status == 200 else []
    x = next((x for x in found if (x.get('doi') or '').lower() == doi.lower()), None)
    if x is None:
        return {}
    publisher = (x.get('bookOrReportDetails') or {}).get('publisher', '')
    return dict(title=re.sub(r'<[^>]+>', '', html.unescape(x.get('title', ''))).rstrip('.'), authors=x.get('authorString', '').rstrip('.'),
                year=x.get('pubYear', ''), pmcid=x.get('pmcid', ''), license=x.get('license', ''),
                journal=(x.get('journalInfo') or {}).get('journal', {}).get('title', '') or publisher)


def given_pdfs(folder: Path, wanted: List[Dict[str, str]]) -> Dict[str, Path]:
    """DOI to PDF, for the PDFs put in `folder`; prints those that match no paper of the list."""
    def plain(s: str) -> str:
        return ' '.join(re.findall(r'[a-z0-9]+', s.lower()))

    out = {}
    for pdf in sorted(folder.glob('*.pdf')):
        text = P.pdf_text(pdf, last_page=3)
        squeezed, words = re.sub(r'\s+', '', text).lower(), plain(text)
        doi = next((r['doi'] for r in wanted if r['doi'].lower() in squeezed and plain(r['title'])[:40] in words), None)
        doi = doi or next((r['doi'] for r in wanted if len(r['title']) > 30 and plain(r['title']) in words), None)
        doi = doi or next((r['doi'] for r in wanted if r['doi'].replace('/', '_').lower() == pdf.stem.lower()), None)
        if doi:
            out[doi] = pdf
        else:
            print(f'{pdf.name}: matches no paper of {LIST.name}; add its DOI there, or name the file by its DOI (/ as _)')
    return out


def slug(meta: Dict[str, str], doi: str) -> str:
    who = re.sub(r'[^a-z]', '', P.short_citation(meta).split(' ')[0].lower()) or 'paper'
    words = [w for w in re.findall(r'[a-z0-9]+', meta.get('title', '').lower()) if len(w) > 3][:4]
    return '_'.join([who, str(meta.get('year', '')), *words]) + '_' + re.sub(r'[^a-z0-9]', '', doi.lower())[-6:]


def fetch(row: Dict[str, str], shared: Path, held: Dict[str, Path]) -> Dict[str, str]:
    """One paper: its catalog row, its source copy and its markdown."""
    root, doi = shared / P.PAPERS_DIR, row['doi']
    meta = dict(row)
    if not doi.startswith('thesis:'):
        found = metadata(doi)
        meta.update({k: v for k, v in found.items() if v})
    meta['name'] = slug(meta, doi)
    if row.get('hold'):
        for f in (*(root / 'source').glob(f'{meta["name"]}.*'), root / 'text' / f'{meta["name"]}.md'):
            f.unlink(missing_ok=True)
        return {**meta, 'from': ''}
    text, origin = '', ''
    if doi in held:
        src = root / 'source' / f'{meta["name"]}.pdf'
        if not src.exists():
            shutil.copyfile(held[doi], src)
        text, origin = P.pdf_markdown(src), 'a PDF the lab holds'
    elif meta.get('pmcid'):
        for ext, url, make, where in (
                ('xml', f'{EUROPE_PMC}/{meta["pmcid"]}/fullTextXML', P.jats_markdown, 'Europe PMC, open access'),
                ('json', BIOC.format(meta['pmcid']), P.bioc_markdown, 'PubMed Central, text-mining service')):
            src = root / 'source' / f'{meta["name"]}.{ext}'
            if not src.exists():
                status, data = get(url)
                # the BioC service answers 200 with "[Error] : No result can be found" for a paper it does not have
                if status != 200 or not data.startswith((b'<', b'[{', b'{')):
                    continue
                src.write_bytes(data)
            text = make(src.read_bytes())
            if len(text.split()) > 800:
                origin = where
                break
            text = ''
    meta['from'] = origin
    if text:
        (root / 'text' / f'{meta["name"]}.md').write_text(P.front_matter(meta) + text)
        meta['words'] = len(text.split())
    return meta


def write_catalog(rows: List[Dict[str, str]], root: Path) -> None:
    with open(root / 'catalog.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, CATALOG, extrasaction='ignore', restval='')
        w.writeheader()
        w.writerows(rows)
    gone = [r for r in rows if not r.get('from')]
    held = [r for r in gone if r.get('hold')]
    line = '- {title} ({who}{journal}). https://doi.org/{doi} [cited in: {cited_in}]'
    text = ['# Papers with no full text in the search', '',
            'To add one, put a PDF that the lab may use in data/papers/given/ (any file name) and run '
            './venv/bin/python -m data_prep.fetch_papers.', '', '## No open copy found', '']
    for part, rs in ((None, [r for r in gone if not r.get('hold')]), ('\n## Left out on purpose\n', held)):
        text += [part] if part else []
        for r in sorted(rs, key=lambda r: ('queue' not in r['cited_in'], r.get('title', ''))):
            s = line.format(**{**r, 'who': P.short_citation(r), 'journal': f', {r["journal"]}' if r.get('journal') else ''})
            text.append(s + (f' Left out: {r["hold"]}' if r.get('hold') else ''))
    (root / 'missing.md').write_text('\n'.join(text) + '\n')


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--remake', action='store_true', help='make every markdown file again')
    a = ap.parse_args()
    shared = I.shared_dir()
    root = shared / P.PAPERS_DIR
    for d in ('source', 'text', 'given'):
        (root / d).mkdir(parents=True, exist_ok=True)
    with open(LIST) as f:
        wanted = list(csv.DictReader(f))
    held = {doi: shared / path for doi, path in HELD.items()}
    held.update(given_pdfs(root / 'given', wanted))
    old = {}
    if (root / 'catalog.csv').exists() and not a.remake:
        with open(root / 'catalog.csv') as f:
            old = {r['doi']: r for r in csv.DictReader(f)}
    keep = {d for d, r in old.items() if r['from'] and (root / 'text' / f'{r["name"]}.md').exists()}
    todo = [r for r in wanted if r['doi'] not in keep or r.get('hold')]
    with ThreadPoolExecutor(12) as pool:
        new = {r['doi']: r for r in pool.map(lambda r: fetch(r, shared, held), todo)}
    rows = [new.get(r['doi']) or old[r['doi']] for r in wanted]
    write_catalog(rows, root)
    have = [r for r in rows if r.get('from')]
    print(f'{len(have)} of {len(rows)} papers have full text ({sum(int(r["words"]) for r in have)} words); '
          f'{sum(bool(r.get("hold")) for r in rows)} left out on purpose; the rest are in {root / "missing.md"}')


if __name__ == '__main__':
    main()
