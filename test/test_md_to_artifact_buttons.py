"""reports/md_to_artifact.py's table buttons: each distinct figure embedded once with `embed_once` (the command line's),
and as before without it (the library's default, which yang_summary.py's own script reads)."""
import re
import subprocess
import sys

from reports import md_to_artifact as M


def _page(tmp_path, embed_once):
    for name, colour in (('a', b'\x89PNG a'), ('b', b'\x89PNG b')):
        (tmp_path / f'{name}.png').write_bytes(colour)
    md = '\n'.join([
        '# Page', '',
        '| model | APL16 distance matrices |',
        '|---|---|',
        '| one | !button[matrices](a.png) |',
        '| two | !button[matrices](b.png) !button[again](a.png) |',
        '| three | !button[matrices](a.png) |',
    ])
    return M.convert_markdown(md, tmp_path, embed_once=embed_once)


def test_embed_once(tmp_path):
    page = _page(tmp_path, True)
    assert 'data-src=' not in page
    assert re.findall(r'data-fig="(\d+)"', page) == ['0', '1', '0', '0']
    figs = re.search(r'<script>window.ZOOM_FIGS = (\[.*?\]);</script>', page)
    assert figs
    import json
    uris = json.loads(figs.group(1))
    assert len(uris) == 2 and all(u.startswith('data:image/png;base64,') for u in uris)
    assert page.count(uris[0]) == 1
    assert page.index('window.ZOOM_FIGS') < page.index("getAttribute('data-fig')")
    assert not M.lint(page)


def test_default_keeps_data_src(tmp_path):
    page = _page(tmp_path, False)
    assert 'ZOOM_FIGS =' not in page and 'data-fig=' not in page
    assert len(re.findall(r'data-src="data:image/png;base64,', page)) == 4


def test_command_line_embeds_once(tmp_path):
    (tmp_path / 'a.png').write_bytes(b'\x89PNG a')
    md = tmp_path / 'note.md'
    md.write_text('# Note\n\n| x | y |\n|---|---|\n| 1 | !button[m](a.png) |\n| 2 | !button[m](a.png) |\n')
    out = tmp_path / 'page.html'
    r = subprocess.run([sys.executable, str(M.__file__), str(md), str(out)], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    page = out.read_text()
    assert page.count('data:image/png;base64,') == 1 and page.count('data-fig="0"') == 2
