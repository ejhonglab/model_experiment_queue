"""Tests for reports/build_final_summary.py (the drafts of the final summaries)."""
import re
from pathlib import Path

import pytest

from reports import build_final_summary as B
from reports.md_to_artifact import inline


@pytest.mark.parametrize('arg, want', [('1', 'part1'), ('part2', 'part2'), (' 3 ', 'part3'), ('Opening', 'opening')])
def test_part_name(arg, want):
    assert B.part_name(arg) == want


@pytest.mark.parametrize('arg', ['4', 'part0', 'summary', ''])
def test_part_name_refuses(arg):
    with pytest.raises(ValueError):
        B.part_name(arg)


def test_paths_stay_out_of_add_to_reports():
    d = B.paths('2')
    assert d['name'] == 'final_summary_part2'
    assert d['template'].name == 'final_summary_part2_template.md'
    assert d['out_md'].name == 'final_summary_part2.md' and d['out_md'].parent.name == 'final_summary'
    assert 'add_to_reports' not in d['out_md'].parts
    assert d['out_html'].parts[-2:] == ('final_summary_part2', 'index.html')


def test_missing_template_exits(tmp_path):
    with pytest.raises(SystemExit) as e:
        B.main(['part1', '--template', str(tmp_path / 'none.md')])
    assert 'no template' in str(e.value)


def test_builds_a_small_template(tmp_path):
    t = tmp_path / 't.md'
    t.write_text('# A draft\n\nGenerated {{meta:generated}}.\n\nNo numbers here.\n')
    out_md = tmp_path / 'out' / 'final_summary_part2.md'
    out_html = tmp_path / 'html' / 'index.html'
    B.main(['2', '--template', str(t), '--out-md', str(out_md), '--out-html', str(out_html)])
    assert out_md.is_file() and out_md.with_suffix('.values.json').is_file()
    assert out_html.is_file() and 'A draft' in out_html.read_text()


def test_the_pages_link_to_each_other():
    """Each page names the others by the file names that save_report_copy.py gives them, and the page builder makes
    those links; another relative link stays text."""
    links = {p: set(re.findall(r'\]\((final_summary_\w+\.html)\)', B.paths(p)['template'].read_text())) for p in B.PARTS}
    parts = {f'final_summary_{p}.html' for p in B.PARTS[:3]}
    assert links['opening'] == parts
    assert all('final_summary_opening.html' in links[p] and links[p] <= parts | {'final_summary_opening.html'}
               for p in B.PARTS[:3])
    assert inline('[**Part 1.**](final_summary_part1.html)') == '<a href="final_summary_part1.html"><b>Part 1.</b></a>'
    assert '<a' not in inline('[x](other.html)')
