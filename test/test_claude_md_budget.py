"""CLAUDE.md stays small and its pointers stay true (CLAUDE.md, "About this file and docs/")."""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BUDGET = 60_000  # characters

# Section names that code, hooks and planning briefs cite as `CLAUDE.md, "<name>"`. Each stays in CLAUDE.md, as a
# heading or as a pointer to where its text went.
CITED = [
    'Gotchas', 'Model provenance', 'Code changes', 'Shared directory on tensor', 'Permissions by model and effort',
    'Session names', 'Report copies', 'Report artifact', 'Summary reports', 'Connectome data',
    'File and folder names', 'The main goal for new experiments', 'Naming and choosing experiments',
]


def _claude_md():
    return (ROOT / 'CLAUDE.md').read_text()


def test_claude_md_within_budget():
    n = len(_claude_md())
    assert n <= BUDGET, (
        f'CLAUDE.md is {n:,} characters, over its budget of {BUDGET:,}: put history and rulings in docs/decisions.md '
        'and the details of single tasks in the docs/ file they belong to (CLAUDE.md, "About this file and docs/")')


def test_docs_named_in_claude_md_exist():
    names = set(re.findall(r'docs/[a-z0-9_]+\.md', _claude_md()))
    assert names
    missing = sorted(n for n in names if not (ROOT / n).is_file())
    assert not missing, missing


def test_cited_section_names_still_in_claude_md():
    text = _claude_md()
    missing = [c for c in CITED if c not in text]
    assert not missing, missing


def test_canonical_names_match_the_report_list():
    """Every experiment in the report's list has a canonical name in docs/summary_reports.md, and only those do."""
    report = (ROOT / 'reports' / 'apl_orn_to_kc_remapping_report.md').read_text()
    listed = set(re.findall(r'^\s*\d+\. \*\*(E\d+)\b', report, re.M))
    named = set(re.findall(r'^\| (E\d+) \|', (ROOT / 'docs' / 'summary_reports.md').read_text(), re.M))
    by_number = lambda ids: sorted(ids, key=lambda e: int(e[1:]))  # noqa: E731
    assert listed, 'no experiments found in the report list'
    assert not listed - named, f'in the report list without a canonical name: {by_number(listed - named)}'
    assert not named - listed, f'with a canonical name but not in the report list: {by_number(named - listed)}'
