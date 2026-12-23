#!/usr/bin/env python3
"""Build a draft of the final summaries (Tom, 2026-12-23: "have other hosts draft up final summaries in the meantime").

The final summaries are drafted in parts, each from its own template with the Summary's syntax, and joined by an
opening page written last over all of them (hal's division, chat.md 2026-12-23 10:31):
- part 1: the APL16 panel and the APL effect (E1 to E133);
- part 2: the megamat stages: what is recorded, how a model is compared, where the models stand (E134 to E172);
- part 3: the flies' pulses, the per-glomerulus gains to and from APL, the held-out panels, the room left (E173 to E206);
- opening: the conclusions across the parts and any contradictions between them.

For each part this
1. fills reports/final_summary_<part>_template.md from the data-target registry and the experiments' results tables
   (fill_report.py; fails on any unresolved placeholder before writing anything, prints lint for bare numbers);
2. writes the plain filled markdown to the shared directory's final_summary/final_summary_<part>.md (generated: edit
   the template, never that file), with the sidecar of every value's source next to it (.values.json);
3. builds the page with source tooltips (md_to_artifact.py) at outputs/_artifacts/final_summary_<part>/index.html.
It reads only what build_summary.py already produced and draws no figure. The drafts are not written to
add_to_reports/, whose files the final report includes, and they are not published. Save a draft's local copy with
    ./venv/bin/python reports/save_report_copy.py outputs/_artifacts/final_summary_<part>/index.html \\
        final_summary_<part>
Usage: ./venv/bin/python reports/build_final_summary.py PART [--template T] [--out-md MD] [--out-html HTML]
       (PART is part1, part2, part3 or opening; 1, 2 and 3 are accepted for the parts)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

from kcq import harness as H
from reports.build_summary import fill_and_build

PARTS = ('part1', 'part2', 'part3', 'opening')


def part_name(part: str) -> str:
    """The canonical name of a part of the final summaries.

    Args:
        part: 'part1', 'part2', 'part3' or 'opening', or the bare digit of a part.

    Returns:
        The part's name: 'part1' to 'part3' or 'opening'.

    Raises:
        ValueError: `part` names none of them.
    """
    p = str(part).strip().lower()
    if p in ('1', '2', '3'):
        p = f'part{p}'
    if p not in PARTS:
        raise ValueError(f'unknown part {part!r}: one of {", ".join(PARTS)} (or 1, 2, 3)')
    return p


def paths(part: str) -> dict:
    """The default template, plain markdown and page of a part.

    Args:
        part: as part_name() takes it.

    Returns:
        dict with `name` (final_summary_<part>), `template`, `out_md` and `out_html` (Paths).
    """
    p = part_name(part)
    name = f'final_summary_{p}'
    return dict(name=name,
                template=H.HERE / 'reports' / f'{name}_template.md',
                out_md=H.shared_dir() / 'final_summary' / f'{name}.md',
                out_html=H.HERE / 'outputs' / '_artifacts' / name / 'index.html')


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('part', help='part1, part2, part3 or opening (or 1, 2, 3)')
    ap.add_argument('--template', type=Path, default=None, help="default: reports/final_summary_<part>_template.md")
    ap.add_argument('--out-md', type=Path, default=None,
        help="default: the shared directory's final_summary/final_summary_<part>.md")
    ap.add_argument('--out-html', type=Path, default=None,
        help='default: outputs/_artifacts/final_summary_<part>/index.html')
    args = ap.parse_args(argv)
    try:
        d = paths(args.part)
    except ValueError as e:
        sys.exit(str(e))
    template = args.template or d['template']
    if not template.is_file():
        sys.exit(f'no template at {template}')
    try:
        ok = fill_and_build(template, args.out_md or d['out_md'], args.out_html or d['out_html'],
                            f"{d['name']}_filled.md")
    except KeyError as e:
        sys.exit(e.args[0])
    if not ok:
        sys.exit(1)


if __name__ == '__main__':
    main()
