#!/usr/bin/env python3
"""Build the "Short" page, the Summary condensed into about a five minute read, from its template
(reports/short_template.md).

Written at Tom's request on 2026-11-30 and rebuilt only on request (hosts do not keep it current at each completion,
unlike the Summary). It is built as the other digest pages are (build_summary.page_main: the same template syntax and
steps, reading only what build_summary.py already produced), to the shared directory's add_to_reports/short.md
(generated: edit the template, never that file) with its sidecar short.values.json, and the page
outputs/_artifacts/short/index.html, after drawing the APL16 distance-matrix figures its tables' buttons open
(reports/stage_matrices.py). Then save the copy the queue monitor shows (Report tab, "Short"; not published as
an artifact):
    ./venv/bin/python reports/save_report_copy.py outputs/_artifacts/short/index.html short --current current-short.html
Usage: ./venv/bin/python reports/build_short.py [--template T] [--out-md MD] [--out-html HTML]
"""
from __future__ import annotations

from kcq import harness as H
from reports.build_summary import page_main
from reports.stage_matrices import make_figures

NAME = 'short'

if __name__ == '__main__':
    # the APL16 distance-matrix figures its buttons open (reports/stage_matrices.py), drawn before the page embeds them
    make_figures([H.HERE / 'reports' / f'{NAME}_template.md'])
    page_main(NAME, __doc__)
