#!/usr/bin/env python3
"""Build the "Calyx organization effects" page from its template (reports/calyx_organization_template.md).

What the queue's experiments have learned about the ideas Tom's boss raised (relayed by Tom on 2026-12-03): the
calyx's spatial organization (PNs favouring its shell, core or quadrants) filtering the model's co-responders,
glomerulus- and KC-specific gains to and from APL in combination, and a local or compartmented APL, older experiments
included. Written by a Fable subagent at Tom's request on 2026-12-07 and rebuilt only on request (hosts do not keep it
current at each completion, unlike the summary). It is built as the other digest pages are (build_summary.page_main:
the same template syntax and steps, reading only what build_summary.py already produced), to the shared directory's
add_to_reports/calyx_organization.md (generated: edit the template, never that file) with its sidecar
calyx_organization.values.json, and the page outputs/_artifacts/calyx_organization/index.html, after drawing the APL16 distance-matrix figures its tables'
buttons open (reports/stage_matrices.py). Then save the copy
the queue monitor shows (Report tab, "Calyx organization effects"; not published as an artifact):
    ./venv/bin/python reports/save_report_copy.py outputs/_artifacts/calyx_organization/index.html \\
        calyx_organization --current current-calyx-organization.html
Usage: ./venv/bin/python reports/build_calyx_organization.py [--template T] [--out-md MD] [--out-html HTML]
"""
from __future__ import annotations

from kcq import harness as H
from reports.build_summary import page_main
from reports.stage_matrices import make_figures

NAME = 'calyx_organization'

if __name__ == '__main__':
    # the APL16 distance-matrix figures its buttons open (reports/stage_matrices.py), drawn before the page embeds them
    make_figures([H.HERE / 'reports' / f'{NAME}_template.md'])
    page_main(NAME, __doc__)
