#!/usr/bin/env python3
"""Build the "Recent weeks" page from its template (reports/recent_weeks_template.md).

A concise summary of the experiments completed from 2026-12-14 to the last one (E206, 2026-12-23) and of the end
state, the final version written at Yang's request on 2026-12-30. It replaced the version of 2026-12-14 (Tom's request:
2026-11-24 to 2026-12-13 and the one then running; its page is kept as reports/recent_weeks_2026-12-14.html in the
shared directory), which had replaced the digest of 2026-11-12 to 11-23. Rebuilt only on request (hosts do not keep it
current at each completion, unlike the summary). It is built as the other digest pages are (build_summary.page_main: the same template syntax and steps,
reading only what build_summary.py already produced), to the shared directory's add_to_reports/recent_weeks.md
(generated: edit the template, never that file) with its sidecar recent_weeks.values.json, and the page
outputs/_artifacts/recent_weeks/index.html. Then save the copy the queue monitor shows (Report tab, "Recent
weeks"; not published as an artifact):
    ./venv/bin/python reports/save_report_copy.py outputs/_artifacts/recent_weeks/index.html \\
        recent_weeks --current current-recent-weeks.html
Usage: ./venv/bin/python reports/build_recent_weeks.py [--template T] [--out-md MD] [--out-html HTML]
"""
from __future__ import annotations

from reports.build_summary import page_main

NAME = 'recent_weeks'

if __name__ == '__main__':
    page_main(NAME, __doc__)
