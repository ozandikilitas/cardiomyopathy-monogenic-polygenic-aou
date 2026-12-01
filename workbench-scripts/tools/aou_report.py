"""aou_report.py

Purpose: Python counterpart of tools/aou_report.R: report() prints a marked summary line.
Run from workbench-scripts/ in the All of Us Researcher Workbench: imported by the Python analysis scripts.
"""
MARKER = "@@AOU@@"


def report(*args):
    print(MARKER, " ".join(str(a) for a in args), flush=True)
