"""Build the technical report from the tracked Markdown and numerical figures.

Requires Pandoc, XeLaTeX, TeX Gyre and Latin Modern fonts, lmodern.sty,
and common LaTeX packages
(titlesec, fancyhdr, caption, longtable, booktabs, unicode-math).
Run from any working directory: python examples/build_technical_report.py
"""
from __future__ import annotations

import argparse
from pathlib import Path
import subprocess


def main():
    root = Path(__file__).resolve().parents[1]
    docs = root / "docs"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=docs / "Technical_Report.pdf")
    args = parser.parse_args()
    output = args.output.resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run([
        "pandoc", "TECHNICAL_REPORT.md",
        "--from=markdown+tex_math_dollars+implicit_figures",
        "--pdf-engine=xelatex", "--standalone",
        "--include-in-header=report_header.tex",
        "--lua-filter=report_layout.lua",
        "-V", "documentclass=article",
        "-V", "papersize=a4",
        "-V", "geometry:top=24mm,bottom=23mm,left=22mm,right=22mm",
        "-V", "fontsize=11pt",
        "-V", "mainfont=TeX Gyre Pagella",
        "-V", "sansfont=TeX Gyre Heros",
        "-V", "monofont=Latin Modern Mono",
        "-V", "mathfont=Latin Modern Math",
        "-V", "colorlinks=true",
        "-V", "linkcolor=teal", "-V", "urlcolor=teal",
        "-V", "linestretch=1.08",
        "-o", str(output),
    ], cwd=docs, check=True)


if __name__ == "__main__":
    main()
