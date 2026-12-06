#!/usr/bin/env python3
"""Convert the restricted Markdown of the final report to PDF with xelatex (no external converter)."""
import argparse
import re
import subprocess
import sys
import tempfile
from pathlib import Path

SPECIAL = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#", "_": r"\_",
           "{": r"\{", "}": r"\}", "~": r"\textasciitilde{}", "^": r"\textasciicircum{}"}


# Escape LaTeX special characters in plain text.
def esc(text):
    return "".join(SPECIAL.get(c, c) for c in text)


# Convert inline code and bold spans, escaping the rest.
def inline(text):
    out, pos = [], 0
    for m in re.finditer(r"`([^`]+)`|\*\*([^*]+)\*\*", text):
        out.append(esc(text[pos:m.start()]))
        out.append(r"\texttt{" + esc(m[1]) + "}" if m[1] is not None else r"\textbf{" + esc(m[2]) + "}")
        pos = m.end()
    out.append(esc(text[pos:]))
    return "".join(out)


# Render a pipe table with left-aligned or right-aligned columns.
def table(rows):
    header = [c.strip() for c in rows[0].strip("|").split("|")]
    align = [c.strip() for c in rows[1].strip("|").split("|")]
    spec = "".join("r" if a.endswith(":") else "l" for a in align)
    spec = "".join(("p{0.42\\textwidth}" if c == "l" and i == 0 and len(header) > 3 else c) for i, c in enumerate(spec))
    lines = [r"\begin{center}\small\begin{tabular}{" + spec + "}", r"\hline",
             " & ".join(r"\textbf{" + inline(h) + "}" for h in header) + r" \\ \hline"]
    for row in rows[2:]:
        lines.append(" & ".join(inline(c.strip()) for c in row.strip("|").split("|")) + r" \\")
    lines += [r"\hline", r"\end{tabular}\end{center}"]
    return lines


# Translate the whole Markdown document into the body of a LaTeX article.
def convert(md):
    body, lines, i, stack = [], md.splitlines(), 0, None
    paragraph = []

    def flush():
        if paragraph:
            body.append(inline(" ".join(paragraph)) + "\n")
            paragraph.clear()

    def close_list():
        nonlocal stack
        if stack:
            body.append(r"\end{" + stack + "}")
            stack = None

    while i < len(lines):
        line = lines[i]
        if line.startswith("```"):
            flush(); close_list()
            code = []
            i += 1
            while not lines[i].startswith("```"):
                code.append(lines[i]); i += 1
            body += [r"\begin{verbatim}"] + code + [r"\end{verbatim}"]
        elif line.startswith("|"):
            flush(); close_list()
            rows = []
            while i < len(lines) and lines[i].startswith("|"):
                rows.append(lines[i]); i += 1
            body += table(rows)
            continue
        elif re.match(r"^#{1,3} ", line):
            flush(); close_list()
            level = len(line.split(" ")[0])
            title = line[level + 1:]
            if level == 1:
                body.append(r"\begin{center}{\LARGE\bfseries " + inline(title) + r"}\end{center}")
            else:
                body.append(("\\section*{" if level == 2 else "\\subsection*{") + inline(title) + "}")
        elif re.match(r"^\* ", line) or re.match(r"^\d+\. ", line):
            flush()
            kind = "itemize" if line.startswith("*") else "enumerate"
            if stack != kind:
                close_list(); body.append(r"\begin{" + kind + "}"); stack = kind
            body.append(r"\item " + inline(re.sub(r"^(\* |\d+\. )", "", line)))
        elif not line.strip():
            flush(); close_list()
        else:
            if stack:
                body[-1] += " " + inline(line.strip())
            else:
                paragraph.append(line.strip())
        i += 1
    flush(); close_list()
    return "\n".join(body)


PREAMBLE = r"""\documentclass[11pt,a4paper]{article}
\usepackage{fontspec}
\setmainfont{DejaVu Serif}
\setmonofont{DejaVu Sans Mono}[Scale=0.82]
\usepackage[portuguese]{babel}
\usepackage[margin=2.4cm]{geometry}
\usepackage{enumitem}
\setlist{itemsep=2pt,topsep=4pt}
\usepackage[hidelinks]{hyperref}
\usepackage{xurl}
\setlength{\parskip}{6pt}
\setlength{\parindent}{0pt}
\begin{document}
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("markdown", type=Path)
    parser.add_argument("pdf", type=Path)
    args = parser.parse_args()
    tex = PREAMBLE + convert(args.markdown.read_text(encoding="utf-8")) + "\n\\end{document}\n"
    with tempfile.TemporaryDirectory(prefix="md to pdf ") as tmp:
        source = Path(tmp) / "report.tex"
        source.write_text(tex, encoding="utf-8")
        for _ in range(2):
            run = subprocess.run(["xelatex", "-interaction=nonstopmode", "-halt-on-error", source.name],
                                 cwd=tmp, capture_output=True, text=True)
            if run.returncode:
                print(run.stdout[-3000:], file=sys.stderr)
                return 1
        args.pdf.write_bytes((Path(tmp) / "report.pdf").read_bytes())
    return 0


if __name__ == "__main__":
    sys.exit(main())
