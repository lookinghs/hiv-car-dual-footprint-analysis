#!/usr/bin/env python3
"""Convert Manuscript_CN.md into Chinese-styled HTML for DOCX conversion.

Layout: A4, 2.5 cm margins, SimSun (宋体) body 12 pt, SimHei (黑体) headings,
double line spacing, real Word tables, figures embedded with absolute paths.
"""
from __future__ import annotations

import html
import os
import re

ROOT = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(ROOT, "Manuscript_CN.md")
DST = os.path.join(ROOT, "Manuscript_CN.html")

BASE_CSS = """
@page { size: A4; margin: 2.5cm 2.5cm 2.5cm 2.5cm; }
body { font-family: "SimSun", "宋体", "Songti SC", serif; font-size: 12pt;
       line-height: 2.0; color: #000; }
p { margin: 0 0 10pt 0; line-height: 2.0; text-align: justify; }
h1 { font-family: "SimHei", "黑体", "Heiti SC", sans-serif; font-size: 16pt;
     font-weight: bold; line-height: 1.5; text-align: left; margin: 0 0 16pt 0; }
h2 { font-family: "SimHei", "黑体", "Heiti SC", sans-serif; font-size: 14pt;
     font-weight: bold; line-height: 1.5; margin: 18pt 0 8pt 0; }
h3 { font-family: "SimHei", "黑体", "Heiti SC", sans-serif; font-size: 12pt;
     font-weight: bold; line-height: 1.5; margin: 12pt 0 6pt 0; }
table { border-collapse: collapse; width: 100%; margin: 8pt 0 8pt 0; }
th, td { border: 1px solid #000; padding: 4pt 5pt; font-size: 10.5pt;
         line-height: 1.3; vertical-align: top; text-align: left; }
th { font-weight: bold; font-family: "SimHei", "黑体", sans-serif; }
.tbl-cap { font-family: "SimHei", "黑体", sans-serif; font-weight: bold;
           margin: 10pt 0 4pt 0; }
.fig-cap { font-family: "SimHei", "黑体", sans-serif; font-weight: bold;
           margin: 10pt 0 2pt 0; }
.ref { margin: 0 0 4pt 0; font-size: 10.5pt; line-height: 1.5; }
.center { text-align: center; }
"""


def inline(text: str) -> str:
    out = html.escape(text)
    out = re.sub(r"`([^`]+)`", r"<code>\1</code>", out)
    out = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", out)
    out = re.sub(r"\*([^*]+)\*", r"<em>\1</em>", out)
    return out


def is_table_sep(line: str) -> bool:
    return bool(re.match(r"^\s*\|?[\s:\-|]+\|?\s*$", line)) and "-" in line


def parse_table(lines, i):
    rows = []
    while i < len(lines) and lines[i].strip().startswith("|"):
        rows.append(lines[i].strip())
        i += 1
    if len(rows) < 2:
        return "", i
    header = [c.strip() for c in rows[0].strip("|").split("|")]
    body = []
    for r in rows[2:]:
        body.append([c.strip() for c in r.strip("|").split("|")])
    out = ["<table>", "<tr>" + "".join(f"<th>{inline(c)}</th>" for c in header) + "</tr>"]
    for r in body:
        out.append("<tr>" + "".join(f"<td>{inline(c)}</td>" for c in r) + "</tr>")
    out.append("</table>")
    return "\n".join(out), i


def convert(md: str) -> str:
    lines = md.split("\n")
    out = []
    i = 0
    in_code = False
    code_buf = []
    while i < len(lines):
        line = lines[i]
        s = line.strip()

        if s.startswith("```"):
            if in_code:
                out.append("<pre>" + html.escape("\n".join(code_buf)) + "</pre>")
                code_buf, in_code = [], False
            else:
                in_code = True
            i += 1
            continue
        if in_code:
            code_buf.append(line)
            i += 1
            continue
        if not s:
            i += 1
            continue
        if s == "---":
            i += 1
            continue
        if s.startswith("# "):
            out.append(f"<h1>{inline(s[2:].strip())}</h1>")
            i += 1
            continue
        if s.startswith("## "):
            out.append(f"<h2>{inline(s[3:].strip())}</h2>")
            i += 1
            continue
        if s.startswith("### "):
            out.append(f"<h3>{inline(s[4:].strip())}</h3>")
            i += 1
            continue

        im = re.match(r"!\[([^\]]+)\]\(([^)]+)\)", s)
        if im:
            alt, path = im.groups()
            abs_path = path if os.path.isabs(path) else os.path.join(ROOT, path)
            abs_path = os.path.abspath(abs_path)
            src_attr = abs_path.replace("&", "&amp;").replace('"', "&quot;")
            out.append(f'<p class="center"><img src="{src_attr}" alt="{html.escape(alt)}" width="460"></p>')
            i += 1
            continue

        if s.startswith("|") and i + 1 < len(lines) and is_table_sep(lines[i + 1]):
            t, i = parse_table(lines, i)
            out.append(t)
            continue

        if s.startswith("**图 ") or s.startswith("**表 "):
            out.append(f'<p class="tbl-cap">{inline(s)}</p>')
            i += 1
            continue

        if re.match(r"^\d+\.\s", s):
            out.append(f'<p class="ref">{inline(s)}</p>')
            i += 1
            continue

        out.append(f"<p>{inline(s)}</p>")
        i += 1
    return "\n".join(out)


def main():
    md = open(SRC, encoding="utf-8").read()
    body = convert(md)
    doc = (
        "<!DOCTYPE html>\n<html><head><meta charset='utf-8'>"
        f"<style>{BASE_CSS}</style></head><body>\n{body}\n</body></html>\n"
    )
    open(DST, "w", encoding="utf-8").write(doc)
    print(f"written {DST} ({len(doc)} chars)")


if __name__ == "__main__":
    main()
