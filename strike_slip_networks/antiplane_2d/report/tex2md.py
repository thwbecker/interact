#!/usr/bin/env python3
"""tex2md.py: writes report.md from report.tex (the source of both; edit only the .tex). Handles the LaTeX used there:
sections, paragraphs, lists, tables (booktabs), figures, equations, citations from refs.bib, cross references"""
import os
import re

os.chdir(os.path.dirname(os.path.abspath(__file__)))
s = open("report.tex").read()
s = re.sub(r"\\input\{(\w+)\}", lambda m: open(m.group(1) + ".tex").read(), s)
s = re.sub(r"(?m)^%.*\n", "", s)
bib = {}
for m in re.finditer(r"@\w+\{(\w+), author=\{(.*?)\}, title=\{(.*?)\}, (?:journal|booktitle)=\{(.*?)\}, "
                     r"(?:series=\{.*?\}, )?volume=\{(.*?)\}, pages=\{(.*?)\}, (?:publisher=\{.*?\}, )?(?:address=\{.*?\}, )?"
                     r"year=\{(\d+)\}, doi=\{(.*?)\}\}", open("refs.bib").read()):
    k, au, ti, jo, vo, pa, yr, doi = m.groups()
    last = [q.split(",")[0].strip() for q in au.split(" and ")]
    bib[k] = (last[0] if len(last) == 1 else " and ".join(last) if len(last) == 2 else last[0] + " et al.", yr,
              "%s (%s), %s, *%s*, %s, %s, doi:%s." % (au.replace(" and ", ", "), yr, ti, jo, vo, pa, doi))
title = re.search(r"\\title\{(.*?)\}\n", s).group(1)
author, date = (re.search(r"\\%s\{(.*?)\}" % q, s).group(1) for q in ("author", "date"))
abstract = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", s, re.S).group(1)
s = s.split(r"\end{abstract}")[1].split(r"\bibliographystyle")[0]
# numbers of sections, equations, figures and tables
ref, n = {}, dict(app=0, sec=0, sub=0, eq=0, fig=0, tab=0)


def head(m):
    if m.group(0) == r"\appendix":
        n["app"], n["sec"] = 1, 0
        return ""
    kind, star, text, lab = m.groups()
    if star:
        return "## " + text
    if kind == "":
        n["sec"] += 1
        n["sub"] = 0
        num = chr(64 + n["sec"]) if n["app"] else "%i" % n["sec"]
    else:
        n["sub"] += 1
        num = "%s.%i" % (chr(64 + n["sec"]) if n["app"] else n["sec"], n["sub"])
    if lab:
        ref[lab] = num
    return "%s %s %s" % ("###" if kind else "##", num, text)


def cite(t):
    def one(m):
        pre, note, keys = m.groups()
        paren, note = pre == "p", (note or "").strip("[]")
        before, after = "", ""
        if "][" in note:
            before, after = [q.strip() for q in note.split("][")]
        else:
            after = note
        k = [bib[q.strip()] for q in keys.split(",")]
        if paren:
            return "(" + (before + " " if before else "") + "; ".join("%s, %s" % q[:2] for q in k) + (", " + after if after else "") + ")"
        return "; ".join("%s (%s)" % q[:2] for q in k)
    return re.sub(r"\\cite([pt])((?:\[[^\]]*\]){0,2})\{([^}]*)\}", one, t)


def equation(m):
    n["eq"] += 1
    b = m.group(1)
    lab = re.search(r"\\label\{(.*?)\}", b)
    if lab:
        ref[lab.group(1)] = "%i" % n["eq"]
    return "\n$$" + " ".join(re.sub(r"\\label\{.*?\}", "", b).split()) + r"\qquad(%i)" % n["eq"] + "$$\n"


def caption(b, kind, name):
    n[kind] += 1
    i = b.index(r"\caption{") + 9
    d, j = 1, i
    while d:
        d += {"{": 1, "}": -1}.get(b[j], 0)
        j += 1
    lab = re.search(r"\\label\{(.*?)\}", b)
    if lab:
        ref[lab.group(1)] = "%i" % n[kind]
    return "**%s %i.** %s" % (name, n[kind], " ".join(b[i:j - 1].split()))


def figure(m):
    f = re.search(r"\\includegraphics\[.*?\]\{(.*?)\}", m.group(1)).group(1)
    return "\n![%s](../%s)\n\n%s\n" % (f, f, caption(m.group(1), "fig", "Figure"))


def table(m):
    b = m.group(1)
    rows = re.search(r"\\toprule(.*?)\\bottomrule", b, re.S).group(1).replace(r"\midrule", "")
    out = []
    for line in rows.split(r"\\"):
        if line.strip():
            c = [" ".join(q.split()) for q in line.split("&")]
            c = sum([[re.sub(r"\\multicolumn\{\d+\}\{\w+\}\{(.*)\}", r"\1", q)] + [""] * (int(re.search(r"\{(\d+)\}", q).group(1)) - 1)
                     if "multicolumn" in q else [q] for q in c], [])
            out.append("| " + " | ".join(c) + " |")
    out.insert(1, "|" + "---|" * (out[0].count(" | ") + 1))
    return "\n" + caption(b, "tab", "Table") + "\n\n" + "\n".join(out) + "\n"


def items(m):
    k = [" ".join(q.split()) for q in m.group(2).split(r"\item")[1:]]
    return "\n" + "\n".join(("%i. " % (i + 1) if m.group(1) == "enumerate" else "- ") + q for i, q in enumerate(k)) + "\n"


s = re.sub(r"\\appendix\b|\\(sub|)section(\*?)\{(.*?)\}(?:\\label\{(.*?)\})?", head, s)
s = re.sub(r"\\begin\{equation\}(.*?)\\end\{equation\}", equation, s, flags=re.S)
s = re.sub(r"\\begin\{figure\}(.*?)\\end\{figure\}", figure, s, flags=re.S)
s = re.sub(r"\\begin\{table\}(.*?)\\end\{table\}", table, s, flags=re.S)
s = re.sub(r"\\begin\{(enumerate|itemize)\}(.*?)\\end\{\1\}", items, s, flags=re.S)
s = "# %s\n\n%s, %s\n\nThis file is made from report.tex by tex2md.py.\n\n## Abstract\n%s\n%s\n## References\n\n%s\n" % (
    title, author, date, abstract, s, "\n\n".join(bib[k][2] for k in sorted(bib)))
s = cite(s)
s = re.sub(r"\\ref\{(.*?)\}", lambda m: ref[m.group(1)], s)
s = re.sub(r"\\textbf\{(.*?)\}", r"**\1**", s)
s = re.sub(r"\\texttt\{(.*?)\}", lambda m: "`" + m.group(1).replace(r"\_", "_") + "`", s)
for a, b in (("``", '"'), ("''", '"'), (r"\Li", r"L_\infty"), ("Fig.~", "Fig. "), ("~", " "), (r"\ ", " "), ("--", "-")):
    s = s.replace(a, b) if a != "--" else re.sub(r"(?<=[\w ])--(?=[\w ])", "-", s)
s = re.sub(r"\n{3,}", "\n\n", s)
open("report.md", "w").write(s)
left = sorted(set(re.findall(r"\\(?:cite\w*|ref|label|begin|end|input|item|section)\b", s)))
print("report.md written", "; not converted: " + " ".join(left) if left else "")
