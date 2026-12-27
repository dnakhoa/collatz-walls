"""Build the survey's tables and bibliography from the records.

Reads records/*.jsonl (corrections.jsonl last; a correction replaces the record with the same id, and
several corrections of one id are merged statement-wise by taking the latest), honours exclude.txt (one id
per line), and writes tables/*.csv, paper/refs.bib, paper/app-sources.tex and paper/numbers.tex.
Run: python3 -I build_tables.py
"""
import collections
import csv
import glob
import json
import os
import re

D = os.path.dirname(os.path.abspath(__file__)) + "/"
OPTIONAL = {"plasma2026"}  # sources wrapped in \optrow in generated tables
UNICODE = [(chr(0x2212), "$-$"), (chr(0x2080), "$_0$"), (chr(0x2081), "$_1$"), (chr(0x2082), "$_2$"), (chr(0x2083), "$_3$"),
           (chr(0x3c6), r"$\varphi$"), (chr(0x3b5), r"$\varepsilon$"), (chr(0x2192), r"$\to$"), (chr(0x2264), r"$\le$"),
           (chr(0x2265), r"$\ge$"), (chr(0x2260), r"$\ne$"), (chr(0x2124), r"$\mathbf Z$"), (chr(0x2115), r"$\mathbf N$")]


def date(r):
    m = re.search(r"(19|20)\d\d(-\d\d(-\d\d)?)?", str(r.get("first_public", "")))
    return m.group(0) if m else ""


def aslist(x):
    if isinstance(x, list):
        return [str(i) for i in x]
    return [s.strip() for s in re.split(r"[;,]", str(x or "")) if s.strip()]


def tex(s):
    s = str(s or "")
    s = s.replace("\\", " ")
    for a, b in (("&", r"\&"), ("%", r"\%"), ("#", r"\#"), ("_", r"\_"), ("$", r"\$"), ("{", ""), ("}", ""),
                 ("^", r"\^{}"), ("~", r"\~{}")):
        s = s.replace(a, b)
    for a, b in UNICODE:  # characters that pdflatex does not know in text
        s = s.replace(a, b)
    return s


def load():
    recs = {}
    files = sorted(f for f in glob.glob(D + "records/*.jsonl") if not f.endswith("corrections.jsonl"))
    for f in files + [D + "records/corrections.jsonl"]:
        if not os.path.exists(f):
            continue
        corr = f.endswith("corrections.jsonl")
        for line in open(f, encoding="utf-8"):
            line = line.strip()
            if not line:
                continue
            d = json.loads(line)
            old = recs.get(d["id"])
            if old and not corr:
                keep = d if len(d.get("statements") or []) > len(old.get("statements") or []) else old
                keep["cites_surveyed"] = sorted(set(aslist(old.get("cites_surveyed")) + aslist(d.get("cites_surveyed"))))
                recs[d["id"]] = keep
            elif old and corr:
                merged = dict(old)
                merged.update({k: v for k, v in d.items() if v not in (None, "", [])})
                recs[d["id"]] = merged
            else:
                recs[d["id"]] = d
    excl = set()
    if os.path.exists(D + "exclude.txt"):
        excl = {l.strip() for l in open(D + "exclude.txt") if l.strip() and not l.startswith("#")}
    return {k: v for k, v in recs.items() if k not in excl}


def status(s):
    p = str(s.get("proof_status", "")).lower()
    for key, code in (("lean", "L"), ("written", "W"), ("comput", "C"), ("claim", "A"), ("cited", "R")):
        if p.startswith(key):
            return code
    for key, code in (("lean", "L"), ("written", "W"), ("comput", "C"), ("claim", "A"), ("cited", "R")):
        if key in p:
            return code
    return "A"


def clean(x):
    """Remove working notes from a field before it is printed."""
    if isinstance(x, list):
        x = "; ".join(str(i) for i in x)
    x = str(x or "")
    x = x.replace("attributed to Shakov by this survey (no author command found in the tex)", "Shakov").replace("attributed to Shakov by this survey", "Shakov")
    x = re.sub(r"\s*\([^()]*(the first list of sources|this survey|record|reading pass)[^()]*\)", "", x)
    return x.replace("by this survey", "by us").strip()


def main():
    recs = load()
    n_all = len(recs)
    recs = {k: v for k, v in recs.items() if v.get("statements")}  # a source = a work a statement was taken from
    os.makedirs(D + "tables", exist_ok=True)
    os.makedirs(D + "paper", exist_ok=True)
    order = sorted(recs.items(), key=lambda kv: (date(kv[1]) or "9", kv[0]))
    with open(D + "tables/sources.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["id", "first_public", "authors", "title", "venue", "url", "pin", "declared_ai_use", "read", "n_statements", "kinds"])
        for i, r in order:
            st = r.get("statements") or []
            w.writerow([i, date(r), r.get("authors", ""), r.get("title", ""), r.get("venue", ""), r.get("url", ""),
                        r.get("pin", ""), r.get("declared_ai_use", ""), r.get("read", ""), len(st),
                        " ".join(sorted({s.get("kind", "") for s in st}))])
    nst = 0
    with open(D + "tables/statements.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["id", "first_public", "kind", "status", "statement", "control", "locator", "prior_credit"])
        for i, r in order:
            for s in r.get("statements") or []:
                nst += 1
                w.writerow([i, date(r), s.get("kind", ""), status(s), s.get("statement", ""), s.get("control", ""),
                            s.get("locator", ""), s.get("prior_credit", "")])
    ids = set(recs)
    edges = sorted({(a, c) for a, r in recs.items() for c in aslist(r.get("cites_surveyed")) if c in ids and c != a})
    with open(D + "tables/citations.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["citing", "cited"])
        w.writerows(edges)
    recent = [i for i, r in recs.items() if date(r)[:4] in ("2025", "2026")]
    er = [(a, b) for a, b in edges if a in recent and b in recent]
    out = collections.Counter(a for a, b in er)
    ind = collections.Counter(b for a, b in er)
    noai = re.compile(r"none stated|none seen|none found|not checked|^\s*$|^no(ne)?\b|not stated|unknown", re.I)
    ai = sum(1 for i in recent if not noai.search(str(recs[i].get("declared_ai_use", "")).strip()))
    months = collections.Counter(date(recs[i])[:7] for i in recent)
    full = sum(1 for r in recs.values() if str(r.get("read", "")).lower().startswith("full"))
    kinds = collections.Counter(s.get("kind", "") for r in recs.values() for s in r.get("statements") or [])
    ksrc = collections.defaultdict(set)
    for i, r in recs.items():
        for s in r.get("statements") or []:
            ksrc[s.get("kind", "")].add(i)
    nums = {
        "NumSources": len(recs), "NumConsulted": n_all, "NumStatements": nst, "NumRecent": len(recent), "NumRecentEdges": len(er),
        "NumCiteNone": sum(1 for i in recent if out[i] == 0), "NumCitedByNone": sum(1 for i in recent if ind[i] == 0),
        "NumIsolated": sum(1 for i in recent if out[i] == 0 and ind[i] == 0), "NumDeclareAI": ai, "NumReadFull": full,
        "NumCertStatements": kinds.get("W5", 0), "NumCertSources": len(ksrc.get("W5", ())),
        "NumOtherStatements": kinds.get("other", 0),
    }
    with open(D + "paper/numbers.tex", "w") as f:
        for k, v in nums.items():
            f.write("\\newcommand{\\%s}{%d}\n" % (k, v))
        # text macros, so that no count in the prose is typed by hand
        def norm(x):
            return re.sub(r"[^a-z]", "", str(x).lower())
        other = collections.Counter(b for a_, b in er if norm(recs[a_].get("authors")) != norm(recs[b].get("authors")))
        top = [(i, n) for i, n in other.most_common() if n >= 4][:7]
        f.write("\\newcommand{\\TopCited}{%s}\n" % ", ".join("\\cite{%s} (%d)" % t for t in top))
        mn = ["", "January", "February", "March", "April", "May", "June", "July", "August", "September", "October",
              "November", "December"]
        parts = ["%d in %s %s" % (n, mn[int(m[5:7])], m[:4]) for m, n in sorted(months.items()) if len(m) == 7]
        f.write("\\newcommand{\\MonthCounts}{%s}\n" % ", ".join(parts))
        f.write("\\newcommand{\\NumNoMonth}{%d}\n" % sum(n for m, n in months.items() if len(m) != 7))
        per = collections.Counter({i: len(r.get("statements") or []) for i, r in recs.items()})
        big, nbig = per.most_common(1)[0]
        f.write("\\newcommand{\\LargestSource}{%s}\n\\newcommand{\\NumLargestSource}{%d}\n" % (big, nbig))
        alltex = "".join(open(x, encoding="utf-8").read() for x in glob.glob(D + "paper/s*.tex") + [D + "paper/app-certificates.tex", D + "paper/app-density.tex"])
        cited = set()
        for m in re.finditer(r"\\cite[a-z]*(?:\[[^\]]*\])*\{([^}]*)\}", alltex):
            cited.update(k.strip() for k in m.group(1).split(","))
        f.write("\\newcommand{\\NumListOnly}{%d}\n" % sum(1 for i in recs if i not in cited))
        f.write("%% sources first public per month, 2025-26: %s\n" % sorted(months.items()))
        f.write("%% most cited among recent: %s\n" % ind.most_common(10))
        f.write("%% statements per kind: %s\n" % sorted(kinds.items()))
    # bibliography: one @misc per record, key = id
    with open(D + "paper/refs.bib", "w", encoding="utf-8") as f:
        for i, r in order:
            yr = date(r)[:4]
            note = []
            if date(r):
                note.append("first public " + date(r))
            if r.get("venue"):
                note.append(tex(clean(r["venue"])))
            url = str(r.get("url", "")).split()[0] if r.get("url") else ""
            f.write("@misc{%s,\n  author = {{%s}},\n  title = {%s},\n  year = {%s},\n  note = {%s},\n%s}\n\n" % (
                i, tex(clean(r.get("authors", ""))), tex(r.get("title", "")), yr, "; ".join(note),
                ("  howpublished = {\\url{%s}},\n" % url) if url.startswith("http") else ""))
    # appendix: source list (the version read of each source is in tables/sources.csv, not printed)
    with open(D + "paper/app-sources.tex", "w", encoding="utf-8") as f:
        f.write("{\\small\n\\begin{longtable}{L{0.52\\textwidth}L{0.14\\textwidth}L{0.24\\textwidth}}\n\\toprule\n"
                "Source & First public & Kinds \\\\\n\\midrule\n\\endhead\n\\bottomrule\n\\endfoot\n")
        for i, r in order:
            st = r.get("statements") or []
            ks = " ".join(sorted({s.get("kind", "") for s in st}))
            row = "\\cite{%s} & %s & %s \\\\\n" % (i, date(r), tex(ks))
            f.write("\\optrow{%s}" % row if i in OPTIONAL else row)
        f.write("\\end{longtable}\n}\n")
    print(nums)
    print(sorted(months.items()))


if __name__ == "__main__":
    main()
