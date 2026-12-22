#!/usr/bin/env python3
"""Validate the census codes, report inter-coder agreement, and print the tables used in the paper.

    python3 -I analyze.py
"""
import collections, glob, json, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
FIELDS = ["kind", "number", "target", "family", "neg", "const", "five", "input", "basis", "note"]
ALLOWED = {"target": "C D B S M".split(), "family": "A B C D E X O".split(), "neg": "y n u na".split(),
           "const": "y n u na".split(), "five": "y n u na".split(),
           "input": "sign const drift verify none u na".split(), "basis": "S J".split()}


# A mention of a control anywhere in a paper's text: 3x-1 or negative integers, another constant, or 5x+1.
MENTION = re.compile(
    r"3[xn]\s?[-−–]\s?1(?![0-9^])|3[xn]\s?\\pm\s?1|3[xn]\s?±\s?1|negative (cycle|integer|orbit)|\\mathbb\{?Z\}?_\{?<\s?0"
    r"|3[xn]\s?\+\s?(?:[dkcqr]\b|[57]\b|1[13]\b)"
    r"|5[xn]\s?[\+±]\s?1|\\pm\s?1\)/2[^.]{0,40}m\s?=\s?5|q\s?=\s?5\b")


FULL = ["kind", "number", "neg", "const", "five", "input", "basis", "quote", "reason"]


def item_text(kind, number):
    corpus = os.path.join(HERE, "..", "corpus")
    if kind == "paper":
        return open(os.path.join(corpus, "papers", f"collatz_{number}.md"), encoding="utf-8", errors="replace").read()
    for line in open(os.path.join(corpus, "posts_full.jsonl"), encoding="utf-8"):
        r = json.loads(line)
        if r["n"] == number:
            return r["text"]
    raise KeyError((kind, number))


def load_full(path):
    out, bad = {}, []
    for i, line in enumerate(open(path, encoding="utf-8"), 1):
        parts = line.rstrip("\n").split("\t")
        if not line.strip():
            continue
        r = dict(zip(FULL, (x.strip() for x in parts)))
        allowed = {"neg": "y n u", "const": "y n u", "five": "y n u",
                   "input": "sign const drift verify none u", "basis": "S P J"}
        if len(parts) != len(FULL) or any(r[f] not in v.split() for f, v in allowed.items()):
            bad.append((os.path.basename(path), i))
            continue
        out[(r["kind"], int(r["number"]))] = r
    return out, bad


QUOTE_LOG = os.path.join(HERE, "fullpass", "quote_check.tsv")


def quote_check(claimed):
    """For each full-text code, whether its quote is in the item text (whitespace ignored).

    The item texts belong to their authors and are not distributed. When they are present the result is
    computed and written to QUOTE_LOG; when they are absent it is read from that file.
    """
    try:
        found = {}
        for k, r in claimed.items():
            q = " ".join(r["quote"].split())
            found[k] = len(q) >= 12 and q in " ".join(item_text(*k).split())
        with open(QUOTE_LOG, "w", encoding="utf-8") as f:
            for k in sorted(found, key=lambda k: (k[0], int(k[1]))):
                f.write(f"{k[0]}\t{k[1]}\t{'y' if found[k] else 'n'}\n")
        print("\nquotations checked against the item texts")
    except FileNotFoundError:
        rec = {tuple(l.split("\t")[:2]): l.split("\t")[2].strip() == "y" for l in open(QUOTE_LOG, encoding="utf-8")}
        found = {k: rec[(k[0], str(k[1]))] for k in claimed}
        print("\nitem texts absent: quotation check read from fullpass/quote_check.tsv")
    return found


def full_pass(rows):
    """Override the first-pass codes of undetermined items with full-text codes that carry a real quote."""
    paths = sorted(glob.glob(os.path.join(HERE, "fullpass", "batch*.tsv")))
    if not paths:
        return
    pending = {k for k, r in rows.items() if r["target"] in "CDB" and r["input"] == "u"}
    codes, bad = {}, []
    for p in paths:
        c, b = load_full(p)
        codes.update(c)
        bad += b
    claimed = {k: r for k, r in codes.items() if k in pending and r["input"] != "u"}
    found = quote_check(claimed)
    good = {k: r for k, r in claimed.items() if found[k]}
    print(f"\nfull-text pass: {len(pending)} undetermined, {len(pending & set(codes))} coded, "
          f"{len(set(codes) - pending)} unexpected, {len(bad)} invalid lines")
    print(f"  input named {len(claimed)}, quote found {len(good)}, quote missing {len(claimed) - len(good)}")
    for k in sorted(set(claimed) - set(good))[:20]:
        print(f"    no such quote: {k[0]} {k[1]}: {claimed[k]['quote'][:90]}")

    check = os.path.join(HERE, "fullpass", "check.tsv")
    if os.path.exists(check):
        second, _ = load_full(check)
        both = [k for k in second if k in codes]
        print(f"  cross-check by a second model on {len(both)} items")
        for f in ("neg", "const", "five", "input"):
            po, k = kappa([codes[x][f] for x in both], [second[x][f] for x in both])
            print(f"    {f:6} {po:6.1%}  kappa {k:5.2f}")
        uses = {name: [d[x]["input"] in ("sign", "const") for x in both] for name, d in
                (("first", codes), ("second", second))}
        po, k = kappa(uses["first"], uses["second"])
        print(f"    sign or constant? {po:6.1%}  kappa {k:5.2f}; first {sum(uses['first'])}, "
              f"second {sum(uses['second'])} of {len(both)}")
        opposed = [(x[0], x[1], f) for x in both for f in ("neg", "const") if {codes[x][f], second[x][f]} == {"y", "n"}]
        print(f"    directly opposed neg/const judgments: {opposed}")

    for k, r in good.items():
        rows[k].update({f: r[f] for f in ("neg", "const", "five", "input")})
        # "S" keeps meaning that the item itself states the behaviour; a located step counts as judgment.
        rows[k]["basis"] = "S" if r["basis"] == "S" else "J"


def mentions():
    paths = glob.glob(os.path.join(HERE, "..", "corpus", "papers", "*.md"))
    if not paths:
        print("\npaper texts absent: run corpus/download_papers.py for the mention count")
        return
    n = sum(bool(MENTION.search(open(p, encoding="utf-8", errors="replace").read())) for p in paths)
    print(f"\npapers mentioning a control anywhere: {n} of {len(paths)} ({n / len(paths):.0%})")


def load(paths):
    rows, bad = {}, []
    for p in paths:
        for i, line in enumerate(open(p, encoding="utf-8"), 1):
            line = line.rstrip("\n")
            if not line.strip():
                continue
            parts = line.split("\t")
            if len(parts) != len(FIELDS):
                bad.append((os.path.basename(p), i, f"{len(parts)} fields"))
                continue
            r = dict(zip(FIELDS, (x.strip() for x in parts)))
            wrong = [f for f, ok in ALLOWED.items() if r[f] not in ok]
            if wrong:
                bad.append((os.path.basename(p), i, f"bad {wrong}: {[r[f] for f in wrong]}"))
                continue
            key = (r["kind"], int(r["number"]))
            if key in rows:
                bad.append((os.path.basename(p), i, f"duplicate {key}"))
            rows[key] = r
    return rows, bad


def kappa(a, b):
    n = len(a)
    po = sum(x == y for x, y in zip(a, b)) / n
    ca, cb = collections.Counter(a), collections.Counter(b)
    pe = sum(ca[k] * cb[k] for k in ca) / n**2
    return po, (po - pe) / (1 - pe) if pe < 1 else 1.0


def table(rows, a, b):
    t = collections.Counter((r[a], r[b]) for r in rows)
    cols = sorted({k[1] for k in t})
    print(f"\n{a} x {b}\n      " + "".join(f"{c:>8}" for c in cols) + "   total")
    for k in sorted({k[0] for k in t}):
        print(f"{k:>5} " + "".join(f"{t[(k, c)]:>8}" for c in cols) + f"{sum(t[(k, c)] for c in cols):>8}")


def main():
    meta = {(r["kind"], r["number"]): r for r in
            (json.loads(l) for l in open(os.path.join(HERE, "..", "corpus", "rstation_collatz.jsonl"), encoding="utf-8"))}
    main_codes, bad = load(sorted(glob.glob(os.path.join(HERE, "codes_shard*.tsv"))))
    second, bad2 = load([os.path.join(HERE, "codes_sample.tsv")])
    print(f"items {len(meta)}, coded {len(main_codes)}, missing {len(set(meta) - set(main_codes))}, "
          f"unknown {len(set(main_codes) - set(meta))}; second coder {len(second)}")
    for b in (bad + bad2)[:12]:
        print("  invalid:", *b)

    both = [k for k in second if k in main_codes]
    print(f"\nagreement on {len(both)} items (share equal, Cohen's kappa)")
    for f in ALLOWED:
        po, k = kappa([main_codes[x][f] for x in both], [second[x][f] for x in both])
        print(f"  {f:7} {po:6.1%}  kappa {k:5.2f}")

    first_pass = {k: dict(r) for k, r in main_codes.items()}
    full_pass(main_codes)

    # Hand corrections are applied after agreement, which is measured on the coders' own lines.
    path, fixed = os.path.join(HERE, "adjudicated.tsv"), 0
    for line in open(path, encoding="utf-8"):
        kind, number, field, old, new, _reason = line.rstrip("\n").split("\t")
        r = main_codes[(kind, int(number))]
        assert r[field] == old, (kind, number, field, r[field])
        r[field], fixed = new, fixed + 1
    print(f"\nhand corrections applied: {fixed}")

    rows = list(main_codes.values())
    table(rows, "family", "target")
    core = [r for r in rows if r["target"] in "CDB"]
    print(f"\nitems with a statement about Collatz orbits (C, D, B): {len(core)} of {len(rows)}")
    table(core, "input", "target")
    for f in ("neg", "const", "five"):
        c = collections.Counter(r[f] for r in core)
        print(f"{f:6} holds y={c['y']} n={c['n']} u={c['u']} na={c['na']}  (share y of core {c['y'] / len(core):.0%})")
    either = [r for r in core if "y" in (r["neg"], r["const"])]
    print(f"core items holding for 3x-1 or for every 3x+k: {len(either)} ({len(either) / len(core):.0%}), "
          f"by target {dict(collections.Counter(r['target'] for r in either))}")
    both = [r for r in core if r["neg"] == r["const"] == "n"]
    print(f"false on both, by target {dict(collections.Counter(r['target'] for r in both))}, "
          f"by input {dict(collections.Counter(r['input'] for r in both))}")
    print("basis among core:", dict(collections.Counter(r["basis"] for r in core)))

    both_controls = [r for r in core if r["neg"] == r["const"] == "n"]
    print(f"core items whose statement fails on both cycle-carrying controls: {len(both_controls)}")

    # The controls 3x-1 and 3x+k have other cycles, so they test statements about cycles.
    cyc = [r for r in core if r["target"] in "CB"]
    c_either = [r for r in cyc if "y" in (r["neg"], r["const"])]
    c_both = [r for r in cyc if r["neg"] == r["const"] == "n"]
    c_one = [r for r in cyc if {r["neg"], r["const"]} == {"n", "u"} or {r["neg"], r["const"]} == {"n", "na"}]
    print(f"\nitems addressing cycles (C, B): {len(cyc)}; hold on a control {len(c_either)} "
          f"({len(c_either) / len(cyc):.0%}); fail on both {len(c_both)} ({len(c_both) / len(cyc):.0%}); "
          f"fail on one, other undetermined {len(c_one)}; rest {len(cyc) - len(c_either) - len(c_both) - len(c_one)}")
    print("  separating input among them:", dict(collections.Counter(r["input"] for r in cyc)))
    print("\n3x-1 (rows) by 3x+k (columns), all core items, then items addressing cycles")
    for group in (core, cyc):
        t = collections.Counter((r["neg"], r["const"]) for r in group)
        vals = ["y", "n", "u", "na"]
        print("        " + "".join(f"{v:>6}" for v in vals))
        for x in vals:
            print(f"  {x:>4}  " + "".join(f"{t[(x, y)]:>6}" for y in vals))
    print("\n3x-1 / 3x+k codes by separating input (core items): input, then counts of (neg, const)")
    for i in ("sign", "const", "drift", "verify", "none", "u"):
        t = collections.Counter((r["neg"], r["const"]) for r in core if r["input"] == i)
        print(f"  {i:6} " + "  ".join(f"{a}{b}={n}" for (a, b), n in sorted(t.items(), key=lambda kv: -kv[1])))

    # Concentration: the three most active handles, and the figures without them.
    handles = collections.Counter(meta[k]["author"] for k in main_codes)
    top = [h for h, _ in handles.most_common(3)]
    print(f"\nhandles {len(handles)}; the three most active wrote {sum(handles[h] for h in top)} of {len(main_codes)} items "
          f"({sum(handles[h] for h in top) / len(main_codes):.0%})")
    for name, keep in (("three most active handles", lambda k: meta[k]["author"] in top),
                       ("all other handles", lambda k: meta[k]["author"] not in top)):
        sub = [r for k, r in main_codes.items() if keep(k) and r["target"] in "CB"]
        e = sum("y" in (r["neg"], r["const"]) for r in sub)
        f2 = sum(r["neg"] == r["const"] == "n" for r in sub)
        print(f"  {name}: {len(sub)} items addressing cycles, hold on a control {e} ({e / max(len(sub), 1):.0%}), "
              f"fail on both {f2} ({f2 / max(len(sub), 1):.0%})")

    # First-pass agreement restricted to items both coders gave a statement about Collatz orbits.
    orbit = [k for k in second if k in first_pass and first_pass[k]["target"] in "CDB" and second[k]["target"] in "CDB"]
    print(f"\nfirst-pass agreement on the {len(orbit)} sample items that both coders gave an orbit statement")
    for f in ("neg", "const", "input", "basis"):
        po, k = kappa([first_pass[x][f] for x in orbit], [second[x][f] for x in orbit])
        print(f"  {f:7} {po:6.1%}  kappa {k:5.2f}")
    print("  first-pass core items never re-read in full:",
          sum(1 for k, r in first_pass.items() if r["target"] in "CDB" and r["input"] != "u"))

    by_month = collections.defaultdict(collections.Counter)
    for k, r in main_codes.items():
        if r["target"] in "CDB" and k in meta:
            by_month[meta[k]["date"][:7]][r["input"]] += 1
    print("\nseparating input by month (core items)")
    for m in sorted(by_month):
        n = sum(by_month[m].values())
        print(f"  {m} n={n:3}  " + "  ".join(f"{i}={v / n:.0%}" for i, v in sorted(by_month[m].items())))

    cross = [k for k, r in main_codes.items()
             if r["target"] in "CDB" and r["neg"] == r["const"] == r["five"] == "n"]
    print(f"\ncore items whose statement fails on all three sister maps: {len(cross)}")
    for k in sorted(cross)[:60]:
        r = main_codes[k]
        print(f"  {k[0]:5} {k[1]:3} {r['target']} {r['family']} {r['input']:6} {r['basis']} | {r['note'][:90]}")

    mentions()


if __name__ == "__main__":
    main()
