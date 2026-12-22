#!/usr/bin/env python3
"""Tables for the convergence study: the forum census with intervals, by month and by author, the saturation
of method-input combinations, the lab ledger coded with the same rules, and the lag of the lab's claims.

    python3 -I convergence.py

Reads the codes written by the coders (codes_shard*.tsv, fullpass/, adjudicated.tsv through analyze.py;
lab/lab_codes_shard*.tsv, lab/lab_codes_sample.tsv, lab/anticipated.tsv). No network, no model calls.
"""
import collections, contextlib, datetime, glob, io, json, math, os, random, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze  # noqa: E402

LAB = os.path.join(HERE, "lab")
LAB_FIELDS = ["section", "date", "target", "family", "neg", "const", "five", "input", "basis", "outcome", "note"]
LAB_ALLOWED = dict(analyze.ALLOWED, outcome="K P R N M".split())
FAMILIES = "A B C D E X O".split()
INPUTS = "sign const drift verify none u".split()
SEED, PERMS = 20261223, 20000


def wilson(k, n, z=1.96):
    """95% Wilson score interval for a share k/n."""
    if n == 0:
        return 0.0, 0.0
    p, d = k / n, 1 + z * z / n
    c, h = (p + z * z / (2 * n)) / d, z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


def share(k, n):
    lo, hi = wilson(k, n)
    return f"{k}/{n} = {k / n:.0%} [{lo:.0%}, {hi:.0%}]" if n else "0/0"


def tv(a, b, keys):
    """Total variation distance between two count tables over the same keys."""
    na, nb = sum(a[k] for k in keys), sum(b[k] for k in keys)
    return 0.5 * sum(abs(a[k] / na - b[k] / nb) for k in keys) if na and nb else float("nan")


def perm_tv(labels, groups, keys, rng):
    """Observed TV distance between group True and group False, and its permutation p-value."""
    def dist(g):
        a = collections.Counter(l for l, x in zip(labels, g) if x)
        b = collections.Counter(l for l, x in zip(labels, g) if not x)
        return tv(a, b, keys)
    obs, g, hits = dist(groups), list(groups), 0
    for _ in range(PERMS):
        rng.shuffle(g)
        hits += dist(g) >= obs
    return obs, (hits + 1) / (PERMS + 1)


def forum():
    meta = {(r["kind"], r["number"]): r for r in
            (json.loads(l) for l in open(os.path.join(HERE, "..", "corpus", "rstation_collatz.jsonl"), encoding="utf-8"))}
    codes, bad = analyze.load(sorted(glob.glob(os.path.join(HERE, "codes_shard*.tsv"))))
    assert not bad, bad[:3]
    with contextlib.redirect_stdout(io.StringIO()):
        analyze.full_pass(codes)
    for line in open(os.path.join(HERE, "adjudicated.tsv"), encoding="utf-8"):
        kind, number, field, old, new, _ = line.rstrip("\n").split("\t")
        assert codes[(kind, int(number))][field] == old
        codes[(kind, int(number))][field] = new
    return meta, codes


def holds(r):
    return "y" in (r["neg"], r["const"])


def forum_tables(meta, codes, rng):
    rows = [dict(r, key=k, date=meta[k]["date"], author=meta[k]["author"]) for k, r in codes.items()]
    core = [r for r in rows if r["target"] in "CDB"]
    cyc = [r for r in core if r["target"] in "CB"]
    dates = sorted(r["date"] for r in rows)
    print(f"FORUM  items {len(rows)} ({sum(r['kind'] == 'paper' for r in rows)} papers, "
          f"{sum(r['kind'] == 'post' for r in rows)} posts), {dates[0]} to {dates[-1]}, "
          f"{len({r['author'] for r in rows})} authors")
    five = sum(r["family"] in "ABCDE" for r in rows)
    print(f"  method family among all items: " + "  ".join(f"{f}={sum(r['family'] == f for r in rows)}" for f in FAMILIES))
    print(f"  in one of the five wall families (A-E): {share(five, len(rows))}")
    print(f"  with a statement about Collatz orbits (core): {share(len(core), len(rows))}")
    print(f"  core, holds for 3x-1 or for 3x+k:            {share(sum(map(holds, core)), len(core))}")
    print(f"  core, false on both of them:                 {share(sum(r['neg'] == r['const'] == 'n' for r in core), len(core))}")
    print(f"  core, false on 3x-1, 3x+k and 5x+1:          {share(sum(r['neg'] == r['const'] == r['five'] == 'n' for r in core), len(core))}")
    print(f"  cycles (C, B), holds on a control:           {share(sum(map(holds, cyc)), len(cyc))}")
    print(f"  cycles (C, B), false on both:                {share(sum(r['neg'] == r['const'] == 'n' for r in cyc), len(cyc))}")
    print("  separating input among core: " + "  ".join(
        f"{i} {share(sum(r['input'] == i for r in core), len(core))}" for i in INPUTS))
    known = sum(r["input"] in ("sign", "const", "drift", "verify") for r in core)
    print(f"  core items with one of the four named inputs: {share(known, len(core))}; "
          f"none {sum(r['input'] == 'none' for r in core)}; undetermined {sum(r['input'] == 'u' for r in core)}")
    allthree = [r for r in core if r["neg"] == r["const"] == r["five"] == "n"]
    print(f"  inputs of the {len(allthree)} items false on all three: {dict(collections.Counter(r['input'] for r in allthree))}")

    print("\nFORUM BY MONTH (core items)")
    months = sorted({r["date"][:7] for r in core})
    for m in months:
        sub = [r for r in core if r["date"][:7] == m]
        print(f"  {m}  n={len(sub):3}  holds on a control {share(sum(map(holds, sub)), len(sub))}; "
              f"named input {share(sum(r['input'] in ('sign', 'const', 'drift', 'verify') for r in sub), len(sub))}; "
              f"verify {share(sum(r['input'] == 'verify' for r in sub), len(sub))}")
    first, last = [r for r in core if r["date"][:7] == months[0]], [r for r in core if r["date"][:7] == months[-1]]
    lab = [r["input"] for r in first + last]
    obs, p = perm_tv(lab, [True] * len(first) + [False] * len(last), INPUTS, rng)
    print(f"  input distribution, {months[0]} against {months[-1]}: total variation {obs:.2f}, permutation p = {p:.3f}")
    fam = [r["family"] for r in first + last]
    obs, p = perm_tv(fam, [True] * len(first) + [False] * len(last), FAMILIES, rng)
    print(f"  family distribution, {months[0]} against {months[-1]}: total variation {obs:.2f}, permutation p = {p:.3f}")

    print("\nFORUM BY AUTHOR")
    n_all, n_core = collections.Counter(r["author"] for r in rows), collections.Counter(r["author"] for r in core)
    top = [a for a, _ in n_all.most_common(3)]
    print(f"  three most active: {sum(n_all[a] for a in top)} of {len(rows)} items")
    for a, n in n_core.most_common():
        if n < 10:
            continue
        sub = [r for r in core if r["author"] == a]
        fams = collections.Counter(r["family"] for r in sub)
        print(f"  {a:22} core {n:3}  holds on a control {share(sum(map(holds, sub)), n)}  "
              f"false on both {sum(r['neg'] == r['const'] == 'n' for r in sub):2}  families "
              + " ".join(f"{f}{fams[f]}" for f in FAMILIES if fams[f]))
    rest = [r for r in core if n_core[r["author"]] < 10]
    print(f"  {'authors with < 10':22} core {len(rest):3}  holds on a control {share(sum(map(holds, rest)), len(rest))}  "
          f"false on both {sum(r['neg'] == r['const'] == 'n' for r in rest):2}  ({len({r['author'] for r in rest})} authors)")
    g = [r["author"] in top for r in core]
    for name, labels, keys in (("input", [r["input"] for r in core], INPUTS), ("family", [r["family"] for r in core], FAMILIES)):
        obs, p = perm_tv(labels, g, keys, rng)
        print(f"  {name} distribution, three most active against all others (core): total variation {obs:.2f}, permutation p = {p:.3f}")

    print("\nSATURATION (core items in order of date: distinct family-input pairs, of 42 possible)")
    ordered = sorted(core, key=lambda r: (r["date"], r["kind"], r["key"][1]))
    seen, last_new, marks = set(), None, {}
    for i, r in enumerate(ordered, 1):
        cell = (r["family"], r["input"])
        if cell not in seen:
            seen.add(cell)
            last_new = (i, r["date"], cell)
        for q in (0.1, 0.25, 0.5, 0.75, 1.0):
            if i == math.ceil(q * len(ordered)):
                marks[q] = (i, r["date"], len(seen))
    for q, (i, d, n) in marks.items():
        print(f"  after {q:4.0%} of items (n={i:3}, to {d}): {n} pairs")
    print(f"  last new pair: item {last_new[0]} of {len(ordered)}, {last_new[1]}, {last_new[2]}")
    # Pairs with at least five items hold most of the corpus.
    cells = collections.Counter((r["family"], r["input"]) for r in core)
    big = [c for c, n in cells.items() if n >= 5]
    print(f"  pairs with at least five items: {len(big)}, holding {share(sum(cells[c] for c in big), len(core))}")
    firsts = {}
    for r in ordered:
        firsts.setdefault((r["family"], r["input"]), r["date"])
    print(f"  latest first appearance among those pairs: {max(firsts[c] for c in big)}")
    return rows, core


def load_lab(paths):
    rows, bad = {}, []
    for p in paths:
        for i, line in enumerate(open(p, encoding="utf-8"), 1):
            if not line.strip():
                continue
            parts = [x.strip() for x in line.rstrip("\n").split("\t")]
            if len(parts) != len(LAB_FIELDS):
                bad.append((os.path.basename(p), i, f"{len(parts)} fields"))
                continue
            r = dict(zip(LAB_FIELDS, parts))
            wrong = [f for f, ok in LAB_ALLOWED.items() if r[f] not in ok]
            if wrong or not r["section"].isdigit():
                bad.append((os.path.basename(p), i, f"bad {wrong}"))
                continue
            rows[int(r["section"])] = r
    return rows, bad


def lab_tables(forum_rows, forum_core, rng):
    paths = sorted(glob.glob(os.path.join(LAB, "lab_codes_shard*.tsv")))
    if not paths:
        print("\nLAB  no codes yet")
        return
    codes, bad = load_lab(paths)
    n_sections = sum(1 for _ in open(os.path.join(LAB, "index.tsv"), encoding="utf-8"))
    print(f"\nLAB  sections {n_sections}, coded {len(codes)}, invalid lines {len(bad)}")
    for b in bad[:10]:
        print("  invalid:", *b)
    sample = os.path.join(LAB, "lab_codes_sample.tsv")
    if os.path.exists(sample):
        second, bad2 = load_lab([sample])
        both = [k for k in second if k in codes]
        print(f"  second coder on {len(both)} sections (invalid lines {len(bad2)}): share equal, Cohen's kappa")
        for f in LAB_ALLOWED:
            po, k = analyze.kappa([codes[x][f] for x in both], [second[x][f] for x in both])
            print(f"    {f:7} {po:6.1%}  kappa {k:5.2f}")
        orbit = [k for k in both if codes[k]["target"] in "CDB" and second[k]["target"] in "CDB"]
        print(f"  on the {len(orbit)} of them that both coders gave an orbit statement")
        for f in ("neg", "const", "five", "input", "basis"):
            po, k = analyze.kappa([codes[x][f] for x in orbit], [second[x][f] for x in orbit])
            print(f"    {f:7} {po:6.1%}  kappa {k:5.2f}")
        hold = lambda r: "y" in (r["neg"], r["const"])
        po, k = analyze.kappa([hold(codes[x]) for x in orbit], [hold(second[x]) for x in orbit])
        print(f"    holds on a control (yes or no) {po:6.1%}  kappa {k:5.2f}; first {sum(hold(codes[x]) for x in orbit)}, "
              f"second {sum(hold(second[x]) for x in orbit)} of {len(orbit)}")
    rows = list(codes.values())
    core = [r for r in rows if r["target"] in "CDB"]
    dated = sorted(r["date"] for r in rows if r["date"] != "u")
    print(f"  sections with a date in the header: {len(dated)}, from {dated[0]} to {dated[-1]}")
    print("  method family among all sections: " + "  ".join(f"{f}={sum(r['family'] == f for r in rows)}" for f in FAMILIES))
    print(f"  in one of the five wall families (A-E): {share(sum(r['family'] in 'ABCDE' for r in rows), len(rows))}")
    print(f"  with a statement about Collatz orbits (core): {share(len(core), len(rows))}")
    print(f"  core, holds for 3x-1 or for 3x+k: {share(sum(map(holds, core)), len(core))}")
    print(f"  core, false on both of them:      {share(sum(r['neg'] == r['const'] == 'n' for r in core), len(core))}")
    print(f"  core, false on all three:         {share(sum(r['neg'] == r['const'] == r['five'] == 'n' for r in core), len(core))}")
    print("  separating input among core: " + "  ".join(
        f"{i} {share(sum(r['input'] == i for r in core), len(core))}" for i in INPUTS))
    print(f"  section states a control itself (basis S), core: {share(sum(r['basis'] == 'S' for r in core), len(core))}; "
          f"forum core: {share(sum(r['basis'] == 'S' for r in forum_core), len(forum_core))}")
    out = collections.Counter(r["outcome"] for r in rows)
    work = [r for r in rows if r["outcome"] != "M"]
    print(f"  outcome of the {len(work)} sections that are not summaries: " + "  ".join(
        f"{o} {share(out[o], len(work))}" for o in "KPRN"))
    print("  outcome by family: " + "; ".join(
        f"{f}: " + " ".join(f"{o}{sum(r['family'] == f and r['outcome'] == o for r in work)}" for o in "KPRN")
        for f in FAMILIES))

    print("\nLAB AGAINST FORUM")
    for name, a, b, keys, field in (("family, all items", rows, forum_rows, FAMILIES, "family"),
                                    ("family, core", core, forum_core, FAMILIES, "family"),
                                    ("separating input, core", core, forum_core, INPUTS, "input")):
        labels = [r[field] for r in a] + [r[field] for r in b]
        obs, p = perm_tv(labels, [True] * len(a) + [False] * len(b), keys, rng)
        print(f"  {name}: total variation {obs:.2f}, permutation p = {p:.3f}")
        ca, cb = collections.Counter(r[field] for r in a), collections.Counter(r[field] for r in b)
        print(f"      lab   (n={len(a)}) " + "  ".join(f"{k} {ca[k]} ({ca[k] / len(a):.0%})" for k in keys))
        print(f"      forum (n={len(b)}) " + "  ".join(f"{k} {cb[k]} ({cb[k] / len(b):.0%})" for k in keys))


def lag_table():
    path = os.path.join(LAB, "anticipated.tsv")
    if not os.path.exists(path):
        return
    print("\nLAB CLAIMS AGAINST EARLIER PUBLIC STATEMENTS (days between them)")
    lags = []
    for line in open(path, encoding="utf-8"):
        if line.startswith("#") or not line.strip():
            continue
        claim, lab_date, source, src_date, verdict = line.rstrip("\n").split("\t")
        total = locals().get("total", 0) + 1
        if src_date == "none":
            print(f"    no earlier source  {lab_date}  {verdict:11} {claim[:60]}")
            continue
        d = (datetime.date.fromisoformat(lab_date) - datetime.date.fromisoformat(src_date)).days
        lags.append(d)
        print(f"  {d:4} days  {lab_date} after {src_date}  {verdict:11} {claim[:60]:60} | {source[:58]}")
    lags.sort()
    print(f"  claims {total}; earlier source found for {len(lags)}; "
          f"lag min {lags[0]}, median {lags[len(lags) // 2]}, max {lags[-1]} days")


def main():
    rng = random.Random(SEED)
    meta, codes = forum()
    rows, core = forum_tables(meta, codes, rng)
    lab_tables(rows, core, rng)
    lag_table()


if __name__ == "__main__":
    main()
