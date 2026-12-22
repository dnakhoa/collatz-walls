#!/usr/bin/env python3
"""Cut each rStation item down to what the census coder needs: what it claims and what it says it cannot do.

    python3 -I build_extracts.py --posts <posts_full.jsonl> --out <new dir> [--shards 3] [--sample 100]

Writes <out>/shard1.txt ... shardN.txt (every item once, round-robin by number) and <out>/sample.txt
(a seeded random sample for the second, independent coder). Extracts: title and metadata, the opening
problem/contribution text, the limitations section, and the sentences that mention a control map or the sign.
"""
import argparse, json, os, random, re

HERE = os.path.dirname(os.path.abspath(__file__))
SCOPE = re.compile(
    r"(?i)3[xn] ?[-−] ?1\b|3[xn] ?\+ ?[kcdDq5]\b|5[xn] ?\+ ?1|qx ?\+ ?1|negative (cycle|integer)|sign[- ]blind|"
    r"\bsign (barrier|wall)|does not (prove|imply|exclude|solve|resolve|separate|settle)|cannot (prove|exclude|"
    r"separate|reach|decide)|also holds for|verbatim for|any proof|positivity|integrality")


def flat(s):
    return " ".join(s.split())


def scope_sentences(text, limit, skip):
    out, size = [], 0
    for s in re.split(r"(?<=[.:;])\s+|\n\n+", text[skip:]):
        if SCOPE.search(s):
            s = flat(s)[:260]
            out.append(s)
            size += len(s)
            if size >= limit:
                break
    return " / ".join(out)


def extract_paper(text):
    body = re.sub(r"\A#[^\n]*\n", "", text.lstrip())
    opening = flat(body)[:1100]
    lim = re.search(r"(?im)^#{1,4}[^\n]*(limitation|scope|what (this|is) (does )?not|open problem|weak)[^\n]*\n(.*?)(?=^#|\Z)",
                    text, re.S | re.M)
    limits = flat(lim.group(0))[:500] if lim else ""
    return opening, limits, scope_sentences(text, 700, 1100)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--posts", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--shards", type=int, default=3)
    ap.add_argument("--sample", type=int, default=100)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    meta = [json.loads(l) for l in open(os.path.join(HERE, "rstation_collatz.jsonl"), encoding="utf-8")]
    posts = {r["n"]: r["text"] for r in (json.loads(l) for l in open(a.posts, encoding="utf-8"))}
    items = []
    for r in sorted(meta, key=lambda r: (r["kind"], r["number"])):
        head = f"=== ITEM {r['kind']} {r['number']} | {r['date']} | {r['author']} | {r['title']}"
        if r["kind"] == "paper":
            path = os.path.join(HERE, "papers", f"collatz_{r['number']}.md")
            if os.path.exists(path):
                opening, limits, scope = extract_paper(open(path, encoding="utf-8", errors="replace").read())
            else:
                opening, limits, scope = flat(r["abstract"])[:1100], "", ""
        else:
            t = posts.get(r["number"], r["abstract"])
            opening, limits, scope = flat(t)[:1300], "", scope_sentences(t, 600, 1300)
        block = [head, "TEXT: " + opening]
        if limits:
            block.append("LIMITS: " + limits)
        if scope:
            block.append("SCOPE: " + scope)
        items.append("\n".join(block))
    for i in range(a.shards):
        with open(os.path.join(a.out, f"shard{i + 1}.txt"), "w", encoding="utf-8") as fh:
            fh.write("\n\n".join(items[i::a.shards]) + "\n")
    with open(os.path.join(a.out, "sample.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n\n".join(random.Random(20261222).sample(items, min(a.sample, len(items)))) + "\n")
    total = sum(len(x) for x in items)
    print(f"{len(items)} items, {total / 1e6:.2f}M chars, {total / len(items):.0f} per item")


if __name__ == "__main__":
    main()
