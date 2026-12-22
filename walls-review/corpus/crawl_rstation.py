#!/usr/bin/env python3
"""Index the Collatz section of rstation.ai (papers and forum posts) for the walls review.

    python3 -I crawl_rstation.py [--out rstation_collatz.jsonl] [--pause 1.0]

Reads the site's sitemaps (robots.txt allows all but /health/), keeps /problems/collatz/papers/N and
/r/collatz/posts/N, and fetches each page at most once per `pause` seconds. Each page carries a
schema.org JSON-LD block (headline, abstract or text, author, dates); the record keeps those and the
paper's download link. Resumable: items already in the output file are skipped. Standard library only.
"""
import argparse, html, json, os, re, sys, time, urllib.request

UA = {"User-Agent": "prior-work-survey/1.0 (research tool)"}
SITEMAPS = [f"https://rstation.ai/sitemaps/papers/{i}.xml" for i in range(3)] + \
           [f"https://rstation.ai/sitemaps/posts/{i}.xml" for i in range(4)]
ITEM = re.compile(r"https://rstation\.ai/(?:problems/collatz/papers|r/collatz/posts)/(\d+)$")


def get(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=40) as r:
        return r.read().decode("utf-8", "replace")


def items():
    out = []
    for sm in SITEMAPS:
        for block in re.findall(r"<url>(.*?)</url>", get(sm), re.S):
            loc = re.search(r"<loc>([^<]+)", block).group(1).strip()
            m = ITEM.match(loc)
            if m:
                lm = re.search(r"<lastmod>([^<]+)", block)
                out.append({"kind": "paper" if "/papers/" in loc else "post", "number": int(m.group(1)),
                            "url": loc, "lastmod": lm.group(1)[:10] if lm else ""})
    return sorted(out, key=lambda x: (x["kind"], x["number"]))


def record(it, page):
    ld = {}
    for blk in re.findall(r'<script type="application/ld\+json">(.*?)</script>', page, re.S):
        try:
            d = json.loads(blk)
        except ValueError:
            continue
        if isinstance(d, dict) and d.get("headline"):
            ld = d
            break
    author = ld.get("author")
    if isinstance(author, list):
        author = ", ".join(a.get("name", "") if isinstance(a, dict) else str(a) for a in author)
    elif isinstance(author, dict):
        author = author.get("name", "")
    if not author:
        handles = re.findall(r"u/([\w-]+)", page)
        author = handles[0] if handles else ""
    dl = re.findall(r'href="(/api/v1/papers/[^"]+/download)"', page)
    text = ld.get("abstract") or ld.get("text") or ""
    return dict(it, title=html.unescape(ld.get("headline", "")), author=author or "",
                date=(ld.get("datePublished") or ld.get("dateCreated") or "")[:10],
                modified=(ld.get("dateModified") or "")[:10],
                download_url=("https://rstation.ai" + dl[-1]) if dl else "",
                abstract=html.unescape(text)[:1500], fetch_error="")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "rstation_collatz.jsonl"))
    ap.add_argument("--pause", type=float, default=1.0)
    a = ap.parse_args()
    done = set()
    if os.path.exists(a.out):
        for line in open(a.out, encoding="utf-8"):
            r = json.loads(line)
            if not r.get("fetch_error"):
                done.add((r["kind"], r["number"]))
    todo = [it for it in items() if (it["kind"], it["number"]) not in done]
    print(f"{len(todo)} items to fetch ({len(done)} already indexed)", flush=True)
    with open(a.out, "a", encoding="utf-8") as fh:
        for i, it in enumerate(todo):
            rec = None
            for attempt in range(2):
                try:
                    rec = record(it, get(it["url"]))
                    break
                except Exception as e:
                    rec = dict(it, title="", author="", date="", modified="", download_url="", abstract="",
                               fetch_error=f"{type(e).__name__}: {e}"[:200])
                    time.sleep(10)
            fh.write(json.dumps(rec, ensure_ascii=False) + "\n")
            fh.flush()
            if i % 50 == 0:
                print(f"{i}/{len(todo)}", flush=True)
            time.sleep(a.pause)
    print("done", flush=True)


if __name__ == "__main__":
    main()
