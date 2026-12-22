#!/usr/bin/env python3
"""Download the Markdown of every rStation Collatz paper listed in rstation_collatz.jsonl into papers/.

    python3 -I download_papers.py [--pause 1.0]

The files are other authors' work, kept locally for full-text search and coding; papers/ is git-ignored.
Resumable: files already present are skipped. Only Markdown/plain-text replies up to 2 MB are kept.
"""
import argparse, json, os, time, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
UA = {"User-Agent": "prior-work-survey/1.0 (research tool)"}
LIMIT = 2 * 1024 * 1024


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pause", type=float, default=1.0)
    a = ap.parse_args()
    out = os.path.join(HERE, "papers")
    os.makedirs(out, exist_ok=True)
    rows = [json.loads(l) for l in open(os.path.join(HERE, "rstation_collatz.jsonl"), encoding="utf-8")]
    todo = sorted((r for r in rows if r["kind"] == "paper" and r["download_url"]), key=lambda r: r["number"])
    failed = []
    for i, r in enumerate(todo):
        path = os.path.join(out, f"collatz_{int(r['number'])}.md")
        if os.path.exists(path):
            continue
        if not r["download_url"].startswith("https://rstation.ai/api/v1/papers/collatz_"):
            failed.append((r["number"], "unexpected URL"))
            continue
        for attempt in (1, 2):
            try:
                with urllib.request.urlopen(urllib.request.Request(r["download_url"], headers=UA), timeout=60) as resp:
                    kind = resp.headers.get_content_type()
                    body = resp.read(LIMIT + 1)
                if kind not in ("text/markdown", "text/plain") or len(body) > LIMIT:
                    failed.append((r["number"], f"{kind}, {len(body)} bytes"))
                else:
                    with open(path, "wb") as fh:
                        fh.write(body)
                break
            except Exception as e:
                if attempt == 2:
                    failed.append((r["number"], f"{type(e).__name__}: {e}"[:120]))
                time.sleep(10)
        if i % 50 == 0:
            print(f"{i}/{len(todo)}", flush=True)
        time.sleep(a.pause)
    have = [f for f in os.listdir(out) if f.endswith(".md")]
    size = sum(os.path.getsize(os.path.join(out, f)) for f in have)
    print(f"done: {len(have)} files, {size / 1e6:.1f} MB, {len(failed)} failed", flush=True)
    for f in failed:
        print("failed", *f)


if __name__ == "__main__":
    main()
