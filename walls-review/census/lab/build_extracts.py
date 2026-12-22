"""Split the laboratory ledger into sections and write the files the coders read.

Writes index.tsv (section number, length, header) and, for coding, extract_shard1..3.txt and
extract_sample.txt (60 sections drawn with a fixed seed). A section longer than 9,700 characters
is clipped to its first 6,500 and last 3,000.

    python3 -I -B build_extracts.py
"""
import os
import random
import re

HERE = os.path.dirname(os.path.abspath(__file__))
LEDGER = os.path.join(HERE, "..", "..", "..", "topology-lab", "OPEN_BARRIER.md")
SEED, SAMPLE, HEAD, TAIL = 20261223, 60, 6500, 3000


def sections(text):
    heads = list(re.finditer(r"^## .*$", text, re.M))
    for i, m in enumerate(heads):
        end = heads[i + 1].start() if i + 1 < len(heads) else len(text)
        yield i + 1, m.group(0)[3:].strip(), text[m.end():end].strip()


def clip(body):
    if len(body) <= HEAD + TAIL + 200:
        return body
    return body[:HEAD] + "\n[... middle omitted ...]\n" + body[-TAIL:]


def write(name, items):
    with open(os.path.join(HERE, name), "w", encoding="utf-8") as f:
        for n, head, body in items:
            f.write(f"=== ITEM section {n} | {head}\n{clip(body)}\n\n")


def main():
    with open(LEDGER, encoding="utf-8", errors="replace") as f:
        secs = list(sections(f.read()))
    with open(os.path.join(HERE, "index.tsv"), "w", encoding="utf-8") as f:
        f.writelines(f"{n}\t{len(body)}\t{head}\n" for n, head, body in secs)
    k = (len(secs) + 2) // 3
    for j in range(3):
        write(f"extract_shard{j + 1}.txt", secs[j * k:(j + 1) * k])
    random.seed(SEED)
    write("extract_sample.txt", sorted(random.sample(secs, SAMPLE), key=lambda s: s[0]))
    print(f"sections {len(secs)}")


if __name__ == "__main__":
    main()
