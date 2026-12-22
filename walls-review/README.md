# Five walls for the Collatz conjecture

Source and checks for the paper in [`paper/walls-review.tex`](paper/walls-review.tex)
([PDF](paper/walls-review.pdf)).

The paper states the five known limits of the methods used on the Collatz conjecture as theorems in one
framework, proves that one control stands behind all five at once, and derives the condition on a proof: at
least one of its statements is not determined by the five kinds of data, even pooled.

The folders `corpus/` and `census/` are not part of that paper. They hold the data of a separate study, a
census of the Collatz corpus of the forum rStation (428 papers and 224 posts, 19 October to 22 December 2026)
sorted by the five walls, and of the laboratory's ledger. The study is the paper in
[`census/paper/census-convergence.tex`](census/paper/census-convergence.tex)
([PDF](census/paper/census-convergence.pdf); [doi:10.5281/zenodo.25526597](https://doi.org/10.5281/zenodo.25526597)).

## Contents

| Path | What it is |
|---|---|
| `paper/` | The paper: LaTeX source and PDF. |
| `witnesses.py` | Checks every numerical witness in the paper in exact arithmetic. Standard library only. |
| `corpus/rstation_collatz.jsonl` | Index of the corpus: one line per item with number, kind, title, author handle, date and URL. The crawl script also stores each abstract; the published index leaves that field empty. |
| `corpus/crawl_rstation.py` | Builds the index from the forum's public API. |
| `corpus/download_papers.py` | Downloads the full text of the papers into `corpus/papers/`. |
| `corpus/build_extracts.py` | Builds the extracts used in the first coding pass. |
| `census/CODING.md`, `census/CODING_FULL.md` | The coding rules of the first pass and of the full-text pass. |
| `census/codes_shard*.tsv`, `census/codes_sample.tsv` | First-pass codes for all 652 items, and the independent second coding of 100. |
| `census/fullpass/` | Full-text codes for the 210 items the first pass left undetermined, each with a verbatim quotation, and the independent coding of 36 of them (`check.tsv`). |
| `census/fullpass/quote_check.tsv` | For each full-text code, whether its quotation was found in the item text. Written by `analyze.py` when the texts are present. |
| `census/adjudicated.tsv` | The three items whose codes were corrected by hand, with the reason. |
| `census/analyze.py` | Validates the codes, computes agreement, and prints the tables of the census. |
| `census/convergence.py` | Prints the tables of the second paper: the forum by month and by author with intervals, the saturation of methods, the ledger, the ledger against the forum, and the laboratory's results against earlier public statements. |
| `census/lab/LAB_CODING.md` | The coding rules for the laboratory's ledger (`../topology-lab/OPEN_BARRIER.md`, 239 sections). |
| `census/lab/build_extracts.py`, `census/lab/index.tsv` | Splits the ledger into sections and writes the files the coders read; the index of sections. |
| `census/lab/lab_codes_shard*.tsv`, `census/lab/lab_codes_sample.tsv` | Codes for all 239 sections, and the independent second coding of 60. `pilot_shard3.tsv` is the first coding of sections 161 to 239, replaced after the rule on statements about rationals was written into the rules. |
| `census/lab/anticipated.tsv` | The laboratory's six results, their dates, and the earlier public statement of each. |
| `census/paper/` | The second paper: LaTeX source and PDF. |

## Reproduce

```bash
python3 -I -B witnesses.py
```

```bash
cd census && python3 -I -B analyze.py
cd census && python3 -I -B convergence.py
```

```bash
cd paper && pdflatex walls-review.tex && pdflatex walls-review.tex
```

`analyze.py` runs from the files in this repository and prints the same tables with or without the item texts.
Two things need the texts: re-checking that each quotation occurs in its item (without them the recorded result
in `census/fullpass/quote_check.tsv` is used), and the count of papers that mention a control. To fetch the paper
texts (about 18 MB, one request per second):

```bash
cd corpus && python3 -I download_papers.py
```

No script here fetches the post bodies. To re-check quotations from posts, supply `corpus/posts_full.jsonl` with
one JSON object per line, fields `n` (post number) and `text`.

## What is not here

The full texts of the rStation papers and posts belong to their authors. `corpus/papers/` and
`corpus/posts_full.jsonl` are ignored by git and are not redistributed. The index and the codes contain titles,
handles, dates, URLs and short quotations.

## How the census was coded

By language models, not by people, in two passes, with an independent second coding of a sample; the rules are
in `census/CODING.md` and `census/CODING_FULL.md`, and `census/analyze.py` prints the agreement figures. Treat
the percentages as estimates.
