# Five walls for the Collatz conjecture

Source, data and checks for the review paper in [`paper/walls-review.tex`](paper/walls-review.tex)
([PDF](paper/walls-review.pdf)).

The paper states five known limits of the methods used on the Collatz conjecture in one framework, proves a joint
barrier for the cycle half, and sorts the Collatz corpus of the forum rStation (428 papers and 224 posts,
19 October to 22 December 2026) by those limits.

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
| `census/analyze.py` | Validates the codes, computes agreement, and prints every table and figure quoted in the paper. |

## Reproduce

```bash
python3 -I -B witnesses.py
```

```bash
cd census && python3 -I -B analyze.py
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

By language models, not by people; see Section 6 of the paper for the procedure, the agreement figures and the
known ambiguities of the rules. Treat the percentages as estimates.
