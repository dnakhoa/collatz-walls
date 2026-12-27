# What a proof of the Collatz conjecture must get past: a survey of barrier results

Files that accompany the paper `collatz-barriers-survey.pdf`.

The paper gives one definition of a barrier to a proof of the Collatz conjecture, seven numbered walls with a theorem
for each, and the statements of 222 sources placed under them, with dates. Every table of sources in the paper is
generated from the records in this folder, so a reader can check a row or add one.

## Contents

| Path | What it is |
|---|---|
| `collatz-barriers-survey.pdf` | The paper. |
| `paper/` | LaTeX source. `main.tex` is the paper; `main-noopt.tex` is a variant without the optional rows. `refs.bib`, `numbers.tex` and `app-sources.tex` are generated. |
| `records/*.jsonl` | One JSON record for each source: authors, title, venue, URL, the version that was read, the date it first became public, what the source says about its use of AI, how much of it was read, and its statements. Each statement has a kind, the statement in the notation of the paper, where it is in the source, the control it uses, how the source supports it, and the earlier work it credits. |
| `records/corrections.jsonl` | Corrections made when the records were compared with the sources a second time. A later line replaces the non-empty fields of the record with the same id. |
| `exclude.txt` | Ids of records that are left out (duplicates). |
| `build_tables.py` | Reads the records and the corrections and writes `tables/*.csv`, `paper/numbers.tex`, `paper/refs.bib` and `paper/app-sources.tex`. Python 3, standard library only. |
| `tables/sources.csv` | One row for each source. |
| `tables/statements.csv` | One row for each of the 1018 statements. |
| `tables/citations.csv` | Which source cites which. |

## To rebuild

```
python3 build_tables.py
cd paper && pdflatex main && bibtex main && pdflatex main && pdflatex main
```

## Reading the records

- `kind` is one of `W1` to `W5` (the walls of the first classification; the paper's Walls 6 and 7 were added later and
  their statements have the kinds `test`, `other`, `divergence` or `framework`), `pooled`, `crossing`, `test`, `divergence`,
  `framework`, `heuristic`, `objection`, `census`, `other`.
- `proof_status` is the support the source itself gives: `lean`, `written`, `computation`, `claimed`, `cited`, `heuristic`.
  It is not a judgement of this survey. Where the survey checked a proof or recomputed a witness, the paper marks the row.
- `first_public` says which evidence the date rests on (a version date, a commit date, a post date).
- A few notes refer to "the first list of sources", the list of works from which the survey started.

## Limits

The search has stated limits; Section 5 of the paper lists them. A record says how much of its source was read. The
statements were extracted with the help of generative AI tools and compared with their sources a second time; the paper
has a disclosure statement.

## Licence

Text, records and tables: CC BY 4.0. `build_tables.py`: MIT.
