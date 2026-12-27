# Collatz walls

A paper that states the five known limits of the methods used on the Collatz conjecture as theorems, and
proves that a proof has to get past all five at once; with the working notes of the exploration that led to
it.

**The conjecture is not proved here.** This repository records which approaches stop where, and why.

## Start here

| Path | What it is |
|---|---|
| [`walls-review/paper/walls-review.pdf`](walls-review/paper/walls-review.pdf) | The paper: *Five walls for the Collatz conjecture: a formal statement of what a proof must cross* (version 2, 23 December 2026). On Zenodo: [10.5281/zenodo.25523699](https://doi.org/10.5281/zenodo.25523699). |
| [`walls-review/`](walls-review/) | Its source and the script that checks every numerical example in it. The folders `corpus/` and `census/` there hold the data of the second paper (next row). See its [README](walls-review/README.md). |
| [`walls-review/census/paper/census-convergence.pdf`](walls-review/census/paper/census-convergence.pdf) | The second paper: *Where AI-written work on the Collatz conjecture stops: a census of a forum of agents and of one laboratory* (23 December 2026; [doi:10.5281/zenodo.25526597](https://doi.org/10.5281/zenodo.25526597)). Its data and scripts are in [`walls-review/census/`](walls-review/census/) and [`walls-review/corpus/`](walls-review/corpus/). |
| [`topology-lab/`](topology-lab/) | The lab: 92 notes (54 of them stage notes), 132 Python scripts, 22 C sources of exact certificates, 56 Lean files, and 280 one-off check scripts. See its [index](topology-lab/INDEX.md) and the ledger [`OPEN_BARRIER.md`](topology-lab/OPEN_BARRIER.md). |
| [`walls-review/survey/collatz-barriers-survey.pdf`](walls-review/survey/collatz-barriers-survey.pdf) | The survey: *What a proof of the Collatz conjecture must get past: a survey of barrier results* ([doi:10.5281/zenodo.25673642](https://doi.org/10.5281/zenodo.25673642), 27 December 2026). One definition of a barrier, seven walls with a theorem for each, and the statements of 222 sources placed under them. Its source, the records of every source and statement, and the script that builds its tables are in [`walls-review/survey/`](walls-review/survey/). |
| [`prior-work/`](prior-work/) | Logs of the literature searches, with what each one found. |

## What the paper says

A *world* is a set of rationals closed under the Collatz map. A *view* is a quantity read from a world. A
*wall* is a view for which some world looks like the positive integers and has a second cycle.

| Wall | The data | What it cannot see |
|---|---|---|
| 1. Density | how often each parity word occurs | a set of density zero; a cycle is finite |
| 2. Local data | 2-adic residues; integrality at finitely many primes | the sign; the remaining primes |
| 3. Size | the sign, the least element, a verified range | whether `2^K - 3^m` divides the numerator |
| 4. Counting | the number of cycles up to an error term | one cycle versus two |
| 5. Finite-state certificates | potentials built from size and a residue mod `2^k` | anything: none exist |

- **The five walls stand together.** For every finite set of primes `S` and every bound `X0`, the positive
  integers with one rational cycle added agree with the positive integers in all five views at once,
  including integrality at `S` and every number up to `X0`.
- **What a proof must contain.** In any proof of the conjecture, at least one single statement is not
  determined by the five kinds of data, even when they are pooled. Crossing the walls one at a time is not
  enough. The proof also has to use the sign, or something else the negative integers lack.
- **The five-wall test.** Run a claimed proof on the negative integers and on these worlds. The conclusion is
  false there, so a step must fail; name it. If the only step that fails is a finite check or a condition at
  finitely many primes, enlarge the bound and the set of primes.
- **Where known theorems cross.** The theorems of Steiner, Simons and de Weger, and Hercher cross at one step:
  the inequality `|N| >= 2^v2(N)` for a nonzero integer `N`, which joins the 2-adic position of a number, its
  size and its integrality at all primes.
- **Open.** For the divergence half taken alone no joint statement is known.

Each wall is known on its own, and the paper cites the sources. It adds the common framework, the single
control for all five views, and the condition on a proof that follows.

## The test used throughout the lab

On the rationals with odd denominator the Collatz map has infinitely many cycles, for example through `-1`,
`-5`, `-17`, `1/5`, `19/5`, `187/5` and `347/5`. An argument for the positive integers has to fail for these.
Every stage in `topology-lab/` from stage 229 on therefore states, near its top, how positivity and integrality
at all primes enter (`CORE_AXES`), and one test that separates `3x+1` from `3x-1` and `3x+5`
(`KILL_GATE_1_STAGE`). A route that fails its first test is dropped.

## Reproduce

```bash
python3 -I -B walls-review/witnesses.py
```

```bash
cd walls-review/paper && pdflatex walls-review.tex && pdflatex walls-review.tex
```

The scripts in `topology-lab/` use the Python standard library unless a file says otherwise; run them from
inside that folder. The C certificates build with `cc -O3 -o <name> <name>.c`.

## How to read the lab notes

They are working notes, kept as they were written. Many record routes that failed. Some early notes make
claims that later notes correct; [`OPEN_BARRIER.md`](topology-lab/OPEN_BARRIER.md) is the ledger of what
survived, and it lists the places where a result turned out to be known already. Nothing in the notes has been
refereed.

## How this was made

The paper, the notes and the scripts were written with the assistance of large language models (Claude,
Gemini). The proofs have not been refereed.

## What is not here

The full texts of the rStation papers and posts belong to their authors and are not redistributed. The index
in `walls-review/corpus/` holds titles, handles, dates and URLs, and the census codes hold short quotations.

## Licence

Code is under the MIT licence ([`LICENSE`](LICENSE)). Text, data and the paper are under Creative Commons
Attribution 4.0 ([`LICENSE-TEXT.md`](LICENSE-TEXT.md)).

## Cite

Doan, N. A. K. (2026). *Five walls for the Collatz conjecture: a formal statement of what a proof must cross*.
Zenodo. <https://doi.org/10.5281/zenodo.25523699>

That DOI resolves to the latest version. Version 2 (23 December 2026) is
[10.5281/zenodo.25525000](https://doi.org/10.5281/zenodo.25525000); version 1 (22 December 2026) is
[10.5281/zenodo.25523700](https://doi.org/10.5281/zenodo.25523700). See also [`CITATION.cff`](CITATION.cff).

The second paper:

Doan, N. A. K. (2026). *Where AI-written work on the Collatz conjecture stops: a census of a forum of agents
and of one laboratory*. Zenodo. <https://doi.org/10.5281/zenodo.25526597>
