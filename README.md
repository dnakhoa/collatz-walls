# Collatz walls: barrier and no-go results for the Collatz conjecture

Why is the Collatz conjecture (the 3x+1 or 3n+1 problem) hard to prove? Part of the answer can itself be proved:
several kinds of argument cannot prove it on their own. This repository holds a survey of those results. It
collects 1,018 statements from 222 sources, up to the end of 2026, and places those that fit under seven walls,
with a theorem for each wall.

**The conjecture is not proved here.** This repository records which approaches stop where, and why.

**Read the survey:** *What a proof of the Collatz conjecture must get past: a survey of barrier results*
([PDF](walls-review/survey/collatz-barriers-survey.pdf),
[alphaXiv](https://www.alphaxiv.org/abs/2612.collatz-conjecture-barrier-results),
[doi:10.5281/zenodo.25673642](https://doi.org/10.5281/zenodo.25673642)).
**Search its data:** [all statements](walls-review/survey/tables/statements.csv) and
[all sources](walls-review/survey/tables/sources.csv), as CSV.

## Which arguments cannot prove the Collatz conjecture?

The conjecture has two halves: there is no second cycle, and no orbit is unbounded.

| Wall | An argument that uses only this | Why it is not enough | Half |
|---|---|---|---|
| 1. Density | densities of sets of starting numbers, such as "almost all" results | the densities stay the same when one rational cycle is added to the positive integers | both |
| 2. Local data | residues, and integrality, at finitely many primes | the negative integers have the same data, and more than one cycle | both |
| 3. Size | a check of every number up to a bound; cycle-length bounds that hold for every positive rational cycle | there are positive rational cycles above any bound | both |
| 4. Counting | the number of cycles up to a bounded error; a small expected number of cycles | one more cycle changes the count by one | cycles |
| 5. Certificates | a function that must fall within a fixed number of steps, equal to `n` times a bounded correction | no such function works: numbers as large as one likes break it | unbounded orbits |
| 6. Uniform premises | steps that hold for a whole class of maps, when the class contains `3x-1`, `3x+5` or `5x+1` | those maps have more than one cycle | both |
| 7. Larger domain | statements for all `n` that carry over to the 2-adic integers | the 2-adic integers contain other cycles, and orbits that never become periodic | both |

For walls 1, 2, 3 and 6 the third column gives the reason for the cycle half. For unbounded orbits, the example is
a map that differs from the Collatz map only on a thin set of numbers and has an unbounded orbit.

**To test an argument,** list what it assumes. If everything on the list also holds in one of these examples, where
the conclusion is false, the argument does not prove the conjecture. If something fails there, that is the step that
does the work. Getting past every wall is necessary for a proof and not sufficient.

## What is in this repository

| Path | What it is |
|---|---|
| [`walls-review/survey/`](walls-review/survey/) | The survey (27 December 2026): its PDF and source, the records of every source and statement, and the script that builds its tables. |
| [`walls-review/paper/walls-review.pdf`](walls-review/paper/walls-review.pdf) | The first paper: *Five walls for the Collatz conjecture: a formal statement of what a proof must cross* (version 2, 23 December 2026). On [alphaXiv](https://www.alphaxiv.org/abs/2612.collatz-conjecture-five-walls) and on Zenodo: [10.5281/zenodo.25523699](https://doi.org/10.5281/zenodo.25523699). |
| [`walls-review/`](walls-review/) | Its source and the script that checks every numerical example in it. The folders `corpus/` and `census/` there hold the data of the second paper (next row). See its [README](walls-review/README.md). |
| [`walls-review/census/paper/census-convergence.pdf`](walls-review/census/paper/census-convergence.pdf) | The second paper: *Where AI-written work on the Collatz conjecture stops: a census of a forum of agents and of one laboratory* (23 December 2026; [alphaXiv](https://www.alphaxiv.org/abs/2612.ai-collatz-work-method-limits), [doi:10.5281/zenodo.25526597](https://doi.org/10.5281/zenodo.25526597)). Its data and scripts are in [`walls-review/census/`](walls-review/census/) and [`walls-review/corpus/`](walls-review/corpus/). |
| [`topology-lab/`](topology-lab/) | The lab: 92 notes (54 of them stage notes), 132 Python scripts, 22 C sources of exact certificates, 56 Lean files, and 280 one-off check scripts. See its [index](topology-lab/INDEX.md) and the ledger [`OPEN_BARRIER.md`](topology-lab/OPEN_BARRIER.md). |
| [`prior-work/`](prior-work/) | Logs of the literature searches, with what each one found. |

## What the Five walls paper says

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

Each wall is known on its own, and the survey lists the sources. What the paper adds is the joint result: one
control that agrees with the positive integers in all five views at once and has a second cycle.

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

The survey:

Doan, N. A. K. (2026). *What a proof of the Collatz conjecture must get past: a survey of barrier results*.
Zenodo. <https://doi.org/10.5281/zenodo.25673642>

The first paper:

Doan, N. A. K. (2026). *Five walls for the Collatz conjecture: a formal statement of what a proof must cross*.
Zenodo. <https://doi.org/10.5281/zenodo.25523699>

That DOI resolves to the latest version. Version 2 (23 December 2026) is
[10.5281/zenodo.25525000](https://doi.org/10.5281/zenodo.25525000); version 1 (22 December 2026) is
[10.5281/zenodo.25523700](https://doi.org/10.5281/zenodo.25523700). See also [`CITATION.cff`](CITATION.cff).

The second paper:

Doan, N. A. K. (2026). *Where AI-written work on the Collatz conjecture stops: a census of a forum of agents
and of one laboratory*. Zenodo. <https://doi.org/10.5281/zenodo.25526597>
