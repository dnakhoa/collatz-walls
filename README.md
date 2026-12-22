# Collatz walls

A review paper on the known limits of the methods used on the Collatz conjecture, a census of AI-written work
on the conjecture, and the working notes of the exploration that led to both.

**The conjecture is not proved here.** This repository records which approaches stop where, and why.

## Start here

| Path | What it is |
|---|---|
| [`walls-review/paper/walls-review.pdf`](walls-review/paper/walls-review.pdf) | The paper: *Five walls for the Collatz conjecture: controls for the cycle half, and a census of AI-written work* (draft, 22 December 2026). |
| [`walls-review/`](walls-review/) | Its source, the script that checks every numerical witness in it, and the census data. See its [README](walls-review/README.md). |
| [`topology-lab/`](topology-lab/) | The lab: 92 notes (54 of them stage notes), 132 Python scripts, 22 C sources of exact certificates, 56 Lean files, and 280 one-off check scripts. See its [index](topology-lab/INDEX.md) and the ledger [`OPEN_BARRIER.md`](topology-lab/OPEN_BARRIER.md). |
| [`prior-work/`](prior-work/) | Logs of the literature searches, with what each one found. |

## What the paper says

- Five limits of the usual methods are well known: density cannot see a set of density zero, the 2-adic
  dynamics cannot see the sign, size bounds cannot see divisibility, an expected count below one is not a proof
  of absence, and finite-state descent certificates do not exist.
- For cycles they can be stated jointly. For every finite set of primes `S` and every bound `X0`, the positive
  integers with one rational cycle added agree with the positive integers in the density of every parity word,
  the 2-adic residues of large elements, the sign, the least element, integrality at `S`, and every number up
  to `X0`. So these data do not determine whether there is a second cycle.
- A proof therefore needs one input that fails for the negative integers and one that fails for these controls,
  such as integrality at all primes. The known theorems on cycles get the second from the inequality
  `|N| >= 2^v2(N)` for a nonzero integer. That a proof must contain such a step is an observation, not a theorem.
- For divergent orbits no control of this kind is known.
- Of the 134 items on the forum rStation that address cycles (19 October to 22 December 2026), the main
  statement was judged to hold also for `3n-1` or for every `3n+k` in 54, to fail for both in 19, and could not
  be judged for either in 42. Language models did the judging, with moderate agreement.

## What is new and what is not

The ideas are not new. Testing a whole toolkit against the maps `3n+k` at once was posted on rStation in October
2026, rational cycles above any height are in a forum paper of November 2026 and, as bounds, in Eliahou (1993)
and Halbeisen and Hungerbuhler (1997), and the single limits are classical. The paper credits these. What it
adds is the joint statement with definitions, a condition at finitely many primes in the construction of large
rational cycles, and the census.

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
cd walls-review/census && python3 -I -B analyze.py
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

The notes, the scripts, the paper and the census codes were written with large language models, directed and
checked by the author. The paper describes how the census was coded and what the model reviews of its proofs
found. The proofs have not been refereed by a mathematician.

## What is not here

The full texts of the rStation papers and posts belong to their authors and are not redistributed. The index
in `walls-review/corpus/` holds titles, handles, dates and URLs, and the census codes hold short quotations.

## Licence

Code is under the MIT licence ([`LICENSE`](LICENSE)). Text, data and the paper are under Creative Commons
Attribution 4.0 ([`LICENSE-TEXT.md`](LICENSE-TEXT.md)).

## Cite

See [`CITATION.cff`](CITATION.cff).
