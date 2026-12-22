# Session scripts, 2026-12-12

The one-off check scripts written on 2026-12-12 for the entries of
[`../OPEN_BARRIER.md`](../OPEN_BARRIER.md) dated that day, kept as they were
run. They are an archive, not a library: short, uncommented, and with no tests.
The ledger entry that quotes a number is the description of what the script
behind it checks.

## What was changed on the way in

Seven files held an absolute path to the folder they were written in. Those
paths now resolve from the file's own location, and nothing else was edited:
`cmp.py`, `chunk/cyc6.py`, and `chunk/ref71/` `check27.py`, `loops.py`,
`run32.py`, `unrev.py`, `unrev_arc.py`.

After the move, every file was compiled (all 190 pass) and three were run:
`chunk/ref71/loops.py` and `cmp.py` complete, and `chunk/cyc6.py` reaches the
code it loads from `cyc3.py`. No other script has been rerun from this folder.

Left out: solver output, logs, data files and compiled binaries, and a
byte-identical copy of `rewrite_termination.py` that one reader had made.

## How they are run

From `topology-lab/`, under the memory cap:

```bash
python3 -B capped_run.py <cap_gb> <timeout_s> python3 -B -u session_scripts_2026-12-12/<script> [args]
```

The termination drivers in `chunk/dp/` and `chunk/ref71/` take three
arguments: the path of `topology-lab/` (for `rewrite_termination.py`), a work
folder for the solver's files, and the solver's time limit in seconds. They
need `kissat` on the path. Other scripts that read arguments say which in
their first lines. The `.c` files were built with `cc -O2`.

## Which script belongs to which section

Only the mappings below were confirmed when this folder was made. The rest are
grouped by folder name and have not been matched to a section one by one.

| Files | Ledger section |
|---|---|
| `chunk/fft.py` | 61 (Fourier table of the survivor set) |
| `chunk/dp/dp.py`, `dp2.py`, `dp3.py` | 64, 68, 69 (natural matrices on the pair problem) |
| `chunk/dp/lpo.py` | 65 (path order with argument filtering) |
| `chunk/dp/arc.py` | 71 (arctic matrices, original formulation) |
| `chunk/dp/rev.py` | 72 (natural matrices, mirrored formulation) |
| `chunk/dp/arcrev.py`, `arcrev2.py` | 73 (arctic matrices, mirrored formulation) |
| `chunk/dp/arcrev3.py` | 75 (one rule removed) |
| `chunk/need.py`, `chunk/dp/arc4.py` | 76 (counting bound; four-bit runs) |
| `chunk/ref59/`, `ref64/`, `ref68/`, `ref71/` | the independent reads recorded in 63, 67, 70, 74 |

`chunk/dp/arcrev4.py` is broken (a syntax error in the text it builds) and was
never run to completion; Section 76 explains why it was not repaired.

The folders named `ref*`, `chain*`, `jref`, `noteref` at the top level hold the
scripts of other independent readers from the same day; the files at the top
level and the rest of `chunk/` are the first-pass checks for the day's earlier
sections.
