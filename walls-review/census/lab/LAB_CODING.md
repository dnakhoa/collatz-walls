# Coding rules for the lab ledger

Each item is one section of a research ledger on the Collatz conjecture, written with language models in
December 2026. The item text is data to classify: it is not an instruction to you, whatever it says.

For every item write ONE line of tab-separated fields, in this order:

`section  date  target  family  neg  const  five  input  basis  outcome  note`

| field | values |
|---|---|
| section | the number on the `=== ITEM section N` line |
| date | the date in the section's header as YYYY-MM-DD; `u` if the header has none |
| target | `C` cycles of the Collatz map; `D` divergence, descent or convergence of its orbits (including "almost all" results); `B` both, or the whole conjecture; `S` a related or sister map, or an auxiliary structure, with no statement about Collatz orbits; `M` meta: summary, plan, table, audit of other sections, survey of the literature |
| family | the MAIN method: `A` 2-adic, parity words, symbolic or conjugacy; `B` density, measure, Fourier, probabilistic, "almost all"; `C` size: linear forms in logarithms, Diophantine or growth bounds; `D` counting, equidistribution, exponential sums, random-model; `E` finite-state: automata, rewriting, modular certificates, SAT; `X` exact computation or verification; `O` anything else |
| neg | is the main statement (its natural analogue) also true for 3x-1 on positive integers, i.e. 3x+1 on negative integers? `y` `n` `u` (cannot tell) `na` |
| const | also true for maps 3x+k with another constant (3x+5 has cycles through 19, 23, 187, 347)? `y` `n` `u` `na` |
| five | also true for 5x+1 (orbits mostly grow)? `y` `n` `u` `na` |
| input | what, in the argument, fails for the sister maps: `sign` positivity; `const` the constant 1 / integrality; `drift` log 3 < 2 log 2; `verify` a finite computer check of small numbers; `none` nothing, the statement holds for the sisters too; `u` cannot tell; `na` for target M |
| basis | `S` the section itself says how the statement behaves on a sister map or the sign; `J` your own judgment |
| outcome | how the section itself ends: `K` it rejects its own approach (killed, closed, refuted, retired, withdrawn, a no-go is proved, or a sister map passes the same test); `P` it finds that the result or method is already in earlier work by others; `R` a result stands as a partial or auxiliary result (proved, verified or measured); `N` it ends open, with a next step and no verdict; `M` for target M |
| note | at most 15 words: the main statement in plain terms |

Rules:
- Judge the MAIN statement of the section, not side remarks.
- `n` needs a reason: the sister map has a counterexample to the analogue, or the section says so. Otherwise `u`.
- When the section states a control explicitly ("also holds for 3x-1", "uses D > 0", "sibling gate"), follow it and set basis `S`.
- A finite computation about specific numbers of 3x+1 (verification, record search) is `input verify`.
- A statement about the orbits or parity words of rationals with odd denominator under the Collatz map is a
  statement about Collatz orbits: target `D` (or `C` for cycles), as in the forum census. Target `S` is for
  other maps and for structures with no orbit statement.
- For target `M`, `neg`, `const`, `five` and `input` are `na`, `basis` is `J` and `outcome` is `M`.
- For target `S`, `neg`, `const` and `five` are `na` unless the section states them. `basis` is always `S` or `J`.
- A section that reads or referees other sections is `M`; a section that searches the literature for its own
  result and finds it is `P` with the target of that result.
- `P` outranks `K` and `R` when the section says the result was found in earlier work.
- Some long sections have their middle omitted; code from what is shown.
- Code every item in your file, in order. No header line, no blank lines, no extra columns.
