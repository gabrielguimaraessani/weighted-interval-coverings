# Reproducing the direct counts

This is the single-rule reference implementation for the finite interval model.
It takes a pair `(m, rule)`, builds its intervals and counts the connected
components of their union. Each output record includes **every exact band
endpoint**, so the comparison with the proposed formula can be performed
separately.

Run the commands from the repository root with Python 3.12 and the standard
library. Retain assertions by leaving Python optimization off. All programs
write their results to standard output. The examples use temporary output
names so that the archived files under `results/` stay intact.

## Quick check

```sh
python3 -B experiments/test_model.py -v
python3 -B experiments/counts.py --demo > demo.json
python3 -B experiments/summarize.py demo.json --expect demo
```

At `m=85` the direct counts are 5, 5, 5, 5, 6 in the order 214, 224, 241,
242, 244. The unit tests check the arithmetic, simultaneous step tables,
a touching pair of projected pieces, two direct enumerations and the
archived sample.

## Exact sample and one-off runs

```sh
python3 -B experiments/counts.py --sample --workers 4 > sample.json
python3 -B experiments/summarize.py sample.json --expect sample > sample.csv
python3 -B experiments/counts.py --m 338 --rule 244 > one.json
python3 -B experiments/summarize.py one.json
```

The sample evaluates all five rules at 85, 336, 337 and 338, then rule 244 at
347 and 363. The archive contains `results/counts_sample.json` and
`results/counts_sample.csv`. To compare regenerated data on any platform,
the following command checks the full JSON structure, including every
endpoint.

```sh
python3 -c "import json; from pathlib import Path; load=lambda name: json.loads(Path(name).read_text()); assert load('sample.json') == load('results/counts_sample.json')"
```

The default is one process. Each additional worker needs its own memory.
Independent processes preserve the same deterministic case order. A direct
run for all 1,270 input pairs from 84 through 337 can be substantially slower
than the sample.

```sh
python3 -B experiments/counts.py --window --workers 4 > direct_window.json
python3 -B experiments/summarize.py direct_window.json --expect window > direct_window.csv
```

## Data format

The JSON root contains `n=2` and a list `cases`. Each case records the
integer `m`, the string `rule`, `D=4m(m+2)`, the observed `count`, and
`bands` in increasing order. Each band is a pair of endpoints. A triple
`[a,b,c]` represents the exact number `(a+b*sqrt(D))/c` with positive
denominator. Preserve arbitrary-size integers when parsing these records.
Some coefficients exceed the exact integer range of a binary64 float.

`summarize.py` first checks the case list and the endpoint representation,
domain bound, positive lengths, strict separation and agreement between the
count and the number of bands. It then appends the proposed upper-band
count, correction and total. A mismatch has `match=0` and produces a
nonzero exit code after the CSV is written. The comparison table occurs
only in the postprocessor. A successful comparison provides finite evidence
for the conjecture and does not establish a statement for every integer.

## From a rule to a count

- `quadratico.Quad` stores the coefficient triples. Its field parameter
  `D` is shared by one Python process. Do not keep live values across calls
  to `Quad.corpo(D)` that switch fields. To compare different instances,
  store their coefficients and radicand as in the JSON file.
- `celulas.padroes` builds the admissible joint maps modulo four.
  A row's maximum step bounds its candidate window. When the phase
  conditions are tested, all active steps come from one map at a time.
- `celulas.etapas` generates time slices and rows. The computational
  radicand is `D=4m(m+2)`, so `lambda=(2m+sqrt(D))/(2m)`.
- `celulas.bandas(m, 2, rule)` applies the weight and competitor bounds,
  projects the windows and merges closed intervals. Always pass the rule
  explicitly. The inherited default `248` is outside the present study.
- `celulas.fases` splits at step boundaries. For three active rows,
  `tripla` uses the determinant relation. For larger lists, `muitas`
  enumerates translates after a shear and calls `projetar` to eliminate
  the two phase coordinates.
- `quadratico.unir` merges intervals with a shared endpoint. Degenerate
  time windows are discarded before taking the closure.
- `celulas.get_stage_cells(stages_map, mapas, i, target_q)` retains
  individual index labels for the target `(1,target_q)` with
  `target_q >= 1`. It includes pieces already covered by other cells.
  The returned tuples are `(j, left, right, maximum_step)`. The number of
  tuples need not equal the number of connected components of that cell.

The direct counter and the labelled cell diagnostics share arithmetic and
phase projection. Their agreement does not constitute a second independent
implementation of those routines.
