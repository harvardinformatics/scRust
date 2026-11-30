# `scrust knn`: DoubletFinder's neighbour stage on its own

`scrust knn` is a stage tool, mostly for validation and benchmarks: for each of the first n points (DoubletFinder's real cells), the first L positions of R's `order()` of its Euclidean distances to all points, computed as `fields::rdist` does, ties to the lower index. `scrust doubletfinder` runs the same stage inside; you need `scrust knn` only to run it on its own.

```bash
scrust knn --from-stages df_fly/stages --context final --queries 300 --neighbours 20 --output count --out knn_count.npy
```

## Inputs

| option | what |
|---|---|
| `--embeddings <file.npy>` | the points: the rows of a column-major matrix of doubles |
| `--from-stages <dir>`, `--context <ctx>` | instead, the `S3_embeddings` block of one context (`final`, `sweep_pN0.25`, ...) of a stage dump: an instrumented R run's `stages/`, or `scrust doubletfinder --dump-stages`' |
| `--queries <n>` | the first n points are the queries (DoubletFinder's real cells, before its artificial doublets) |
| `--neighbours <L>` | the positions kept per query |
| `--dims <d>` | the columns used (default: all) |
| `--output count\|digest\|positions` | what to write (below) |
| `--out <file.npy>` | the output file |
| `--threads N` | threads; no result depends on it |

## Output

One `.npy` file, `--out`, and no `summary.json` (the run's sizes and timings go to standard error, as JSON):

| `--output` | the file |
|---|---|
| `count` | int32, one per query: the points with index ≥ n among positions 2..L (pANN's numerator) |
| `digest` | doubles, queries × 2: the S4 digest per query, as the instrumented R runs dump it |
| `positions` | int32, L × queries: the 1-based positions |

```python
import numpy as np
count = np.load("knn_count.npy")
print(count.shape, count.dtype)
```
