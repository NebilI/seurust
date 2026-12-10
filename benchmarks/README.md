# Benchmark History

Archived per-release kernel timing and numeric-error snapshots comparing `seurust` (Rust) against upstream `Seurat` (C++).

The repository [`README.md`](../README.md) always shows the latest benchmark snapshot; previous releases are kept here so performance regressions and Seurat target upgrades remain easy to track across releases.

| seurust release | Seurat target | Commit | Summary | Report |
| --- | --- | --- | --- | --- |
| `0.3.0` + `#45` | `5.6.0` | `f1443e1` | 36/38 kernels faster than Seurat C++ | [`v0.3.0-f1443e1.md`](v0.3.0-f1443e1.md) |

## Recording a new release

With `Seurat`, `seurust`, and `microbenchmark` installed:

```sh
bash scripts/record-benchmarks.sh <version>
```

Then add a row to the table above and update the `## Performance vs Seurat (C++)` section in [`README.md`](../README.md).
