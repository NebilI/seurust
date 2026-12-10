---
name: seurat-sync-release
description: >
  Sync seurust with the latest upstream satijalab/seurat release: check if a newer
  Seurat version adds, removes, or changes C++/R native functions; deprecate removed
  exports; port and optimize new kernels in Rust; validate parity; archive benchmark
  markdown reports under benchmarks/; update README.md; and prepare a release.
---

# Seurat Sync & Release Workflow

Keep `seurust` up to date with upstream `satijalab/seurat` native kernels,
maximize kernel speed, archive per-release benchmark reports, and cut a release
**only when upstream Seurat introduces new or changed native functionality**
(or when explicitly asked to release an optimization pass).

## Phase 0 — Sync `main` and Gate on Upstream Changes

1. Start from the latest `main`:
   ```sh
   git fetch origin && git checkout main && git pull --ff-only origin main
   ```
   Create a working branch (e.g., `sync/seurat-<version>`).

2. Check upstream `satijalab/seurat` against our tracked target version in
   `seurust/DESCRIPTION`:
   ```sh
   bash scripts/check-seurat-upstream.sh
   ```
   - Inspect the output: `STATUS=UP_TO_DATE`, `STATUS=NO_NATIVE_CHANGES`,
     `STATUS=NO_PORTABLE_NATIVE_CHANGES`, or `STATUS=UPDATE_NEEDED`.
   - **Gate**: If `STATUS` is `UP_TO_DATE`, `NO_NATIVE_CHANGES`, or
     `NO_PORTABLE_NATIVE_CHANGES` (e.g. upstream only changed C++ ABI bridges
     like `AnnoySearchCpp`, `cppls_cpp`, or `kernelpls_cpp` listed in
     `UNPORTED_EXPORTS`), **stop here** and report that no sync or release is
     needed.

## Phase 1 — Audit Upstream Deprecations & Removals

1. Review the upstream diff between `v<current_target>` and `v<latest>`:
   - `R/RcppExports.R` (added, removed, or signature-changed `.Call` wrappers)
   - `src/` (added, removed, or modified `.cpp`/`.h` files)
   - Upstream `NEWS.md` and `DESCRIPTION` for deprecation notices and version
     requirements.
2. For any C++ function **removed or deprecated** upstream:
   - Check if `seurust` still exports it in `seurust/NAMESPACE` and
     `seurust/R/native.R`.
   - Deprecate it in `seurust/R/native.R` with `.Deprecated(...)` (or remove it
     if it was already deprecated in a previous release and this is a breaking
     bump).
   - Update `seurust/NAMESPACE`, `seurust/man/*.Rd`, and `seurust/tests/`.
   - Note the deprecation clearly in `seurust/NEWS.md` and `README.md`.

## Phase 2 — Port New & Updated Native Functions to Rust

For each added or signature-changed C++ function in upstream Seurat:

1. Fetch and read the upstream C++ implementation (`gh api repos/satijalab/seurat/contents/src/<file>?ref=<tag>`), its `R/RcppExports.R` wrapper, and any R callers in `satijalab/seurat`.
2. Decide if the kernel is portable (e.g., on-disk C++-only external library wrappers like `AnnoySearchCpp` may be intentionally excluded — document any exclusions in `README.md` and `seurust/NEWS.md`).
3. Implement the kernel in Rust under `seurust/src/rust/src/` and register it in `seurust/src/rust/src/lib.rs`.
4. Add or update the R wrapper in `seurust/R/native.R`, exports in `seurust/NAMESPACE`, and docs in `seurust/man/<fn>.Rd`.
5. Update `seurust/DESCRIPTION` to reference the new Seurat target version (`Seurat (>= X.Y.Z)`).
6. Add `testthat` parity tests in `seurust/tests/testthat/` comparing `seurust::<fn>` against `Seurat:::<fn>` with explicit numeric tolerances, plus Rust unit tests where helpful.

## Phase 3 — Optimize New & Modified Kernels

Before benchmarking for release, make sure every new or modified kernel beats
(or matches at sub-millisecond scale) Seurat's C++ implementation while
preserving numeric parity:

- Prefer direct writes into uninitialized R vectors/matrices (`extendr` / R C API) over allocating intermediate `Vec`s and copying.
- Use `rayon` for large workloads with a serial fast path for small inputs (avoid thread-pool overhead below ~64k ops).
- Keep inner loops cache-friendly and branch-free (4-way unrolling, hoisted reciprocals/invariants, zero-copy slices, `u32` indices where safe).
- Iterate with `scripts/bench-all-kernels.R` (adding benchmark cases for all newly ported kernels and removing/skipping removed ones).

## Phase 4 — Validate Everything

1. If `seurust/src/rust/Cargo.lock` changed, refresh the offline vendor archive:
   ```sh
   bash seurust/tools/vendor.sh
   ```
2. Run Rust tests and R package checks (locally or via Docker `rust-dev`):
   ```sh
   cargo test --manifest-path seurust/src/rust/Cargo.toml
   R CMD build seurust
   R CMD check seurust_*.tar.gz --as-cran --no-manual
   R CMD INSTALL seurust_*.tar.gz
   Rscript -e 'testthat::test_dir("seurust/tests/testthat")'
   ```
   Ensure zero warnings/errors and full parity against the installed target
   version of Seurat.

## Phase 5 — Benchmark, Archive History, and Update `README.md`

1. Run the benchmark recorder against the installed target Seurat version:
   ```sh
   bash scripts/record-benchmarks.sh <new-seurust-version>
   ```
   This runs both timing (`scripts/bench-all-kernels.R`) and numeric error
   (`SEURUST_BENCH_MODE=error`) modes, captures machine and package metadata,
   and writes `benchmarks/v<new-seurust-version>.md`.
2. Add a row for `v<new-seurust-version>.md` to `benchmarks/README.md`.
3. Update `README.md`:
   - Replace the `## Performance vs Seurat (C++)` timing, numeric error, and
     machine tables with the new release's results, linking to
     `benchmarks/v<new-seurust-version>.md` and `benchmarks/README.md`.
   - Update `## What's ported` and the Seurat version references.

## Phase 6 — Prepare & Ship Release

1. Choose the next semver version per `RELEASING.md`:
   - **Minor** (`0.X.0`) for new kernels / Seurat syncs / performance releases.
   - **Major** (`X.0.0`) for breaking R/Rust API removals.
   - **Patch** (`0.X.Y`) for bug fixes only.
2. Draft the top `# seurust <version>` section in `seurust/NEWS.md` covering
   the Seurat target bump, new kernels, deprecations, optimizations, and tests.
3. Bump versions and verify release notes extraction:
   ```sh
   bash scripts/prepare-release.sh <version>
   ```
4. Commit all changes on the feature branch, push, and open a PR to `main`.
5. Once `seurust Checks` CI passes and the PR is merged to `main`,
   `.github/workflows/release-seurust.yaml` automatically:
   - Creates GitHub Release `v<version>` using `seurust/NEWS.md`
   - Publishes the crate to crates.io
   - Builds the R source tarball and updates `NebilI/NebilI.r-universe.dev`
