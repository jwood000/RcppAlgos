# RcppAlgos: Valgrind validation

## Objective

Reproduce the uninitialized-value diagnostic in RcppAlgos 2.10.4 and validate the 2.10.5 hot-fix using Valgrind-instrumented R (`RDvalgrind`) from `wch1/r-debug`.

Retained logs: [2.10.4 baseline](valgrind-2.10.4-baseline.Rout) and [2.10.5 hot-fix](valgrind-2.10.5-hotfix.Rout). See the [evidence index](README.md) for provenance and naming conventions.

## Launch the container (host terminal)

Place the original `RcppAlgos_2.10.4.tar.gz` in `~/RcppAlgos/valgrind-2104` (or adjust the mount and paths below). Keep the live source on the hot-fix branch for the later source-based run.

```bash
docker run --platform linux/amd64 \
  -m=10g \
  --cap-add SYS_PTRACE \
  --name=r-devel-valgrind \
  -v ~/RcppAlgos:/RSource/RcppAlgos \
  -v ~/RcppAlgos/valgrind-2104:/tmp/valgrind-2104 \
  --rm -ti \
  wch1/r-debug \
  /bin/bash
```

This combines the original baseline tarball mount and live-source mount for convenience. Do not build other configurations concurrently in the same live source tree.

## Install dependencies (inside the container)

```bash
apt-get update
apt-get install -y libgmp3-dev

R -e 'install.packages(c(
    "gmp",
    "testthat",
    "microbenchmark",
    "RcppBigIntAlgos",
    "numbers",
    "partitions",
    "pkgload"
), lib="/usr/local/lib/R/site-library", repos="https://cloud.r-project.org")'

R -e 'install.packages("https://cran.r-project.org/src/contrib/Archive/cpp11/cpp11_0.5.3.tar.gz", lib="/usr/local/lib/R/site-library", repos=NULL, type="source")'

export R_LIBS=/usr/local/lib/R/site-library
```

The image used for the original validation contained an older R-devel (2025-08-08, r88534). cpp11 0.5.4 required `R_getRegisteredNamespace`, which was unavailable in that build. Pinning cpp11 to 0.5.3 avoids this incompatibility. Install the dependencies with regular `R` and share that library with `RDvalgrind`.

## Baseline: 2.10.4

Install the original release tarball, including its tests:

```bash
RDvalgrind CMD INSTALL --preclean --install-tests \
  --library=/usr/local/RDvalgrind/lib/R/site-library \
  /tmp/valgrind-2104/RcppAlgos_2.10.4.tar.gz
```

Run the installed package's full test suite:

```bash
RDvalgrind -d "valgrind --track-origins=yes" --vanilla \
  -e 'testthat::test_package("RcppAlgos", reporter = "summary")' \
  > /tmp/valgrind-2104/valgrind-2.10.4-baseline.Rout 2>&1
```

Observed result: 5,669 passing expectations, one intentional skip, and four Valgrind errors from one context. Origin tracking identified an uninitialized stack allocation in `PartitionsCount` (`CombinatoricsCount.cpp:53`), with the diagnostic path involving `ConstraintSetup` and `SetConstraintType`. No definite, indirect or possible memory loss was reported. The run took approximately 15 hours (observed, not timed in the original log).

## Hot-fix: 2.10.5

With the live repository on `hot-fix-empty-inputs`:

```bash
cd /RSource/RcppAlgos

RDvalgrind -d valgrind --vanilla \
  -e 'testthat::test_local(reporter = "progress")' \
  > /tmp/valgrind-2104/valgrind-2.10.5-hotfix.Rout 2>&1
```

`test_local()` loads the source package via pkgload. Remove stale native objects first if the source directory has been built with another compiler or configuration, or use an isolated clean worktree.

Observed result: 6,290 passing expectations, zero failures or warnings, one intentional skip, and zero Valgrind errors. No definite, indirect or possible memory loss was reported. Elapsed test time was 5h 49m 19s.

## Optional: matched validation settings

The historical baseline used `--track-origins=yes` and installed-package tests, whereas the hot-fix used ordinary Valgrind and source-based tests. For a strictly matched comparison, build both release tarballs using `--install-tests`, and execute the baseline command with the same Valgrind options for each version. Origin tracking adds significant runtime overhead.

For future runs, capture wall-clock timing as well:

```bash
{
  date
  time RDvalgrind -d "valgrind --track-origins=yes" --vanilla \
    -e 'testthat::test_package("RcppAlgos", reporter = "summary")'
  date
} > /tmp/valgrind-2104/valgrind-timed.Rout 2>&1
```

## Inspect the logs

```bash
grep -E 'ERROR SUMMARY|definitely lost|indirectly lost|possibly lost|FAIL|WARN|SKIP|PASS' \
  /tmp/valgrind-2104/valgrind-*.Rout
```

The Docker tag is mutable; record the image digest and R version for future reproducibility. The commands above reconstruct the historical workflow, with dependency installation and mount paths consolidated for convenience. They write new logs to the host's `valgrind-2104` directory through the container mount; move those outputs outside the release source tree before building a release tarball. The retained logs linked above are stored beside this guide under `.github/`, which `.Rbuildignore` excludes from package distributions.
