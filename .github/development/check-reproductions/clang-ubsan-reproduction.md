# RcppAlgos: Clang 23 UBSan validation

## Objective

Reproduce the alignment diagnostics affecting RcppAlgos 2.10.4 and verify that 2.10.5 (`hot-fix-empty-inputs`) eliminates them under the same sanitizer configuration.

Retained logs: [2.10.4 baseline](clang23-ubsan-2.10.4-baseline.Rout) and [2.10.5 hot-fix](clang23-ubsan-2.10.5-hotfix.Rout). See the [evidence index](README.md) for provenance and naming conventions.

## Launch the container (host terminal)

```bash
docker run --platform linux/amd64 \
  -m=10g \
  --cap-add SYS_PTRACE \
  --name=r-hub-clang-ubsan \
  -v ~/RcppAlgos:/RSource/RcppAlgos \
  --rm -ti \
  ghcr.io/r-hub/containers/clang-ubsan:latest \
  /bin/bash
```

The mounted repository is live. Select the desired branch on the host before each build. Do not concurrently build another configuration against this source directory.

## Install dependencies (inside the container)

```bash
cd /RSource/RcppAlgos

apt-get update
apt-get install -y libgmp3-dev libuv1-dev

R -e 'install.packages(c(
    "cpp11",
    "gmp",
    "testthat",
    "microbenchmark",
    "RcppBigIntAlgos",
    "numbers",
    "partitions",
    "pkgload"
))'
```

## Configure UBSan

```bash
export UBSAN_OPTIONS=halt_on_error=0:print_stacktrace=1
```

Recovery mode allows the test suite to continue after a recoverable UBSan diagnostic, so both alignment errors can be observed in one run. Stack traces identify the originating package source locations. Keep these settings unchanged for both builds.

## Baseline: 2.10.4

With the host repository on `main` (2.10.4), build the unpatched package:

```bash
R CMD INSTALL --preclean .
R --vanilla
```

From the R console, run the focused regression tests:

```r
testthat::test_local(filter = "PrimeSieve")
```

The individual reproducing calls are:

```r
RcppAlgos::primeSieve(14, 16, nThreads = 1L)
RcppAlgos::primeSieve(2147483648, 2147483649, nThreads = 1L)
```

To capture a full test-suite log, exit the R console and run from the shell:

```bash
R --vanilla -e 'testthat::test_local(reporter = "progress")' > clang23-ubsan-2.10.4-baseline.Rout 2>&1
```

### Expected diagnostics

Both originate in libc++'s `__constexpr_memmove`, at `constexpr_c_functions.h:227:25`.

| Path | Package source | Operation | Address | Required alignment |
|---|---|---|---|---|
| Integer | `PrimeSieve.cpp:142` | `std::move` | `0x1` | 4 bytes |
| Double | `PrimeSieve.cpp:113` | `std::copy` | `0x1` | 8 bytes |

The baseline log contains two misaligned-store diagnostics and reports 5,669 passing expectations, zero failures, zero warnings and one skip. Passing testthat expectations alone do not establish sanitizer cleanliness.

## Hot-fix: 2.10.5

Exit any active R session, switch the host repository to `hot-fix-empty-inputs`, and rebuild inside the same container:

```bash
R CMD INSTALL --preclean .
R --vanilla -e 'testthat::test_local(filter = "PrimeSieve")' > clang23-ubsan-2.10.5-hotfix-primesieve.Rout 2>&1
```

Run the full suite:

```bash
R --vanilla -e 'testthat::test_local(reporter = "progress")' > clang23-ubsan-2.10.5-hotfix.Rout 2>&1
```

Check both baseline and hot-fix logs for sanitizer diagnostics:

```bash
grep -nE 'runtime error:|UndefinedBehaviorSanitizer|AddressSanitizer' \
  clang23-ubsan-2.10.4-baseline.Rout clang23-ubsan-2.10.5-hotfix*.Rout
```

Expected result: the two original diagnostics appear in the baseline log but not the hot-fix logs. Inspect test summaries and command exit statuses as well. A grep with no matches returns status 1.

## Results and limitations

- The local baseline reproduction used Linux x86-64, Clang/libc++ 23 and R-devel (2026-11-25 r90991).
- Both alignment diagnostics were reproduced at the same source locations as CRAN's M1-SAN report, including the libc++ line and column numbers.
- The original CRAN clang-UBSAN output is no longer available; the retained baseline log is an independent local reproduction, not the original CRAN report.
- The retained hot-fix log reports 6,290 passing expectations, zero failures, zero warnings and one skip, with a duration of 603.1 seconds. It contains no `runtime error:`, `UndefinedBehaviorSanitizer` or `AddressSanitizer` diagnostics. This is an inspection of the saved output, not a new execution of the suite.
- The focused `PrimeSieve` log named in the commands above is not part of the retained evidence; the saved hot-fix log covers the full suite.
- This is a defect reproduction, not an exact replica of either CRAN environment. R-hub's hosted M1-SAN check did not reproduce the baseline diagnostics.
- The `latest` image tag and unpinned R dependencies can change. For future reproducibility, record the image digest, R and compiler versions, package versions and source commits.

The log capture commands above are reusable equivalents; they are not a verbatim transcript of every historical run. They write new logs to the mounted repository root; move those outputs outside the package source tree before building a release tarball. The retained logs linked above are stored beside this guide under `.github/`, which `.Rbuildignore` excludes from package distributions.
