# Reproducing the GCC 15 musl ComboGroups Warnings

## Purpose

Reproduce the two `-Wfree-nonheap-object` warnings reported by CRAN's musl check for RcppAlgos 2.10.4 and verify that the existing 2.10.5 hot-fix eliminates them.

This is separate from the `PAGE_SIZE` macro collision in `Phi.cpp`.

Retained logs: [2.10.4 baseline](musl-gcc15-2.10.4-baseline.Rout) and [2.10.5 hot-fix verification](musl-gcc15-2.10.5-hotfix.Rout). See the [evidence index](README.md) for provenance and naming conventions.

## Environment

- Alpine Linux 3.23 (musl), linux/amd64, via Docker
- GCC 15.2.0
- C++20 (`-std=gnu++20`)
- Optimization: `-O2 -mtune=native`
- No explicit LTO or `_GLIBCXX_ASSERTIONS` flags in the targeted compilation command
- Baseline: RcppAlgos 2.10.4 (`main` at the time of testing)
- Patched: RcppAlgos 2.10.5 (`hot-fix-empty-inputs`)

The hot-fix verification transcript records Alpine 3.23.8, GCC 15.2.0, R 4.5.2 on `x86_64-pc-linux-musl`, cpp11 0.5.5, and gmp 0.7.5.1.

CRAN used GCC 15.2.0 and C++20 with the same explicit optimization flags. The local R installation and dependency paths differ from CRAN's.

## 1. Launch the Docker container

From the host, assuming the repository is at `~/RcppAlgos`:

```bash
docker run --platform linux/amd64 \
  -m=10g \
  --name=r-musl-gcc15 \
  -v ~/RcppAlgos:/RSource/RcppAlgos \
  --rm -ti \
  alpine:3.23 \
  /bin/sh
```

The repository is live-mounted. Switch branches on the host, ensure the working tree is clean, and do not build another configuration concurrently in the same source directory.

## 2. Install dependencies

Inside the container:

```sh
apk update
apk add R R-dev build-base gfortran gmp-dev bash
```

```sh
R -e 'install.packages(c("cpp11", "gmp"), repos="https://cloud.r-project.org")'
```

Record the environment:

```sh
cat /etc/os-release
g++ --version
R --version
Rscript --vanilla -e 'packageVersion("cpp11"); packageVersion("gmp")'
```

The image tag is recorded in this guide; it need not be repeated in each log. Exact source commits and the image digest were not captured in the retained records. For future runs, those details would improve reproducibility because image tags and repository package versions may change. Git commands below run on the host against the mounted repository; Git need not be installed inside the container.

## 3. Reproduce the baseline warnings

On the host, select the original 2.10.4 source (`main` at the time of the experiment). If `main` has since advanced, use the 2.10.4 release source or an independently verified baseline revision instead.

```bash
cd ~/RcppAlgos
git switch main
git rev-parse HEAD
```

Inside the container:

```sh
cd /RSource/RcppAlgos/src
```

Compile only the affected translation unit, bypassing R's `Makeconf`:

```sh
g++ -std=gnu++20 \
  -I"/usr/include/R" \
  -DNDEBUG \
  -I../inst/include/ \
  -I"/usr/lib/R/library/cpp11/include" \
  -I/usr/local/include \
  -fpic \
  -O2 \
  -mtune=native \
  -Wno-ignored-attributes \
  -c ComboGroupsTemplate.cpp \
  -o /tmp/ComboGroupsTemplate.o \
  > /RSource/RcppAlgos/musl-gcc15-2.10.4-baseline.Rout 2>&1
compile_status=$?
printf 'Compiler exit status: %s\n' "$compile_status" >> /RSource/RcppAlgos/musl-gcc15-2.10.4-baseline.Rout
cat /RSource/RcppAlgos/musl-gcc15-2.10.4-baseline.Rout
```

This writes a new log to the mounted repository root and captures the compiler exit status immediately; the warnings themselves are not fatal. The retained baseline transcript linked above records the two warnings but does not include an exit status.

### Observed baseline result

Two warnings matching the original CRAN report:

```text
/usr/include/c++/15.2.0/bits/new_allocator.h:172:66: warning:
'void operator delete(void*, std::size_t)' called on pointer '<unknown>'
with nonzero offset [1, 9223372036854775804] [-Wfree-nonheap-object]
```

Both diagnostics identify these locations in `GroupPrep()`:

- `ComboGroupsTemplate.cpp:80:67`: allocation through the vector range constructor.
- `ComboGroupsTemplate.cpp:90:5`: destruction of the temporary vector.
- `new_allocator.h:151:73`: note identifying the original allocation.

The affected code is:

```cpp
std::vector<int> grpUni(vGrpSize.cbegin(), vGrpSize.cend());
std::sort(grpUni.begin(), grpUni.end());
grpUni.erase(
    std::unique(grpUni.begin(), grpUni.end()), grpUni.end()
);

IsUni   = grpUni.size() == vGrpSize.size() && grpUni.size() > 1;
IsGen   = grpUni.size() != vGrpSize.size() && grpUni.size() > 1;
IsSame  = !IsUni && !IsGen;
grpSize = IsSame ? vGrpSize.front() : 0;
```

## 4. Validate the existing hot-fix

On the host, switch to the patched branch without changing the Docker environment:

```bash
cd ~/RcppAlgos
git switch hot-fix-empty-inputs
git rev-parse HEAD
git diff origin/main...HEAD -- src/ComboGroupsTemplate.cpp
```

At the time of testing, the only change in this translation unit was the following guard immediately before the construction of `grpUni`:

```diff
+        if (vGrpSize.empty()) {
+            cpp11::stop("grpSizes must not be empty");
+        }
+
         std::vector<int> grpUni(vGrpSize.cbegin(), vGrpSize.cend());
```

Inside the same container, rerun the identical command:

```sh
cd /RSource/RcppAlgos/src

g++ -std=gnu++20 \
  -I"/usr/include/R" \
  -DNDEBUG \
  -I../inst/include/ \
  -I"/usr/lib/R/library/cpp11/include" \
  -I/usr/local/include \
  -fpic \
  -O2 \
  -mtune=native \
  -Wno-ignored-attributes \
  -c ComboGroupsTemplate.cpp \
  -o /tmp/ComboGroupsTemplate.o \
  > /RSource/RcppAlgos/musl-gcc15-2.10.5-hotfix.Rout 2>&1
compile_status=$?
printf 'Compiler exit status: %s\n' "$compile_status" >> /RSource/RcppAlgos/musl-gcc15-2.10.5-hotfix.Rout
cat /RSource/RcppAlgos/musl-gcc15-2.10.5-hotfix.Rout
```

The capture commands write a new log to the mounted repository root. Retain the environment output above alongside it. The saved logs linked in this guide remain in `check-reproductions/`; these commands do not overwrite them.

### Observed hot-fix result

The retained hot-fix verification transcript contains no compiler warnings or errors and records `Compiler exit status: 0`, captured immediately after compilation. It also includes the environment output listed above. This confirms successful compilation of the affected translation unit under the recorded settings.

## 5. Results

| Configuration | Baseline 2.10.4 | Hot-fix 2.10.5 |
|---|---|---|
| GCC | 15.2.0 | 15.2.0 |
| C++ standard | C++20 | C++20 |
| Optimization | `-O2 -mtune=native` | `-O2 -mtune=native` |
| Targeted compilation flags | Identical | Identical |
| `-Wfree-nonheap-object` warnings | 2 | 0 |
| Compiler exit status | Not recorded | 0 |

The empty-vector guard eliminates both reproduced warnings without suppressing `-Wfree-nonheap-object` or refactoring the group classification algorithm. The command's existing `-Wno-ignored-attributes` flag affects a different diagnostic. The guard also prevents an empty `vGrpSize` from reaching `front()` in the shown code path.

The experiment does not establish whether the original allocator warnings were genuine invalid deallocations or optimizer false positives. It establishes that the warnings disappear with the existing patched source under the same targeted compilation conditions.

## Notes and limitations

- An earlier Alpine 3.22 / GCC 14.2 / C++17 build did not reproduce these warnings.
- A subsequent Alpine 3.23 / GCC 15.2 build using `R CMD INSTALL --preclean .` also did not reproduce them. Alpine's default R flags included C++17, `-flto`, and additional hardening options.
- The targeted command above reproduced both warnings without changing R's configuration. Multiple flags differ from the default build; the specific triggering flag was not isolated.
- No full GCC 15.2/C++20 hot-fix package build or runtime test is established by this single-file experiment. Those are separate validation activities.
- A successful single-file compile demonstrates resolution of these specific compiler warnings, not all possible runtime defects.
- The [previous musl reproduction guide](musl-reproduction.md) covers the separate `PAGE_SIZE` compilation error and the LTO/Fortify workaround for full package installation.

The capture commands are reusable equivalents of the recorded interactive workflow. Move new logs out of the repository root before building a release tarball. The retained logs beside this guide are under `.github/`, which `.Rbuildignore` excludes from package distributions.
