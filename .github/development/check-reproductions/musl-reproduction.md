# RcppAlgos: musl compilation validation

## Objective

Reproduce the CRAN musl compilation failure in RcppAlgos 2.10.4 and verify that 2.10.5 (`hot-fix-empty-inputs`) installs successfully in the same environment.

Retained logs: [2.10.4 baseline](musl-2.10.4-baseline.Rout) and [2.10.5 hot-fix](musl-2.10.5-hotfix.Rout). See the [evidence index](README.md) for provenance and naming conventions.

## Launch the container (host terminal)

```bash
docker run --platform linux/amd64 \
  -m=10g \
  --name=r-musl \
  -v ~/RcppAlgos:/RSource/RcppAlgos \
  --rm -ti \
  alpine:3.22 \
  /bin/sh
```

The mounted repository is live. Select the desired branch on the host before each build; do not build another configuration against the same source directory concurrently.

## Install dependencies (inside the container)

```bash
apk update
apk add R R-dev build-base gfortran gmp-dev bash

cd /RSource/RcppAlgos

R -e 'install.packages(c("cpp11", "gmp"), repos="https://cloud.r-project.org")'
```

## Disable LTO

Alpine's R configuration enables `-flto`. The initial hot-fix build compiled all translation units but failed during LTO with an unrelated `vsnprintf` / `always_inline` diagnostic in `/usr/include/fortify/stdio.h`.

```bash
grep -n -- '-flto' "$(R RHOME)/etc/Makeconf"
cp "$(R RHOME)/etc/Makeconf" "$(R RHOME)/etc/Makeconf.bak"
sed -i 's/-flto/-fno-lto/g' "$(R RHOME)/etc/Makeconf"
```

Keep this configuration unchanged for both builds. This modifies only the container's R installation.

## Baseline: 2.10.4

With the host repository on `main` (2.10.4):

```bash
R CMD INSTALL --preclean . > musl-2.10.4-baseline.Rout 2>&1
```

Expected failure (also observed on CRAN):

```text
Phi.cpp:107:27: error: expected unqualified-id before numeric constant
  107 |     constexpr std::size_t PAGE_SIZE = 1u << PAGE_BITS;
      |                           ^~~~~~~~~
```

## Hot-fix: 2.10.5

Switch the host repository to `hot-fix-empty-inputs`, then run in the same container:

```bash
R CMD INSTALL --preclean . > musl-2.10.5-hotfix.Rout 2>&1
```

Expected result: `* DONE (RcppAlgos)`.

## Results and limitations

- Baseline: the `PAGE_SIZE` compilation failure was reproduced.
- Hot-fix: compilation, linking and installation succeeded with LTO disabled.
- The hot-fix log includes a warning when copying `/usr/share/doc/R/html/R.css` (`No such file or directory`). Installation still finished with `* DONE (RcppAlgos)`.
- Local environment: Alpine 3.22, x86-64, musl, GCC 14.2.0, GNU C++17, `-O2`.
- CRAN used GCC 15.2.0 and GNU C++20; this is a reproduction of the defect, not an exact replica of the CRAN environment.
- CRAN also emitted separate `-Wfree-nonheap-object` warnings in `ComboGroupsTemplate.cpp`. The [GCC 15/C++20 reproduction](musl-gcc15-combogroups-reproduction.md) subsequently reproduced both warnings in 2.10.4 and confirmed diagnostic-free compilation with exit status zero for the 2.10.5 hot-fix under the same targeted compiler flags. That single-file check is separate from the full GCC 14.2 package installation recorded here.
- Runtime tests are not required for the specific `PAGE_SIZE` compilation defect.

The commands write new logs to the mounted repository root; move those outputs outside the package source tree before building a release tarball. The retained logs linked above are stored beside this guide under `.github/`, which `.Rbuildignore` excludes from package distributions.
