# Check reproductions

This directory retains local reproductions of reported CRAN problems in
RcppAlgos 2.10.4 and validation of the 2.10.5 hot-fix. Each guide describes the
environment, commands, observed results, and limits of the comparison.

| Guide | Problem reproduced | 2.10.4 baseline | 2.10.5 hot-fix |
| --- | --- | --- | --- |
| [Clang 23 UBSan](clang-ubsan-reproduction.md) | Misaligned stores while copying empty prime-sieve results | [Log](clang23-ubsan-2.10.4-baseline.Rout) | [Log](clang23-ubsan-2.10.5-hotfix.Rout) |
| [musl compilation](musl-reproduction.md) | `PAGE_SIZE` macro collision in `Phi.cpp` | [Log](musl-2.10.4-baseline.Rout) | [Log](musl-2.10.5-hotfix.Rout) |
| [Valgrind](valgrind-reproduction.md) | Uninitialized value originating in `PartitionsCount` | [Log](valgrind-2.10.4-baseline.Rout) | [Log](valgrind-2.10.5-hotfix.Rout) |

## Names and provenance

Logs use `<environment>-<package-version>-<role>.Rout`, where the role is
`baseline` or `hotfix`. The guides and their paired logs stay together here;
the [development index](../README.md) and [testing notes](../testing.md) provide
the broader context.

All six logs were produced locally. The Valgrind baseline's reference to the
"original CRAN release" identifies the 2.10.4 source tarball, not a run on CRAN's
infrastructure. The guides describe how the local configurations differ from
the reported CRAN environments and, for Valgrind, from each other.

The version labels follow the supplied reproduction records and original
filenames. The musl installation logs print the package versions, and the
Valgrind baseline header identifies 2.10.4; the Clang logs and Valgrind hot-fix
log do not print a package version. Exact source commits and container image
digests were not captured in these artifacts.

The saved log contents are unchanged. Historical comments and commands inside
them may therefore use earlier filenames. Guide commands use the current
naming convention and are reusable reconstructions of the workflow, not
verbatim transcripts of every historical run.

For future runs, retain the source commit, image digest, R/compiler/dependency
versions, exact command, and exit status alongside the output. Keep new output
separate from these retained logs. Generated HTML copies of the Markdown guides
are not part of this evidence set.
