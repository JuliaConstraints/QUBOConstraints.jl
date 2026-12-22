# QUBOConstraints

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://JuliaConstraints.github.io/QUBOConstraints.jl/stable)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://JuliaConstraints.github.io/QUBOConstraints.jl/dev)
[![Build Status](https://github.com/JuliaConstraints/QUBOConstraints.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaConstraints/QUBOConstraints.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![codecov](https://codecov.io/gh/JuliaConstraints/QUBOConstraints.jl/branch/main/graph/badge.svg?token=zTso333WD7)](https://codecov.io/gh/JuliaConstraints/QUBOConstraints.jl)
[![Code Style: Blue](https://img.shields.io/badge/code%20style-blue-4495d1.svg)](https://github.com/invenia/BlueStyle)
[![ColPrac: Contributor's Guide on Collaborative Practices for Community Packages](https://img.shields.io/badge/ColPrac-Contributor's%20Guide-blueviolet)](https://github.com/SciML/ColPrac)
[![PkgEval](https://JuliaCI.github.io/NanosoldierReports/pkgeval_badges/Q/QUBOConstraints.svg)](https://JuliaCI.github.io/NanosoldierReports/pkgeval_badges/report.html)

Encode finite-domain assignments and build quadratic binary penalties. For
three variables in `0:2`, the following example scores a sum constraint.

```julia
using QUBOConstraints, LinearAlgebra
bits = binarize([0, 1, 2], 3)
Q = QUBO_linear_sum(3, 3)
@assert dot(bits, Q, bits) + 3^2 == 0
@assert debinarize(bits, 3) == [0, 1, 2]
```

For arbitrary bit strings and integer targets, use `exact_linear_sum_qubo(n, target)`
with offset `n + big(target)^2`. It includes one-hot validity. For explicit
domains, `one_hot_constraint(:linear_sum, domains; rhs=target)` stores its
offset internally and `energy` includes it automatically.

See the [encoding guide](docs/src/index.md) and [performance checks](docs/src/performance.md).
Build the local reference from the repository root with
`julia --project=docs -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate(); include("docs/make.jl")'`.

## Citing

See [`CITATION.bib`](CITATION.bib) for the relevant reference(s).
