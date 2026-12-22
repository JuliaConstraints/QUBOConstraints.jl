# Performance

For a uniform domain `0:(d-1)`, pass its size `d` directly to `binarize`.
The encoder writes into a single owned result. Decoding reads each block
directly. No manual workspace setup is needed and later calls do not
overwrite earlier outputs.

For `n` variables with `d` choices, one-hot encoding uses `n*d` bits and a
zero-based domain wall uses `n*(d-1)`. Returned bits use integer storage.
A dense quadratic matrix grows with the square of the number of encoded
bits. Build it once when scoring multiple assignments with the same penalty.
The three-argument `dot` in the tutorial avoids creating a matrix-vector
product for each score.

## Reproduce the performance checks

Run these commands from the package root.

```sh
julia --project=perf -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
julia --project=perf --threads=1 perf/run.jl
```

PerfChecker measures encoding and decoding separately on 64 values in
`0:15`. An independent block generator provides the expected bits and the
decoder input. The fixtures and result checks run outside each operation.
Owned results include their output vector in allocation counts. The reuse
scenarios instead prepare destinations before the timed operation.

## Reusing destinations

The ordinary functions return independent vectors. For repeated conversion
of a uniform domain, pass your own destination to the mutating forms. The
encoding accepts an Int vector, a Bool vector or a BitVector. Decoding
writes Int values, including `typemax(Int)` for invalid blocks.

```@example reuse
using QUBOConstraints
x = [0, 1, 2]
bits = falses(3 * length(x))
values = similar(x)
for input in (x, reverse(x))
    binarize!(bits, input, 3)
    debinarize!(values, bits, 3)
    @assert values == input
end
values
```

Allocate separate destinations for concurrent calls and keep input and output
disjoint. Each call overwrites the destination. For a domain wall of size
one, the bit vector is empty and the length of the decoding destination
specifies the number of variables.

For `energy`, pass the bit vector directly. Integer and Boolean inputs are
read without a conversion buffer. Exact integer scores own their result.
The exhaustive verifier uses private accumulators during enumeration and
retains a separate copy of the minimum violation.
