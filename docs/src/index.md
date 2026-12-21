# QUBOConstraints.jl

QUBOConstraints encodes finite-domain assignments as bits and constructs
quadratic unconstrained binary optimization (QUBO) penalties.

## Encode and decode a vector

Install with `import Pkg; Pkg.add("QUBOConstraints")` in your project.
For four possible values per variable, use an explicit domain size of four.
One-hot encoding selects a single position within each four-bit block.

```@example tutorial
using QUBOConstraints
x = [0, 2, 3]
bits = binarize(x, 4)
@assert bits == [1,0,0,0, 0,0,1,0, 0,0,0,1]
@assert debinarize(bits, 4) == x
bits
```

With a zero-based uniform domain, domain-wall encoding stores the value
as a count of leading ones. The first position is implicit, so each block
uses one fewer bit.

```@example tutorial
wall = binarize(x, 4; binarization=:domain_wall)
@assert wall == [0,0,0, 1,1,0, 1,1,1]
@assert debinarize(wall, 4; binarization=:domain_wall) == x
wall
```

Use `is_valid` on individual blocks before decoding untrusted input.
A one-value zero-based domain uses zero domain-wall bits. In this case
supply the complete list of domains when decoding to retain the variable count.

## Score a linear sum

For three variables in `0:2` and target three, the quadratic term of the
penalty is represented by `QUBO_linear_sum(3, 3)`. Add the constant target
squared to recover the squared residual on valid one-hot assignments.

```@example tutorial
using LinearAlgebra: dot
target = 3
Q = QUBO_linear_sum(3, target)
for x in ([0, 1, 2], [1, 1, 2], [2, 2, 2])
    bits = binarize(x, 3)
    energy = dot(bits, Q, bits) + target^2
    @assert energy == (sum(x) - target)^2
end
size(Q)
```

This example scores valid assignments. If you optimize over arbitrary bit
vectors, include separate penalties to enforce valid encoding. For constructors
that return an explicit `offset`, include that offset once when evaluating the
energy. See the [API reference](api.md) for pair relations and table constraints.

## Migrate a dense sum to exact arithmetic

Both dense constructors take a variable count `n` and a target `σ`. Each
variable has values `0:n-1`. Its block of `n` bits lists values in ascending
order. The complete vector has `n²` bits, so a dense matrix has `n⁴` entries.

| Constructor | Matrix | Constant to add | One-hot validity |
|:--|:--|:--|:--|
| `QUBO_linear_sum(n, σ)` | Symmetric `Float64` | `σ^2` | Enforce separately |
| `exact_linear_sum_qubo(n, σ)` | Upper triangular `BigInt` | `n + big(σ)^2` | Included |

Keep the original constructor for noninteger targets or when another part of
your model already enforces validity. For an integer target, the exact version
adds `(count - 1)^2` for each block containing `count` active bits.
Remove any duplicate validity penalty when migrating. Evaluate both matrices
as `dot(z, Q, z)` plus the corresponding constant. Each off-diagonal term in
the triangular matrix already contains the full coefficient.

```@example exact
using QUBOConstraints
using LinearAlgebra: dot, istriu
n, target = 2, 1
Q = exact_linear_sum_qubo(n, target)
offset = n + big(target)^2
@assert istriu(Q) && eltype(Q) == BigInt
valid = [1, 0, 0, 1]
invalid = [1, 1, 0, 0]  # same weighted sum, two invalid blocks
@assert dot(valid, Q, valid) + offset == 0
@assert dot(invalid, Q, invalid) + offset == 2
Q
```

## Check a component on every input

Use `one_hot_constraint` for explicit finite domains, including domains of
different sizes. A `QUBOComponent` stores its own offset. The vector passed to
`energy` follows `q.bits` order and includes any auxiliary bits. When exporting
a dense matrix, include the returned offset exactly once.

```@example exact
q = one_hot_constraint(:linear_sum, [0:1, 0:1]; rhs=target)
dense = dense_qubo(q)
@assert energy(q, valid) == dot(valid, dense.matrix, valid) + dense.offset == 0
@assert energy(q, invalid) == 2
report = exhaustive_check(q, x -> sum(x) == target; oracle_id="two-bit-sum")
@assert report.status == :pass && report.evaluations == 16
report.status
```

The default check requires zero minimum energy for satisfying assignments
and at least one for invalid encodings or violations. It minimizes over the
auxiliary bits for each primary code. Enumeration grows exponentially. A
budget or time limit returns `:unknown`. A `:fail` report gives a counterexample,
while `:failed` indicates an evaluation error. Use `write_component(io, q; report)`
to export the polynomial and its matching report in TOML.

The optional Constraints.jl extension provides predicates by name. Install
and load both packages to use it. A Julia function like the one above is
sufficient for a standalone check.

```julia
using QUBOConstraints
import Constraints
q = one_hot_constraint(:all_different, [1:2, 1:2])
predicate = constraint_oracle(:all_different)
@assert exhaustive_check(q, predicate; oracle_id="all-different").status == :pass
```

## Compile a logical expression

Use named codebooks to map input values to bits. The plan describes the
expression, and compilation creates the component and the mapping needed
to fill auxiliary bits. For a satisfying input, `atomic_witness` constructs
a complete bit vector that you can score directly.

```@example atomic
using QUBOConstraints
books = [structured_codebook(s, 0:1) for s in (:x, :y)]
expression = IntensionNode(:ne, :x, :y)
plan = core_atomic_plan(books, :intension; expression)
compiled = compile_atomic(plan)
codes = Dict(:x => encode_code(books[1], 0), :y => encode_code(books[2], 1))
z = atomic_witness(compiled, codes)
@assert energy(compiled.component, z) == 0
length(z)
```

To represent a plan as integer decisions, use `encode_atomic_weights` with
an `AtomicSearchSpace`. Keep the codebooks, operator order and slot count
unchanged when reconstructing it with `compile_atomic_weights`. The existing
`atomic_qubo_candidates` and `materialize_atomic_qubo` API remains available
for coefficient-based candidate generation.
