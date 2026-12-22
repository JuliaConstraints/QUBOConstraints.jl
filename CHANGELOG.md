# Changelog

## 1.0.0

Support the 1.0 domain interface and the optional Constraints extension.

## 0.2.6

Support Constraints 0.6 in the optional extension while retaining compatibility
with the previous Constraints series.

## 0.2.5

Reduce temporary storage for one-hot and domain-wall conversions.
Keep the symmetric floating-point convention of `QUBO_linear_sum`.
Use `exact_linear_sum_qubo` for triangular integer coefficients with
one-hot validity penalties. Load Constraints integration on demand.

Use `binarize!` and `debinarize!` to reuse caller-owned vectors for
uniform domains. Exact verification reuses a private accumulator and
copies retained scores. The minimum versions are ConstraintDomains 0.4.0
and, for the optional extension, Constraints 0.5.9.
