"""
    QUBO_linear_sum(n, σ)

Symmetric Float64 matrix for n one-hot variables with values in 0:n-1.
Add σ² to recover the squared residual on valid encodings. To penalize invalid
blocks as well, use `exact_linear_sum_qubo` with an integer target.
"""
function QUBO_linear_sum(n, σ)
    N = n^2
    Q = zeros(N, N)
    for i in 1:n, k in 1:n
        a = (i - 1) * n + k
        Q[a, a] = -2 * σ * (k - 1)
        for j in 1:n, l in 1:n
            b = (j - 1) * n + l
            Q[a, b] += (k - 1) * (l - 1)
        end
    end
    return Q
end
"""
    exact_linear_sum_qubo(n, σ)

Exact upper-triangular BigInt matrix for n one-hot variables with domains 0:n-1,
including one-hot validity. Add the constant offset n+σ² for a zero-set penalty.

Unlike `QUBO_linear_sum`, this matrix includes validity. Bit order remains
variable-major then value-major. Prefer `one_hot_constraint(:linear_sum, domains; rhs=σ)`
for explicit domains, offset, metadata and certification.
"""
function exact_linear_sum_qubo(n::Integer, σ::Integer)
    1 <= n <= isqrt(typemax(Int)) || throw(ArgumentError("invalid dense variable count"))
    width = Int(n)
    N = width^2
    Q = fill(big(0), N, N)
    weights = BigInt[mod(i - 1, width) for i in 1:N]
    target = big(σ)
    for j in 1:N
        Q[j, j] = weights[j]^2 - 2target * weights[j] - 1
        for i in 1:(j - 1)
            Q[i, j] = 2weights[i] * weights[j] +
                      (div(i - 1, width) == div(j - 1, width) ? 2 : 0)
        end
    end
    return Q
end
