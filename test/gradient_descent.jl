struct GradientDescentOptimizer <: QUBOConstraints.AbstractOptimizer
    binarization::Symbol
    η::Float64
    precision::Int
    oversampling::Bool
end

function GradientDescentOptimizer(;
        binarization = :one_hot,
        η = 0.001,
        precision = 5,
        oversampling = false
)
    return GradientDescentOptimizer(binarization, η, precision, oversampling)
end

predict(x, Q) = transpose(x) * Q * x

loss(x, y, Q) = (predict(x, Q) .- y) .^ 2

function make_df(X, Q, penalty, binarization, domains)
    df = DataFrame()
    for (i, x) in enumerate(X)
        if i == 1
            df = DataFrame(transpose(x), :auto)
        else
            push!(df, transpose(x))
        end
    end

    dim = length(df[1, :])

    if binarization == :none
        df[!, :penalty] = map(r -> penalty(Vector(r)), eachrow(df))
        df[!, :predict] = map(r -> predict(Vector(r), Q), eachrow(df[:, 1:dim]))
    else
        df[!, :penalty] = map(
            r -> penalty(binarize(Vector(r), domains; binarization)),
            eachrow(df)
        )
        df[!, :predict] = map(
            r -> predict(binarize(Vector(r), domains; binarization), Q),
            eachrow(df[:, 1:dim])
        )
    end

    min_false = minimum(
        filter(:penalty => >(minimum(df[:, :penalty])), df)[:, :predict];
        init = typemax(Int)
    )
    df[!, :shifted] = df[:, :predict] .- min_false
    df[!, :accurate] = df[:, :penalty] .* df[:, :shifted] .≥ 0.0

    return df
end

function preliminaries(X, domains, binarization)
    if binarization == :none
        n = length(first(X))
        return X, zeros(n, n)
    else
        Y = map(x -> collect(binarize(x, domains; binarization)), X)
        n = length(first(Y))
        return Y, zeros(n, n)
    end
end

function preliminaries(X, _)
    n = length(first(X))
    return X, zeros(n, n)
end

function train!(Q, X, penalty, η, precision, X_test, oversampling, binarization, domains)
    try
        penalty(first(X))
    catch e
        if isa(e, UndefKeywordError)
            penalty = (x; dom_size = δ_extrema(Iterators.flatten(X))) -> penalty(
                x; dom_size)
        else
            throw(e)
        end
    end
    for x in (oversampling ? oversample(X, penalty) : X)
        target = penalty(x)
        gradient_step!(Q, x, target, η)
    end

    Q[:, :] = round.(precision * Q)

    df = make_df(X_test, Q, penalty, binarization, domains)
    return pretty_table(describe(df[!, [:penalty, :predict, :shifted, :accurate]]))
end

function train(
        X,
        penalty,
        domains::Vector{D};
        optimizer = GradientDescentOptimizer(),
        X_test = X
) where {D <: DiscreteDomain}
    Y, Q = preliminaries(X, domains, optimizer.binarization)
    train!(
        Q, Y, penalty, optimizer.η, optimizer.precision, X_test,
        optimizer.oversampling, optimizer.binarization, domains
    )
    return Q
end

function train(
        X,
        penalty,
        dom_stuff = nothing;
        optimizer = GradientDescentOptimizer(),
        X_test = X
)
    return train(X, penalty, to_domains(X, dom_stuff); optimizer, X_test)
end

function gradient_step!(Q, x, target, η)
    residual = predict(x, Q) - target
    for j in axes(Q, 2), i in axes(Q, 1)
        Q[i, j] -= η * (2 * residual * x[i] * x[j])
    end
    return Q
end

@testset "Squared QUBO loss gradient by central differences" begin
    Q = [0.1 0.2 0.3; 0.4 0.5 0.6; 0.7 0.8 0.9]
    h, η = 1e-5, 0.05
    for x in (Bool[1, 0, 1], [1.5, -0.5, 2.0]), target in (0.75, 10.0, predict(x, Q))
        updated = gradient_step!(copy(Q), x, target, η)
        for k in CartesianIndices(Q)
            plus, minus = copy(Q), copy(Q)
            plus[k] += h
            minus[k] -= h
            numerical = (loss(x, target, plus) - loss(x, target, minus)) / (2h)
            @test (Q[k] - updated[k]) / η ≈ numerical atol=1e-8 rtol=1e-8
        end
    end
end
