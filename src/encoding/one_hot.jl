function is_valid(x, ::Val{:one_hot})
    selected = false
    for bit in x
        iszero(bit) && continue
        isone(bit) && !selected || return false
        selected = true
    end
    return selected
end

function binarize(x, d::D, ::Val{:one_hot}) where {T <: Number, D <: DiscreteDomain{T}}
    y = zeros(T, length(d))
    is_in = false
    for (i, v) in enumerate(get_domain(d))
        if x == v
            y[i] = 1
            is_in = true
            break
        end
    end
    @assert is_in "The value $x is not in the domain $d"
    return y
end

function debinarize(x, d::D, ::Val{:one_hot}) where {T <: Number, D <: DiscreteDomain{T}}
    length(x) == length(d) || return _invalid_encoding(T)
    selected = nothing
    for (bit, value) in zip(x, get_domain(d))
        iszero(bit) && continue
        isone(bit) && isnothing(selected) || return _invalid_encoding(T)
        selected = value
    end
    return isnothing(selected) ? _invalid_encoding(T) : selected
end

function debinarize(x, domains, ::Val{:one_hot})
    start = 0
    stop = 0
    function aux(d)
        start = stop + 1
        stop += length(d)
        return debinarize(@view(x[start:stop]), d, Val(:one_hot))
    end
    return map(aux, domains)
end

## SECTION - Test Items
@testitem "One-Hot" tags=[:encoding, :domain_wall] default_imports=false begin
    using ConstraintDomains
    using QUBOConstraints
    using Test

    x = [0, 1, 2, 3, 4]
    b = [1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1]

    @test collect(binarize(x)) == b
    @test debinarize(b) == x

    d = domain(x)
    @test debinarize(collect(binarize(x, d)), d) == x
end
