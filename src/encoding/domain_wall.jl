function is_valid(x, ::Val{:domain_wall})
    ended = false
    for bit in x
        if iszero(bit)
            ended = true
        elseif !isone(bit) || ended
            return false
        end
    end
    return true
end

function binarize(x, d::D, ::Val{:domain_wall}) where {T <: Number, D <: DiscreteDomain{T}}
    b0 = _domain_wall_zero(d)
    y = zeros(T, length(d) - b0)
    is_in = false
    for (i, v) in enumerate(get_domain(d))
        i > b0 && (y[i - b0] = 1)
        (is_in = x == v) && break
    end
    @assert is_in "The value $x is not in the domain $d"
    return y
end

function debinarize(
        x, d::D, ::Val{:domain_wall}) where {T <: Number, D <: DiscreteDomain{T}}
    b0 = _domain_wall_zero(d)
    length(x) == length(d) - b0 || return _invalid_encoding(T)
    at_one = true
    selected = nothing
    if b0
        # The first (implicit) bit always selects zero. Each following
        # leading one advances by one position in this zero-based range.
        index = 1
        for bit in x
            if iszero(bit)
                at_one = false
            elseif isone(bit) && at_one
                index += 1
            else
                return _invalid_encoding(T)
            end
        end
        return get_domain(d)[index]
    end
    for (bit, value) in zip(x, get_domain(d))
        if iszero(bit)
            at_one = false
        elseif isone(bit) && at_one
            selected = value
        else
            return _invalid_encoding(T)
        end
    end
    return isnothing(selected) ? _invalid_encoding(T) : selected
end

function debinarize(x, domains::Vector{D},
        ::Val{:domain_wall}
) where {D <: DiscreteDomain}
    start = 0
    stop = 0
    function aux(d)
        b0 = _domain_wall_zero(d)
        start = stop + 1
        stop += length(d) - b0

        return debinarize(@view(x[start:stop]), d, Val(:domain_wall))
    end
    return map(aux, domains)
end

## SECTION - Test Items
@testitem "Domain Wall" tags=[:encoding, :domain_wall] default_imports=false begin
    using ConstraintDomains
    using QUBOConstraints
    using Test

    x = [0, 1, 2, 3, 4, 5]

    d = domain([0, 1, 2, 3, 4])
    y = [0, 1, 2, 3, 4]

    a = [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0,
        1, 1, 1, 0, 0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1]

    @test collect(binarize(x; binarization = :domain_wall)) == a
    @test debinarize(a; binarization = :domain_wall) == x

    @test debinarize(collect(binarize(y, d; binarization = :domain_wall)),
        d; binarization = :domain_wall) == y
end

@testitem "Domain wall implicit zero and invalid binary patterns" begin
    using ConstraintDomains
    for width in 1:6
        d = domain(0:(width - 1))
        for mask in 0:(2^(width - 1) - 1)
            bits = [(mask >> j) & 1 for j in 0:(width - 2)]
            expected = issorted(bits; rev = true) ? sum(bits) : typemax(Int)
            @test debinarize(bits, d, Val(:domain_wall)) == expected
        end
    end
    @test debinarize([2, 0], domain(0:2), Val(:domain_wall)) == typemax(Int)
end
