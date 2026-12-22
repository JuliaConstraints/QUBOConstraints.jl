"""
    is_valid(x, encoding::Symbol = :none)

Check if `x` has a valid format for `encoding`.

For instance, `encoding == :one_hot` requires exactly one binary bit to be set.
"""
is_valid(x, encoding::Symbol = :none) = is_valid(x, Val(encoding))

is_valid(x, ::Val) = true

function _domain_wall_zero(d)
    d isa RangeDomain && !isempty(get_domain(d)) && iszero(first(get_domain(d)))
end

function _invalid_encoding(::Type{T}) where {T}
    applicable(typemax, T) && return typemax(T)
    throw(ArgumentError("Invalid binary encoding for domain value type $T"))
end

"""
    binarize(x[, domain]; binarization = :one_hot)

Binarize `x` following the `binarization` encoding. If `x` is a vector (instead of a number per say), `domain` is optional.
"""
function binarize(x::Vector{T}, d = length(x); binarization = :one_hot) where {T <: Number}
    if d isa Int && d > 0 && (binarization === :one_hot || binarization === :domain_wall)
        width = d - (binarization === :domain_wall)
        bits = Vector{Int}(undef, Base.checked_mul(length(x), width))
        return _encode_uniform!(bits, x, d, width, binarization)
    end
    return collect(Iterators.flatten(map(i -> binarize(i, d; binarization), x)))
end

function binarize(x::T, domain_size::Int; binarization = :one_hot) where {T <: Number}
    return binarize(x, domain(0:(domain_size - 1)), Val(binarization))
end

function binarize(
        x::Number, d::DiscreteDomain{T}; binarization = :one_hot) where {T <: Number}
    return binarize(x, d, Val(binarization))
end

function binarize(x::Vector{T}, d::Vector{D};
        binarization = :one_hot
) where {T <: Number, D <: DiscreteDomain}
    length(x) == length(d) || throw(DimensionMismatch("Expected one domain per value"))
    return collect(Iterators.flatten(map(
        elt -> binarize(elt[1], elt[2]; binarization), zip(x, d))))
end

@testitem "Exact binary encoding across discrete domain layouts" tags=[:encoding] default_imports=false begin
    using ConstraintDomains, QUBOConstraints, Test

    high = big(typemax(Int)) + 1
    wide = domain([high, high + 3, high + 8])
    zero_based = domain(0:3)
    mixed = DiscreteDomain[wide, zero_based]
    for mode in (:one_hot, :domain_wall)
        arbitrary = [high, high + 8]
        encoded = binarize(arbitrary, wide; binarization = mode)
        @test debinarize(encoded, wide; binarization = mode) == arbitrary
        @test eltype(debinarize(encoded, wide; binarization = mode)) === BigInt
        ordinary = [3, 0]
        @test debinarize(binarize(ordinary, zero_based; binarization = mode),
            zero_based; binarization = mode) ==
              ordinary
        projected = debinarize(binarize(BigInt[high + 3, 2], mixed; binarization = mode),
            mixed; binarization = mode)
        @test projected[1] isa BigInt && projected[1] == high + 3
        @test projected[2] === 2
        @test_throws ArgumentError debinarize([0, 0, 0], [wide]; binarization = mode)
        @test_throws ArgumentError debinarize([0], wide; binarization = mode)
        @test_throws ArgumentError debinarize([0], mixed; binarization = mode)
    end
    @test !is_valid([-1, 2], :one_hot)
    @test !is_valid([2, 0], :domain_wall)
    @test !is_valid([0, 1], :domain_wall)
    @test !is_valid([1, 1], :one_hot)
    @test debinarize([1, 1, 0, 0], [zero_based]) == [typemax(Int)]
    @test_throws ArgumentError debinarize([0, 0])
    @test_throws DimensionMismatch binarize([1, 2], [zero_based])
    zero_width = [domain(0:0), domain(0:0)]
    @test debinarize(Int[], zero_width; binarization = :domain_wall) == [0, 0]
end

"""
    debinarize(x[, domain]; binarization = :one_hot)

Decode a binary vector in domain order, preserving the domain value type.
If the domain is omitted, infer a uniform zero-based domain from the default
layout. Invalid blocks return `typemax(T)` when the domain type defines it
and throw `ArgumentError` otherwise.
"""
function debinarize(x; binarization = :one_hot)
    n = length(x)
    ds = binarization === :domain_wall ? Int((1 + isqrt(1 + 4 * big(n))) ÷ 2) : isqrt(n)
    expected = binarization === :domain_wall ? big(ds) * (ds - 1) : big(ds) * ds
    n > 0 && n == expected ||
        throw(ArgumentError("Cannot infer a uniform domain from the binary vector length"))
    return debinarize(x, ds; binarization)
end

Base.@constprop :aggressive function debinarize(
        x, domain_size::Int; binarization = :one_hot)
    if x isa AbstractVector && firstindex(x) == 1 &&
       (binarization === :one_hot || binarization === :domain_wall)
        width = _uniform_width(domain_size, binarization)
        width > 0 ||
            throw(ArgumentError("Provide the complete domain list for zero-width encodings"))
        count, remainder = divrem(length(x), width)
        iszero(remainder) ||
            throw(ArgumentError("Binary vector length is not divisible by the domain width"))
        return _decode_uniform!(Vector{Int}(undef, count), x, width, binarization)
    end
    return debinarize(x, domain(0:(domain_size - 1)); binarization)
end

function debinarize(x, domains_sizes::Vector{Int}; binarization = :one_hot)
    domains = map(ds -> domain(0:(ds - 1)), domains_sizes)
    return debinarize(x, domains; binarization)
end

function debinarize(x, d::D; binarization = :one_hot) where {D <: DiscreteDomain}
    width = length(d) - (binarization === :domain_wall && _domain_wall_zero(d))
    width > 0 ||
        throw(ArgumentError("Provide the complete domain list for zero-width encodings"))
    count, remainder = divrem(length(x), width)
    iszero(remainder) ||
        throw(ArgumentError("Binary vector length is not divisible by the domain width"))
    if binarization === :one_hot
        return _decode_uniform(x, d, width, count, Val(:one_hot))
    elseif binarization === :domain_wall
        return _decode_uniform(x, d, width, count, Val(:domain_wall))
    end
    return debinarize(x, fill(d, count); binarization)
end

function debinarize(x, domains::Vector{D}; binarization = :one_hot
) where {D <: DiscreteDomain}
    size = sum(d -> length(d) - (binarization === :domain_wall && _domain_wall_zero(d)),
        domains; init = 0)
    length(x) == size ||
        throw(ArgumentError("Binary vector length does not match the domain list"))
    return debinarize(x, domains, Val(binarization))
end

# A single domain suffices for every block. Avoid building a repeated
# domain list and capturing a mutable cursor in the decoder.
function _decode_uniform(x, d, width, count, mode)
    return map(1:count) do i
        start = firstindex(x) + (i - 1) * width
        debinarize(@view(x[start:(start + width - 1)]), d, mode)
    end
end

@testitem "Uniform encoding matches scalar encoders" begin
    for mode in (:one_hot, :domain_wall), width in (1, 2, 5, 16)
        x = repeat(collect(0:(width - 1)), 4)
        expected = reduce(vcat, [binarize(i, width; binarization = mode) for i in x])
        bits = binarize(x, width; binarization = mode)
        @test bits == expected
        @test bits !== binarize(x, width; binarization = mode)
        isempty(bits) || @test debinarize(bits, width; binarization = mode) == x
        @test_throws AssertionError binarize([-1], width; binarization = mode)
        @test_throws AssertionError binarize([width], width; binarization = mode)
        @test_throws AssertionError binarize([0.5], width; binarization = mode)
    end
end

function _uniform_width(d, mode)
    d > 0 || throw(ArgumentError("Expected a positive domain size"))
    mode === :one_hot && return d
    mode === :domain_wall && return d - 1
    throw(ArgumentError("Expected :one_hot or :domain_wall"))
end

function _check_buffers(values, bits, width)
    Base.require_one_based_indexing(values, bits)
    length(bits) == Base.checked_mul(length(values), width) ||
        throw(DimensionMismatch("Wrong bit count for the provided values and domain"))
    Base.mightalias(values, bits) &&
        throw(ArgumentError("Input and output must not overlap"))
end

"""
    binarize!(bits, x, d=length(x); binarization=:one_hot)

Fill and return a caller-owned Int or Bool vector for a uniform domain 0:d-1.
Allow d bits per input for one-hot or d-1 for domain-wall encoding. Use
one-based, non-overlapping vectors. Invalid values can leave partial output.
"""
function binarize!(bits::AbstractVector{<:Union{Bool, Int}}, x::AbstractVector{<:Number},
        d::Int = length(x); binarization = :one_hot)
    width = _uniform_width(d, binarization)
    _check_buffers(x, bits, width)
    return _encode_uniform!(bits, x, d, width, binarization)
end

function _encode_uniform!(bits, x, d, width, mode)
    fill!(bits, false)
    for (i, value) in enumerate(x)
        isinteger(value) && 0 <= real(value) < d ||
            throw(AssertionError("Expected a value in 0:$(d-1)"))
        offset = (i - 1) * width
        index = Int(real(value))
        if mode === :one_hot
            bits[offset + index + 1] = true
        else
            for j in 1:index
                bits[offset + j] = true
            end
        end
    end
    return bits
end

"""
    debinarize!(values, bits, d; binarization=:one_hot)

Decode into an existing Int vector for the uniform domain 0:d-1. Invalid
blocks produce typemax(Int). For a zero-width domain wall the length of
values supplies the number of variables. Vectors must be one-based and disjoint.
"""
function debinarize!(values::AbstractVector{Int}, bits::AbstractVector, d::Int;
        binarization = :one_hot)
    width = _uniform_width(d, binarization)
    _check_buffers(values, bits, width)
    return _decode_uniform!(values, bits, width, binarization)
end

function _decode_uniform!(values, bits, width, mode)
    for i in eachindex(values)
        offset = (i - 1) * width
        value = mode === :one_hot ? -1 : 0
        for j in 1:width
            bit = bits[offset + j]
            iszero(bit) && continue
            if !isone(bit) || (mode === :one_hot ? value != -1 : value != j - 1)
                value = typemax(Int)
                break
            end
            value = mode === :one_hot ? j - 1 : j
        end
        values[i] = value == -1 ? typemax(Int) : value
    end
    return values
end
