@testitem "Learn" tags=[:qubo, :learn, :regression] default_imports=false begin
    using ConstraintDomains
    using DataFrames
    using PrettyTables
    using QUBOConstraints
    using Test

    include("gradient_descent.jl")
    include("learn.jl")
end

@testitem "Atomic QUBOs bind interchangeable operand slots" tags=[:qubo] begin
    using LinearAlgebra: dot

    domains = ((3, 0, -2, 1, -1, 2), (-1, 3, 0, 1, 2))
    operands = (9, [2, -3], 3, (-1, 2), "unused")
    candidates = atomic_qubo_candidates(domains, operands; max_candidates = 15)
    @test length(candidates) == 15
    @test_throws ArgumentError atomic_qubo_candidates(
        domains, operands; max_candidates = 14)

    function matches(encoding)
        (; matrix, offset, variables) = encoding
        bits = zeros(Int, size(matrix, 1))
        for i in eachindex(domains[1]), j in eachindex(domains[2])
            fill!(bits, 0)
            bits[variables[1][i]] = bits[variables[2][j]] = 1
            expected = 2 * domains[1][i] - 3 * domains[2][j] == 3
            iszero(dot(bits, matrix, bits) + offset) == expected || return false
        end
        return true
    end
    encoding = only(filter(matches, candidates))
    @test encoding.program == (; weight_slot = 2, target_slot = 3)
    shuffled = atomic_qubo_candidates(domains, (3, (-1, 2), 9, [2, -3]))
    @test only(filter(matches, shuffled)).program == (; weight_slot = 4, target_slot = 1)

    (; matrix, offset, variables) = encoding
    for mask in 0:((1 << size(matrix, 1)) - 1)
        bits = [(mask >> (i - 1)) & 1 for i in axes(matrix, 1)]
        energy = dot(bits, matrix, bits) + offset
        @test energy >= 0
        iszero(energy) && @test all(group -> sum(bits[group]) == 1, variables)
    end
end

@testitem "Atomic pair programs transfer across source arities" tags=[:qubo] begin
    using LinearAlgebra: dot, issymmetric

    domains = ((2, 0, 4, 1, 3), (0, 4, 3, 1, 2), (3, 1, 0, 4, 2))
    operands = (5, 2, "unused")
    candidates = atomic_qubo_candidates(
        domains, operands; family = :pair, max_candidates = 88)
    @test length(candidates) == 88
    @test_throws ArgumentError atomic_qubo_candidates(domains, operands;
        family = :pair, max_candidates = 87)
    @test length(atomic_qubo_candidates(
        domains, operands; family = :all, max_candidates = 97)) == 97
    @test_throws ArgumentError atomic_qubo_candidates(domains, operands;
        family = :all, max_candidates = 96)

    function matches(encoding, domains, shift)
        (; matrix, offset, variables) = encoding
        bits = zeros(Int, size(matrix, 1))
        for positions in Iterators.product(eachindex.(domains)...)
            fill!(bits, 0)
            for (group, position) in zip(variables, positions)
                bits[group[position]] = 1
            end
            assignment = map(getindex, domains, positions)
            expected = all(
                i -> assignment[i] < assignment[i + 1] + shift, 1:(length(assignment) - 1))
            iszero(dot(bits, matrix, bits) + offset) == expected || return false
        end
        return true
    end
    found = only(filter(candidate -> matches(candidate, domains, 2), candidates))
    @test found.program == (; placement = :pair, scope = :adjacent, orientation = :forward,
        coordinate = :value, relation = :lt, operand_slot = 2)

    heldout = ((-1, 2, 4), (5, 1), (-2, 3, 4), (1, 7, 0))
    replayed = materialize_atomic_qubo(found.program, heldout, (5, 3, "unused"))
    @test matches(replayed, heldout, 3)
    @test replayed.program == found.program
    (; matrix, offset, variables) = replayed
    @test issymmetric(matrix)
    for mask in 0:((1 << size(matrix, 1)) - 1)
        bits = [(mask >> (i - 1)) & 1 for i in axes(matrix, 1)]
        energy = dot(bits, matrix, bits) + offset
        @test energy >= 0
        iszero(energy) && @test all(group -> sum(bits[group]) == 1, variables)
    end
end

@testitem "Atomic pair programs select an aligned operand and side" tags=[:qubo] begin
    using LinearAlgebra: dot

    domains = ((2, 0, 4, 1, 3), (0, 4, 3, 1, 2), (3, 1, 0, 4, 2))
    operands = ((0, 2, 1), 0, [2, -2, 3])
    candidates = atomic_qubo_candidates(
        domains, operands; family = :pair, max_candidates = 184)
    @test length(candidates) == 184
    @test_throws ArgumentError atomic_qubo_candidates(domains, operands;
        family = :pair, max_candidates = 183)

    programs = getproperty.(candidates, :program)
    other_values = atomic_qubo_candidates(
        domains, ((0, 0, 0), 3, [0, 0, 0]); family = :pair)
    @test getproperty.(other_values, :program) == programs
    @test any(
        program -> program.operand_slot === 2 && program.orientation === :reverse &&
                       program.relation === :eq,
        programs)

    function matches(encoding, domains, offsets)
        (; matrix, offset, variables) = encoding
        bits = zeros(Int, size(matrix, 1))
        for positions in Iterators.product(eachindex.(domains)...)
            fill!(bits, 0)
            for (group, position) in zip(variables, positions)
                bits[group[position]] = 1
            end
            assignment = map(getindex, domains, positions)
            expected = all(i -> assignment[i] + offsets[i] <= assignment[i + 1],
                1:(length(assignment) - 1))
            iszero(dot(bits, matrix, bits) + offset) == expected || return false
        end
        return true
    end
    found = only(filter(candidate -> matches(candidate, domains, operands[3]), candidates))
    @test found.program == (; placement = :pair, scope = :adjacent, orientation = :forward,
        coordinate = :value, relation = :le, operand_slot = 3, operand_side = :left)
    @test materialize_atomic_qubo(found.program, domains, operands).matrix == found.matrix

    heldout = ((-1, 2, 4), (5, 1), (-2, 3, 4), (1, 7, 0))
    offsets = (2, -1, 3, 9)
    @test matches(
        materialize_atomic_qubo(found.program, heldout, ((), 0, offsets)), heldout, offsets)
    @test_throws ArgumentError materialize_atomic_qubo(found.program, heldout, operands)
end

@testitem "Reusable uniform encoding and decoding" tags=[:encoding] begin
    using ConstraintDomains
    for mode in (:one_hot, :domain_wall), d in 1:5
        width = d - (mode === :domain_wall)
        x = collect(0:(d - 1))
        owned = binarize(x, d; binarization = mode)
        saved = copy(owned)
        values = similar(x)
        for bits in (ones(Int, d * width), trues(d * width), fill(true, d * width))
            for input in (x, reverse(x), zeros(Int, d))
                @test binarize!(bits, input, d; binarization = mode) === bits
                @test bits == binarize(input, d; binarization = mode)
                @test debinarize!(values, bits, d; binarization = mode) === values
                @test values == input
            end
        end
        @test owned == saved
        width == 0 && continue
        dest = [0]
        for mask in 0:(2^width - 1)
            block = digits(mask; base = 2, pad = width)
            scalar = debinarize(block, domain(0:(d - 1)), Val(mode))
            @test only(debinarize!(dest, block, d; binarization = mode)) == scalar
            @test only(debinarize(block, d; binarization = mode)) == scalar
        end
        @test only(debinarize!(dest, fill(2, width), d; binarization = mode)) ==
              typemax(Int)
    end
    shared = [0, 0]
    @test_throws ArgumentError binarize!(shared, shared, 1)
    @test_throws ArgumentError debinarize!(shared, shared, 1)
    @test_throws DimensionMismatch binarize!(Int[], [1], 2)
    @test_throws DimensionMismatch debinarize!([0], Int[], 2)
    @test_throws ArgumentError binarize!(Int[], [0], 0)
    @test_throws ArgumentError debinarize!([0], [1], 1; binarization = :unknown)
    @test_throws AssertionError binarize!([0], [1], 1)
end
