@testitem "Pair relation QUBO has exactly the intended zero-energy assignments" begin
    using Test
    using LinearAlgebra: dot

    distances = [abs(a - b) for a in 0:1, b in 0:1]
    encoding = pair_relation_qubo(!=, (2, 2, 2), (1, 2), distances, (2, 3), distances)
    bits = zeros(Int, size(encoding.matrix, 1))
    decoded = Set{NTuple{3, Int}}()
    for mask in 0:((1 << length(bits)) - 1)
        for i in eachindex(bits)
            bits[i] = (mask >> (i - 1)) & 1
        end
        energy = dot(bits, encoding.matrix, bits) + encoding.offset
        @test energy >= 0
        iszero(energy) || continue
        @test all(group -> sum(@view bits[group]) == 1, encoding.variables)
        values = Tuple(findfirst(isone, @view(bits[group])) - 1
        for group in encoding.variables)
        a, b, c = values
        @test abs(a - b) != abs(b - c)
        @test bits[encoding.left[a + 1, b + 1]] == bits[encoding.right[b + 1, c + 1]] == 1
        @test values ∉ decoded
        push!(decoded, values)
    end
    @test length(decoded) == 4
    @test decoded == Set((a, b, c) for a in 0:1 for b in 0:1 for c in 0:1 if a != c)
    @test_throws ArgumentError pair_relation_qubo(
        !=, (2, 0), (1, 1), distances, (1, 1), distances)
    @test_throws ArgumentError pair_relation_qubo(
        !=, (2, 2), (1, 3), distances, (1, 1), distances)
    @test_throws DimensionMismatch pair_relation_qubo(
        !=, (2, 3), (1, 2), distances, (1, 1), distances)
end

@testitem "Composed pair relations reuse selectors and preserve the bounded Golomb optimum" begin
    using Test
    using LinearAlgebra: dot

    function lift(encoding, features, positions)
        bits = zeros(Int, size(encoding.matrix, 1))
        for (group, position) in zip(encoding.variables, positions)
            bits[group[position]] = 1
        end
        for (feature, selector) in zip(features, encoding.selectors)
            i, j = feature.scope
            bits[selector[positions[i], positions[j]]] = 1
        end
        return bits
    end

    @testset "Exhaustion of source and auxiliary bits" begin
        first_distance = (; scope = (1, 2), values = [0 1])
        second_distance = (; scope = (1, 3), values = [0 1])
        third_distance = (; scope = (2, 3), values = [0 1; 1 0])
        features = (first_distance, second_distance, third_distance)
        relations = ((; left = 1, right = 2, allowed = (!=)),
            (; left = 2, right = 3, allowed = (==)))
        encoding = pair_relations_qubo((1, 2, 2), features, relations)
        @test size(encoding.matrix) == (13, 13)
        @test_throws ArgumentError pair_relations_qubo((1, 2, 2), features,
            ((; left = 2, right = 4, allowed = (==)),))
        first = pair_relation_qubo(!=, (1, 2, 2), first_distance.scope,
            first_distance.values, second_distance.scope, second_distance.values)
        single = pair_relations_qubo((1, 2, 2), features[1:2], relations[1:1])
        @test first.matrix == single.matrix
        @test first.offset == single.offset
        @test first.variables == single.variables
        @test [first.left, first.right] == single.selectors
        valid = lift(encoding, features, (1, 1, 2))
        bits = similar(valid)
        for mask in 0:((1 << length(bits)) - 1)
            for i in eachindex(bits)
                bits[i] = (mask >> (i - 1)) & 1
            end
            energy = dot(bits, encoding.matrix, bits) + encoding.offset
            @test energy >= 0
            @test iszero(energy) == (bits == valid)
        end
    end

    @testset "Four marks in 0..6 with a fixed origin" begin
        domains = (0:0, 0:6, 0:6, 0:6)
        pairs = [(i, j) for i in 1:4 for j in (i + 1):4]
        features = [(; scope = (i, j),
                        values = [b - a for a in domains[i], b in domains[j]])
                    for (i, j) in pairs]
        positive_distinct(a, b) = a > 0 && b > 0 && a != b
        relations = [(; left, right, allowed = positive_distinct)
                     for left in eachindex(features)
                     for right in (left + 1):length(features)]
        encoding = pair_relations_qubo(map(length, domains), features, relations)
        @test length(encoding.selectors) == 6
        @test sum(length, encoding.selectors) == 168
        @test size(encoding.matrix) == (190, 190)

        # A unit of penalty outweighs the entire bounded length objective.
        objective_matrix = 7 .* encoding.matrix
        for (position, bit) in enumerate(encoding.variables[end])
            objective_matrix[bit, bit] += domains[end][position]
        end
        objective_offset = 7 * encoding.offset
        solutions = NTuple{4, Int}[]
        scores = Int[]
        for marks in Iterators.product(domains...)
            positions = map((value, domain) -> value - first(domain) + 1, marks, domains)
            bits = lift(encoding, features, positions)
            energy = dot(bits, encoding.matrix, bits) + encoding.offset
            differences = [marks[j] - marks[i] for (i, j) in pairs]
            feasible = all(>(0), differences) && allunique(differences)
            @test iszero(energy) == feasible
            push!(scores, dot(bits, objective_matrix, bits) + objective_offset)
            feasible && push!(solutions, marks)
        end
        @test Set(solutions) == Set([(0, 1, 4, 6), (0, 2, 5, 6)])
        @test minimum(scores) == 6
    end
end
