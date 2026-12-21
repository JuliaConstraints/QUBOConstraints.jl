# Matrix entries use the symmetric x' * Q * x convention. A pair placement is
# twice its stored coefficient, while constant and unary placements are direct.
_place_constant(offset, coefficient) = offset + coefficient

function _place_unary!(matrix, bit, coefficient)
    matrix[bit, bit] += coefficient
    return nothing
end

function _place_pair!(matrix, first, second, coefficient)
    matrix[first, second] += coefficient
    matrix[second, first] += coefficient
    return nothing
end

function _place_boolean_product!(matrix, a, b, product)
    # Twice the Boolean AND penalty a*b - 2*a*product - 2*b*product + 3*product.
    _place_pair!(matrix, a, b, 1)
    _place_pair!(matrix, a, product, -2)
    _place_pair!(matrix, b, product, -2)
    _place_unary!(matrix, product, 6)
    return nothing
end

function _place_square!(matrix, offset, coefficients, target)
    offset = _place_constant(offset, target^2)
    for (bit, coefficient) in enumerate(coefficients)
        _place_unary!(matrix, bit, coefficient^2 - 2 * target * coefficient)
        for earlier in 1:(bit - 1)
            _place_pair!(matrix, earlier, bit, coefficients[earlier] * coefficient)
        end
    end
    return offset
end

function _atomic_qubo_candidate(layout, domains, weights, target, program)
    matrix = copy(layout.matrix)
    coefficients = [weight * value for (weight, values) in zip(weights, domains)
                    for value in values]
    offset = _place_square!(matrix, layout.offset, coefficients, target)
    return (; matrix, offset, layout.variables, program)
end

function _atomic_domains(domains)
    values = map(collect(domains)) do domain
        entries = collect(domain)
        entries isa AbstractVector && !isempty(entries) &&
            all(v -> v isa Integer, entries) ||
            throw(ArgumentError("provide a nonempty collection of integer domain values"))
        allunique(entries) || throw(ArgumentError("domain values must be distinct"))
        return collect(BigInt, entries)
    end
    isempty(values) && throw(ArgumentError("provide at least one source domain"))
    return values
end

function _atomic_layout(values)
    base = _one_hot_layout(length.(values), ())
    return (; matrix = BigInt.(base.matrix), offset = big(base.offset), base.variables)
end

"""
    atomic_qubo_candidates(domains, operands::Tuple = (); family = :affine, max_candidates = 256)

Enumerate QUBO programs from the ordered integer source domains and positional
operands. With `family = :affine`, each integer scalar can supply a target or a weight
shared by all source variables. Each integer vector or tuple of source arity
can supply the weights in source order. The grammar also offers target zero
and unit weights. All compatible weight and target selections are paired.

With `family = :pair`, choose adjacent or all distinct source variable pairs,
forward or reverse source order, domain values or their one-based positions,
and an equality, inequality, less-than or less-than-or-equal relation. Any
integer operand or the constant zero can shift the right side. An integer
vector or tuple of source arity can shift either side, with the component
chosen by the variable's index in source order. Each program uses one shift
slot, and each forbidden combination places a positive symmetric pair coefficient.

Choose `family = :all` to enumerate both program families. If the total count
exceeds `max_candidates`, throw an `ArgumentError` before allocating candidate
matrices.

Each candidate provides exact `matrix`, `offset` and one-hot bit ranges
`variables`. Its `program` records the choices and originating operand
slots. A slot of `nothing` refers to a grammar constant. No auxiliary bits
are used. A candidate has zero energy exactly when its bits are one-hot
and its program is satisfied. Domain positions in a witness follow the
supplied iteration order.
"""
function atomic_qubo_candidates(domains, operands::Tuple = (); family::Symbol = :affine,
        max_candidates::Integer = 256)
    max_candidates > 0 || throw(ArgumentError("candidate budget must be positive"))
    family in (:affine, :pair, :all) || throw(ArgumentError("unknown atomic QUBO family"))
    values = _atomic_domains(domains)

    weights, targets = family === :pair ? ((), ()) :
                       _atomic_affine_options(length(values), operands)
    shifts = family === :affine ? () : _atomic_pair_shifts(length(values), operands)
    # Each shift is tried with two scopes, two coordinates, and up to eight
    # relation/orientation combinations.
    pair_count = sum(shift -> isnothing(first(shift).operand_slot) ? big(24) : big(32),
        shifts; init = big(0))
    count = big(length(weights)) * length(targets) + pair_count
    count <= max_candidates ||
        throw(ArgumentError("atomic QUBO grammar exceeds its candidate budget"))

    layout = _atomic_layout(values)
    family === :pair && return _atomic_pair_candidates(layout, values, shifts)
    affine = _atomic_affine_candidates(layout, values, weights, targets)
    return family === :affine ? affine :
           vcat(affine, _atomic_pair_candidates(layout, values, shifts))
end

function _atomic_aligned_operand(operand, arity)
    return operand isa Union{AbstractVector, Tuple} && length(operand) == arity &&
           all(v -> v isa Integer, operand)
end

function _atomic_affine_options(arity, operands)
    weight_options = Tuple{Union{Int, Nothing}, Vector{BigInt}}[(
        nothing, ones(BigInt, arity))]
    target_options = Tuple{Union{Int, Nothing}, BigInt}[(nothing, big(0))]
    for (slot, operand) in enumerate(operands)
        if operand isa Integer
            coefficient = BigInt(operand)
            push!(weight_options, (slot, fill(coefficient, arity)))
            push!(target_options, (slot, coefficient))
        elseif _atomic_aligned_operand(operand, arity)
            push!(weight_options, (slot, collect(BigInt, operand)))
        end
    end
    return weight_options, target_options
end

function _atomic_affine_candidates(layout, values, weight_options, target_options)
    return [_atomic_qubo_candidate(
                layout, values, weights, target, (; weight_slot, target_slot))
            for (weight_slot, weights) in weight_options
            for (target_slot, target) in target_options]
end

function _atomic_pair_shifts(arity, operands)
    shifts = Tuple{NamedTuple, Union{BigInt, Vector{BigInt}}}[
        ((; operand_slot = nothing), big(0))]
    for (slot, operand) in enumerate(operands)
        if operand isa Integer
            push!(shifts, ((; operand_slot = slot), BigInt(operand)))
        elseif _atomic_aligned_operand(operand, arity)
            aligned = collect(BigInt, operand)
            for operand_side in (:left, :right)
                push!(shifts, ((; operand_slot = slot, operand_side), aligned))
            end
        end
    end
    return shifts
end

function _atomic_pair_candidates(layout, values, shifts)
    return [_atomic_pair_candidate(layout, values, shift,
                (; placement = :pair, scope, orientation, coordinate, relation, slot...))
            for (slot, shift) in shifts
            for scope in (:adjacent, :all)
            for coordinate in (:value, :position)
            for relation in (:eq, :ne, :lt, :le)
            for orientation in (isnothing(slot.operand_slot) && relation in (:eq, :ne) ?
                                (:forward,) : (:forward, :reverse))]
end

_atomic_relation(::Val{:eq}) = (==)
_atomic_relation(::Val{:ne}) = (!=)
_atomic_relation(::Val{:lt}) = (<)
_atomic_relation(::Val{:le}) = (<=)

_atomic_partners(::Val{:adjacent}, first, _) = (first + 1,)
_atomic_partners(::Val{:all}, first, last) = (first + 1):last
_atomic_orient(::Val{:forward}, first, second) = (first, second)
_atomic_orient(::Val{:reverse}, first, second) = (second, first)
_atomic_coordinate(::Val{:value}, values) = values
_atomic_coordinate(::Val{:position}, values) = eachindex(values)
_atomic_pair_offset(shift::BigInt, _) = shift
_atomic_pair_offset(shift::Vector{BigInt}, variable) = shift[variable]

function _atomic_pair_candidate(layout, values, shift, program)
    matrix = copy(layout.matrix)
    relation = _atomic_relation(Val(program.relation))
    coordinates = map(values) do domain
        _atomic_coordinate(Val(program.coordinate), domain)
    end
    shifted = map(coordinates, eachindex(coordinates)) do domain, variable
        domain .+ _atomic_pair_offset(shift, variable)
    end
    left_values, right_values = get(program, :operand_side, :right) === :left ?
                                (shifted, coordinates) : (coordinates, shifted)
    arity = length(values)
    for first in 1:(arity - 1), second in _atomic_partners(Val(program.scope), first, arity)
        left, right = _atomic_orient(Val(program.orientation), first, second)
        for (left_bit, a) in zip(layout.variables[left], left_values[left]),
            (right_bit, b) in zip(layout.variables[right], right_values[right])

            relation(a, b) || _place_pair!(matrix, left_bit, right_bit, 1)
        end
    end
    return (; matrix, layout.offset, layout.variables, program)
end

"""
    materialize_atomic_qubo(program, domains, operands::Tuple = ())

Apply a program returned by [`atomic_qubo_candidates`](@ref) to new ordered
domains and operands. The operand slots and program choices are reused.
"""
function materialize_atomic_qubo(
        program::NamedTuple{(:weight_slot, :target_slot)}, domains,
        operands::Tuple = ())
    values = _atomic_domains(domains)
    (; weight_slot, target_slot) = program
    weight = isnothing(weight_slot) ? 1 : operands[weight_slot]
    weights = weight isa Integer ? fill(BigInt(weight), length(values)) :
              collect(BigInt, weight)
    length(weights) == length(values) ||
        throw(DimensionMismatch("weight operand does not match the source arity"))
    target = isnothing(target_slot) ? big(0) : BigInt(operands[target_slot])
    return _atomic_qubo_candidate(_atomic_layout(values), values, weights, target, program)
end

function materialize_atomic_qubo(
        program::NamedTuple{(
            :placement, :scope, :orientation, :coordinate, :relation, :operand_slot)},
        domains, operands::Tuple = ())
    program.placement === :pair || throw(ArgumentError("unknown coefficient placement"))
    values = _atomic_domains(domains)
    slot = program.operand_slot
    shift = isnothing(slot) ? big(0) : BigInt(operands[slot])
    return _atomic_pair_candidate(_atomic_layout(values), values, shift, program)
end

function materialize_atomic_qubo(
        program::NamedTuple{
            (:placement, :scope, :orientation, :coordinate,
            :relation, :operand_slot, :operand_side)},
        domains, operands::Tuple = ())
    program.placement === :pair || throw(ArgumentError("unknown coefficient placement"))
    program.operand_side in (:left, :right) ||
        throw(ArgumentError("unknown pair operand side"))
    values = _atomic_domains(domains)
    operand = operands[program.operand_slot]
    _atomic_aligned_operand(operand, length(values)) ||
        throw(ArgumentError("provide one integer pair offset per source variable"))
    return _atomic_pair_candidate(
        _atomic_layout(values), values, collect(BigInt, operand), program)
end
