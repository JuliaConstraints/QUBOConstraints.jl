function _add_linear_square!(matrix, indices, coefficients, target = 0)
    for (index, coefficient) in zip(indices, coefficients)
        matrix[index, index] -= 2 * target * coefficient
        for (other, second) in zip(indices, coefficients)
            matrix[index, other] += coefficient * second
        end
    end
    return target^2
end

function _link_pair!(matrix, selectors, first_variable, second_variable)
    rows, columns = size(selectors)
    for row in 1:rows
        _add_linear_square!(matrix, [selectors[row, :]; first_variable[row]],
            [ones(Int, columns); -1])
    end
    for column in 1:columns
        _add_linear_square!(matrix, [selectors[:, column]; second_variable[column]],
            [ones(Int, rows); -1])
    end
    return nothing
end

function _one_hot_layout(counts, selector_sizes)
    last_bit = 0
    function reserve(count)
        first_bit = Base.Checked.checked_add(last_bit, 1)
        last_bit = Base.Checked.checked_add(last_bit, count)
        return first_bit:last_bit
    end
    variables = [reserve(count) for count in counts]
    selectors = [reserve(count) for count in selector_sizes]
    matrix = zeros(Int, last_bit, last_bit)
    offset = sum(
        bits -> _add_linear_square!(matrix, bits, ones(Int, length(bits)), 1), variables)
    return (; matrix, offset, variables, selectors)
end

"""
    pair_relation_qubo(allowed, sizes, left_scope, left_features, right_scope, right_features)

Encode a relation between two features of pairs of finite-domain variables.
`sizes` gives the number of values of each source variable. Each scope is a
pair of one-based variable indices. The corresponding feature table gives
one feature value for each pair of domain positions in that order.
`allowed(left, right)` returns whether the two feature values may coexist.

The returned symmetric integer `matrix` and `offset` represent the energy
`bits' * matrix * bits + offset`. `variables` lists the one-hot bit positions
of each source variable. `left` and `right` give the auxiliary selector bit
indices in the same shape as their feature tables. Each feature table cell
adds one auxiliary bit to the dense matrix.

Each source variable selects one value. Quadratic penalties equate each
selector's row and column sums to the corresponding source bits, so each
source assignment has exactly one consistent auxiliary assignment. A forbidden
combination of pair features then adds a positive energy. Zero energy therefore
requires valid source bits, consistent selectors and an allowed relation.
Overlapping scopes share the source bits.
"""
function pair_relation_qubo(allowed, sizes, left_scope::NTuple{2, Int},
        left_features::AbstractMatrix, right_scope::NTuple{2, Int}, right_features::AbstractMatrix)
    features = ((; scope = left_scope, values = left_features),
        (; scope = right_scope, values = right_features))
    encoding = pair_relations_qubo(sizes, features, ((; left = 1, right = 2, allowed),))
    return (; encoding.matrix, encoding.offset, encoding.variables,
        left = encoding.selectors[1], right = encoding.selectors[2])
end

"""
    pair_relations_qubo(sizes, features, relations)

Encode a conjunction of relations over shared pair features. Each feature is
`(scope=(i,j), values=table)`, with the same scope and table convention as
[`pair_relation_qubo`](@ref). Each relation is `(left=k, right=l, allowed=f)`,
where `k` and `l` index features and `f(v, w)` is a Boolean predicate.

The returned `matrix`, `offset` and `variables` use the single-relation energy
and encoding convention. `selectors[k]` contains the auxiliary indices for
feature `k`. All relations using that feature share its selector and consistency
penalties. Zero energy requires valid source and auxiliary bits and satisfaction
of every relation.
"""
function pair_relations_qubo(sizes, features, relations)
    counts = collect(Int, sizes)
    isempty(counts) && throw(ArgumentError("provide source domain sizes"))
    all(>(0), counts) || throw(ArgumentError("source domain sizes must be positive"))
    tables = collect(features)
    for (; scope, values) in tables
        scope isa NTuple{2, Int} && all(i -> checkbounds(Bool, counts, i), scope) ||
            throw(ArgumentError("pair scope refers to an unknown variable"))
        values isa AbstractMatrix && size(values) == map(i -> counts[i], scope) ||
            throw(DimensionMismatch("feature table does not match its pair scope"))
        Base.require_one_based_indexing(values)
    end

    layout = _one_hot_layout(counts, (length(feature.values) for feature in tables))
    (; matrix, offset, variables) = layout
    selectors = [reshape(collect(bits), size(feature.values))
                 for (bits, feature) in zip(layout.selectors, tables)]
    for (feature, selector) in zip(tables, selectors)
        i, j = feature.scope
        _link_pair!(matrix, selector, variables[i], variables[j])
    end
    for (; left, right, allowed) in relations
        all(i -> i isa Int && checkbounds(Bool, tables, i), (left, right)) ||
            throw(ArgumentError("relation refers to an unknown pair feature"))
        for (j, second) in enumerate(tables[right].values),
            (i, first) in enumerate(tables[left].values)

            allowed(first, second)::Bool && continue
            row, column = selectors[left][i], selectors[right][j]
            matrix[row, column] += 1
            matrix[column, row] += 1
        end
    end
    return (; matrix, offset, variables, selectors)
end

"""
    finite_tables_qubo(sizes, tables)

Encode a conjunction of finite-domain tables of arbitrary positive arity.
Each table has a tuple of one-based variable indices `scope` and an iterable
`supports` of allowed tuples, expressed in one-based domain positions.
Repeated variables must agree within a tuple. Inconsistent tuples are discarded
and duplicate tuples collapse to a single selector, retaining first occurrence order.
For a conflict table, pass its allowed complement on the declared domains.

Return `matrix`, `offset`, the shared one-hot ranges `variables`, and the
auxiliary ranges `selectors` indexed in the order of the retained `supports`.
The dense integer QUBO has one auxiliary bit per retained tuple. Squares link
each source bit to the sum of selectors with that value in its table column.
The energy `bits' * matrix * bits + offset` is nonnegative, with exactly one
zero-energy auxiliary assignment per satisfying source assignment.
An empty support table makes zero energy impossible.
"""
function finite_tables_qubo(sizes, tables)
    counts = collect(Int, sizes)
    isempty(counts) && throw(ArgumentError("provide source domain sizes"))
    all(>(0), counts) || throw(ArgumentError("source domain sizes must be positive"))

    prepared = _prepare_support_tables(counts, tables)
    layout = _one_hot_layout(counts, (length(table.supports) for table in prepared))
    _add_support_tables!(layout, prepared, layout.selectors)
    return (; layout..., supports = [table.supports for table in prepared])
end

function _prepare_support_tables(counts, tables)
    return map(collect(tables)) do table
        (; scope, supports) = table
        scope isa Tuple && !isempty(scope) &&
            all(i -> i isa Int && checkbounds(Bool, counts, i), scope) ||
            throw(ArgumentError("table scope must refer to at least one known variable"))
        first_positions = [findfirst(==(i), scope) for i in scope]
        columns = [column
                   for column in eachindex(scope) if first_positions[column] == column]
        retained = NTuple{length(scope), Int}[]
        seen = Set{eltype(retained)}()
        for values in supports
            length(values) == length(scope) ||
                throw(DimensionMismatch("support tuple does not match its table scope"))
            all(
                ((value, variable),) -> value isa Integer && 1 <= value <= counts[variable],
                zip(values, scope)) ||
                throw(ArgumentError("support tuple contains an invalid domain position"))
            row = Tuple(Int(value) for value in values)
            all(column -> row[column] == row[first_positions[column]], eachindex(scope)) ||
                continue
            row in seen && continue
            push!(seen, row)
            push!(retained, row)
        end
        return (; scope, columns, supports = retained)
    end
end

function _add_support_tables!(layout, prepared, selector_groups)
    for (table, selectors) in zip(prepared, selector_groups)
        for column in table.columns
            source = layout.variables[table.scope[column]]
            groups = [Int[] for _ in source]
            for (row, selector) in zip(table.supports, selectors)
                push!(groups[row[column]], selector)
            end
            for (bits, source_bit) in zip(groups, source)
                coefficients = [ones(Int, length(bits)); -1]
                push!(bits, source_bit)
                _add_linear_square!(layout.matrix, bits, coefficients)
            end
        end
    end
    return nothing
end

"""
    binary_tables_qubo(sizes, tables)

Encode a conjunction of binary finite-domain tables over shared one-hot variables.
Each table is `(scope=(i,j), allowed=mask)`. The Boolean matrix `mask` has one row
per domain position of variable `i` and one column per position of variable
`j`. A repeated variable uses only the diagonal of its table on valid assignments.

Return `matrix`, `offset` and the one-hot bit ranges `variables`. The energy
`bits' * matrix * bits + offset` is nonnegative on binary inputs and is zero
exactly for valid one-hot assignments satisfying all tables. This encoding
uses only the source bits.
"""
function binary_tables_qubo(sizes, tables)
    counts = collect(Int, sizes)
    rows = collect(tables)
    for (; scope, allowed) in rows
        scope isa NTuple{2, Int} && all(i -> checkbounds(Bool, counts, i), scope) ||
            throw(ArgumentError("table scope refers to an unknown variable"))
        allowed isa AbstractMatrix{Bool} ||
            throw(ArgumentError("table mask must be a Boolean matrix"))
        size(allowed) == map(i -> counts[i], scope) ||
            throw(DimensionMismatch("table mask does not match its domain sizes"))
        Base.require_one_based_indexing(allowed)
    end
    (; matrix, offset, variables) = pair_relations_qubo(counts, (), ())
    for (; scope, allowed) in rows
        left, right = variables[scope[1]], variables[scope[2]]
        for column in axes(allowed, 2), row in axes(allowed, 1)
            allowed[row, column] && continue
            i, j = left[row], right[column]
            matrix[i, j] += 1
            matrix[j, i] += 1
        end
    end
    return (; matrix, offset, variables)
end

"""
    forbidden_tables_qubo(sizes, tables; max_auxiliary_bits=typemax(Int), supports=())

Encode a conjunction of finite-domain conflict tables. Each table has a tuple
of one-based variable indices `scope` and an iterable `conflicts` of patterns.
A pattern cell is a one-based domain position or `nothing` for a wildcard.
Conflicting cells for the same variable make a pattern impossible to match.

The dense integer QUBO uses shared one-hot `variables` and one auxiliary bit
per distinct conjunction prefix of length two through arity minus one, after
removing wildcards and agreeing repeated cells. `prefix_bits` maps each prefix
of `(variable, position)` pairs to its bit. Unary and binary patterns use
only source bits. A fully wildcard pattern adds a positive constant.
The energy `bits' * matrix * bits + offset` is nonnegative, with exactly one
zero-energy auxiliary assignment per satisfying source assignment.
Optional support tables use the same format as `finite_tables_qubo`, share the
source bits and add one selector per retained row. Return `nothing` before
allocating the matrix if the combined auxiliary count exceeds
`max_auxiliary_bits`.
"""
function forbidden_tables_qubo(sizes, tables; max_auxiliary_bits::Integer = typemax(Int),
        supports = ())
    max_auxiliary_bits >= 0 || throw(ArgumentError("negative auxiliary bit budget"))
    counts = collect(Int, sizes)
    isempty(counts) && throw(ArgumentError("provide source domain sizes"))
    all(>(0), counts) || throw(ArgumentError("source domain sizes must be positive"))

    patterns = Set{Tuple}()
    for (; scope, conflicts) in tables
        scope isa Tuple && !isempty(scope) &&
            all(i -> i isa Int && checkbounds(Bool, counts, i), scope) ||
            throw(ArgumentError("table scope must refer to at least one known variable"))
        for row in conflicts
            length(row) == length(scope) ||
                throw(DimensionMismatch("conflict pattern does not match its table scope"))
            cells = Dict{Int, Int}()
            consistent = true
            for (variable, value) in zip(scope, row)
                isnothing(value) && continue
                value isa Integer && 1 <= value <= counts[variable] ||
                    throw(ArgumentError("conflict pattern contains an invalid domain position"))
                consistent &= get!(cells, variable, Int(value)) == value
            end
            consistent &&
                push!(patterns, Tuple(sort!([(i, value) for (i, value) in cells])))
        end
    end
    prepared = _prepare_support_tables(counts, supports)
    support_sizes = [length(table.supports) for table in prepared]
    prefix_budget = max_auxiliary_bits - sum(support_sizes; init = 0)
    prefix_budget >= 0 || return nothing
    prefixes = Set{Tuple}()
    for pattern in patterns, width in 2:(length(pattern) - 1)
        push!(prefixes, pattern[1:width])
        length(prefixes) <= prefix_budget || return nothing
    end
    ordered = sort!(collect(prefixes); by = prefix -> (length(prefix), prefix))
    layout = _one_hot_layout(counts, [length(ordered); support_sizes])
    (; matrix, offset, variables, selectors) = layout
    _add_support_tables!(layout, prepared, Iterators.drop(selectors, 1))
    prefix_bits = Dict{Tuple, Int}(zip(ordered, first(selectors)))
    source_bit(cell) = variables[cell[1]][cell[2]]
    for prefix in ordered
        a = length(prefix) == 2 ? source_bit(first(prefix)) :
            prefix_bits[prefix[1:(end - 1)]]
        b, product = source_bit(last(prefix)), prefix_bits[prefix]
        _place_boolean_product!(matrix, a, b, product)
    end
    for pattern in patterns
        if isempty(pattern)
            offset += 1
        elseif length(pattern) == 1
            bit = source_bit(only(pattern))
            matrix[bit, bit] += 1
        else
            a = length(pattern) == 2 ? source_bit(first(pattern)) :
                prefix_bits[pattern[1:(end - 1)]]
            b = source_bit(last(pattern))
            matrix[a, b] += 1
            matrix[b, a] += 1
        end
    end
    return (; matrix, offset, variables, prefix_bits)
end
