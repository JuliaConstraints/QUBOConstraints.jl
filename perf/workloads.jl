module EncodingWorkloads

using QUBOConstraints

function fixture(mode)
    values = repeat(collect(0:15), 4)
    reference = if mode == :one_hot
        [Int(i == x) for x in values for i in 0:15]
    else
        [Int(i <= x) for x in values for i in 1:15]
    end
    return (; values, reference, bits = similar(reference), decoded = similar(values))
end

encode(ctx, ::Val{M}) where {M} = binarize(ctx.values, 16; binarization = M)
decode(ctx, ::Val{M}) where {M} = debinarize(ctx.reference, 16; binarization = M)

function make_case(params)
    operation = params["operation"]
    mode = Symbol(params["mode"])
    mode in (:one_hot, :domain_wall) || throw(ArgumentError("Unknown encoding"))
    operation in ("encode", "decode", "encode!", "decode!") ||
        throw(ArgumentError("Unknown operation"))
    return _case(Val(mode), startswith(operation, "encode"), endswith(operation, "!"))
end

function _case(::Val{M}, encoding, reuse) where {M}
    operation = if reuse
        encoding ? ctx -> binarize!(ctx.bits, ctx.values, 16; binarization = M) :
        ctx -> debinarize!(ctx.decoded, ctx.reference, 16; binarization = M)
    else
        encoding ? ctx -> encode(ctx, Val(M)) : ctx -> decode(ctx, Val(M))
    end
    return (; prepare = () -> fixture(M),
        operation,
        verify = (ctx, result) -> result == (encoding ? ctx.reference : ctx.values))
end

end
