
# File paths, urls and strings

filter_ext(path, ext::AbstractString) =
    filter(fn -> splitext(fn)[2] == ext, readdir(path; join=true))
filter_ext(path, exts::Union{Tuple,AbstractArray}) =
    filter(fn -> splitext(fn)[2] in exts, readdir(path; join=true))
filter_ext(path, ext::Nothing) = readdir(path; join=true)

_maybe_add_suffix(filename::Nothing, suffix) = nothing
_maybe_add_suffix(filename::Nothing, suffix::Union{Nothing,NoKW}) = nothing
_maybe_add_suffix(filename, suffix::Union{Nothing,NoKW}) = filename
function _maybe_add_suffix(filename, suffix)
    base, ext = splitext(filename)
    if string(suffix) == ""
        filename
    else
        return string(base, "_", suffix, ext)
    end
end

# Modified from IsURL.jl, many thanks to @zlatanvasovic
const WINDOWSREGEX = r"^[a-zA-Z]:[\\]"
const URLREGEX = r"^[a-zA-Z][a-zA-Z\d+\-.]*:"

_isurl(str::AbstractString) = !occursin(WINDOWSREGEX, str) && occursin(URLREGEX, str)

function _maybe_use_type_missingval(A::AbstractRaster{T}, source::Source, missingval=nokw) where T
    if ismissing(Rasters.missingval(A))
        newmissingval = missingval isa NoKW ? _type_missingval(Missings.nonmissingtype(T)) : missingval
        A1 = replace_missing(A, newmissingval)
        @warn "`missing` cant be written with $(SOURCE2SYMBOL[basesource(source)]), missingval for `$(eltype(A1))` of `$newmissingval` used instead"
        return A1
    else
        return A
    end
end

cleankeys(name) = (_cleankey(name),)
cleankeys(keys::Union{NamedTuple,Tuple,AbstractArray}) =
    Tuple(map(_cleankey, keys, ntuple(i -> i, length(keys))))

_cleankey(::Nothing) = throw(ArgumentError("Name is nothing: this should not be reached"))
function _cleankey(name::Union{Symbol,AbstractString,Name,NoName}, i=1)
    if name in (NoName(), Symbol(""), Name(Symbol("")))
        Symbol("layer$i")
    else
        Symbol(name)
    end
end

# We often need to convert the locus and the lookup in the same step,
# as doing it in the wrong order can give errors.
# function convert_locus_lookup(M1::Type{<:Lookup}, L1::Type{<:Locus}, dim::Dimension)
#     _convert(S1, L1, sampling(dim), locus(dim), span(dim), dim)
# end

# _convert(::Type{M1}, ::Type{L1}, lookup::M2, l2::L2, span, dim) where {M1,M2<:M1,L1,L2<:L1} = dim
# _convert(::Type{M1}, ::Type{L1}, lookup::M2, l2::L2, span, dim) where {M1,M2<:M1,L1,L2} = shiftlocus(L1(), dim)
# _convert(::Type{M1}, ::Type{L1}, lookup::M2, l2::L2, span, dim) where {M1,M2<:M1,L1,L2} =
#     _convert_by_locus(M1, L1, lookup, l2, span, dim)

# _convert_by_locus(M1, ::Type{Center}, lookup, l2::Union{Start,End}, span, dim) =
#     _convert_by_lookup(M1, dim)
# _convert_by_locus(M1, L1::Type{Union{Start,End}}, lookup, l2::Center, span, dim) =
#     _convert_by_lookup(M1, L1, dim)
# _convert_by_locus(M1, L1::Type{Start}, lookup, l2::End, span, dim) =
#     convertlookup(M1, shiftlocus(L1, dim))
# _convert_by_locus(M1, L1::Type{End}, lookup, l2::Start, span, dim) =
#     convertlookup(M1, shiftlocus(L1, dim))
# _convert_by_locus(M1, ::Type{L1}, lookup, l2::L2, span, dim) where {L1,L2<:L1} =
#     convertlookup(M1, dim)

# # Projected will have an accurate center point on an equal scale, but Mapped may not.
# # So we always shift the locus while in Projected lookup to avoid errors.
# _convert_by_lookup(::Type{Mapped}, dim) = convertlookup(Mapped, shiftlocus(Center(), dim))
# _convert_by_lookup(::Type{Projected}, dim) = shiftlocus(Center(), convertlookup(Projected, dim))


# Missing values

_missingval_or_missing(x) = _maybe_to_missing(missingval(x))

_maybe_to_missing(::Union{Nothing,NoKW}) = missing
_maybe_to_missing(missingval) = missingval

_writeable_missing(filename::Nothing, T; kw...) = missing
_writeable_missing(filename::AbstractString, T; kw...) = _writeable_missing(T; kw...)
_writeable_missing(::Type{Missing}; verbose=true) = _writeable_missing(UInt8; verbose=true)
function _writeable_missing(T; verbose=true)
    missingval = _type_missingval(T)
    verbose && @info "`missingval` set to $missingval on disk"
    return missingval
end

_type_missingval(::Type{T}) where T = _type_missingval1(Missings.nonmissingtype(T))
@generated function _type_missingval(::Type{NT}) where NT<:NamedTuple{K,T} where {K,T}
    mvs = map(T.parameters) do Tn
        _type_missingval1(Missings.nonmissingtype(Tn))
    end
    return :(NamedTuple{K}($mvs))
end

_type_missingval1(::Type{T}) where T<:Number = typemin(T)
_type_missingval1(::Type{T}) where T<:Unsigned = typemax(T)
_type_missingval1(::Type{T}) where T<:AbstractString = T("")

_fix_missingval(::Type, ::Union{NoKW,Nothing}) = nothing
_fix_missingval(::AbstractArray, ::Nothing) = nothing
_fix_missingval(A::AbstractArray, ::NoKW) = _fix_missingval(A, Rasters.missingval(A))
_fix_missingval(::AbstractArray{T}, missingval) where T = _fix_missingval(T, missingval)
function _fix_missingval(::Type{T}, missingval::M) where {T,M}
    T1 = nonmissingtype(T)
    if missingval isa T
        missingval
    elseif hasmethod(convert, Tuple{Type{T1},M}) && isreal(missingval) && 
            missingval <= typemax(T1) && missingval >= typemin(T1)
        if T1 <: Integer && !isinteger(missingval) 
            nothing
        else
            convert(T, missingval)
        end
    else
        nothing
    end
end


# Extents

function _extent2dims(to::Extents.Extent; 
    size=nokw, res=nokw, crs=nokw, mappedcrs=nokw, sampling=nokw, kw...
)
    sampling = _match_to_extent(to, isnokw(sampling) ? Intervals(Start()) : sampling)
    _extent2dims(to, size, res; crs, mappedcrs, sampling, kw...)
end
_extent2dims(to::Extents.Extent, size::Union{Nothing,NoKW}, res::Union{Nothing,NoKW}; kw...) =
    throw(ArgumentError("Pass either `size` or `res` keywords or a `Tuple` of `Dimension`s for `to`."))
_extent2dims(to::Extents.Extent, size, res; kw...) = _size_and_res_error()
function _extent2dims(to::Extents.Extent, size::Union{Nothing,NoKW}, res; 
    sampling::Tuple, closed=true, kw...
)
    res = _match_to_extent(to, res)
    ranges = map(values(to), res, sampling) do (start, stop), step, samp
        @assert step >= zero(step) "only positive `res` are supported, got $step"
        if samp isa Intervals
            if locus(samp) isa End
                reverse(_extent_range(; start=stop+step, step=-step, stop=start+step))
            else
                r = _extent_range(; start, step, stop)
                if locus(samp) isa Start
                    r
                else # Center
                    r .+ step / 2
                end
            end
        else
            _extent_range(; start, step, stop)
        end
    end
    return _extent2dims(to, ranges; sampling, kw...)
end
function _extent2dims(to::Extents.Extent, size, res::Union{Nothing,NoKW};
    sampling::Tuple, crs, mappedcrs, closed=true, kw...
)
    size = _match_to_extent(to, size)
    ranges = map(values(to), size, sampling) do (start, stop), length, samp
        r1 = _extent_range(; start, stop, length)
        if samp isa Points
            r1
        else
            # We need to buffer extent for a closed interval input so that e.g.
            # The raster will actually contain points of the extent, as raster
            # pixels are closed/open intervals not closed/closed.
            # Its hard to add a very small amount to any fp number and have
            # it propagate through to the final extent. But this setup seems to work.
            # We use the step or r1 to offset the end point of r, the buffer with 10 float
            # steps, which seems to be enough. But it's arbitrary and count be revised.
            nfloatsteps = 10
            step = (stop - start) / length
            if locus(samp) isa End
                start_open = if (closed && start isa AbstractFloat)
                    prevfloat(start + step, nfloatsteps)
                else
                    start + step
                end
                reverse(_extent_range(; start=stop, stop=start_open, length))
            else
                stop_open = if closed && stop isa AbstractFloat
                    nextfloat(stop - step, nfloatsteps)
                else
                    stop - step
                end
                r = _extent_range(; start, stop=stop_open, length)
                if locus(samp) isa Start
                    r
                else # Center
                    r .+ (step / 2)
                end
            end
        end
    end
    return _extent2dims(to, ranges; sampling, crs, mappedcrs)
end
function _extent2dims(::Extents.Extent{K}, ranges; 
    crs, mappedcrs, sampling::Tuple, kw...
) where K
    crs = isnokw(crs) ? nothing : crs 
    mappedcrs = isnokw(mappedcrs) ? nothing : mappedcrs 
    emptydims = map(name2dim, K)
    lookups = map(emptydims, ranges, sampling) do d, range, s
        order = Lookups.orderof(range)
        span = Regular(step(range))
        if d isa SpatialDim && !isnothing(crs)
            Projected(range; sampling=s, order, span, crs, mappedcrs)
        else
            Sampled(range; sampling=s, order, span)
        end
    end
    d = map(rebuild, emptydims, lookups)
    return d
end

function _match_to_extent(::Extents.Extent{K}, x) where K
    if x isa DimTuple 
        map(val, dims(x, map(name2dim, K)))
    elseif x isa NamedTuple 
        values(x[K])
    elseif x isa Tuple 
        x
    else
        map(_ -> x, K)
    end
end

# Geometries

# get geometries from what may be a table with a geometrycolumn or an interable of geometries
# if it has no geometry column and does not iterate valid geometries, error informatively
function _get_geometries(data, ::Nothing)
    # if it's a table, get the geometry column
    geoms = if !(data isa AbstractVector{<:GeoInterface.NamedTuplePoint}) && Tables.istable(data)
        geomcols = GI.geometrycolumns(data)
        isempty(geomcols) && throw(ArgumentError("No geometry columns found in the table"))
        geomcol = first(geomcols)
        !in(geomcol, Tables.columnnames(Tables.columns(data))) &&
            throw(ArgumentError("Expected geometries in the column `$geomcol`, but no such column found."))
        isnothing(geomcol) && throw(ArgumentError("No default `geometrycolumn` for this type, please specify it manually."))
        Tables.getcolumn(Tables.columns(data), geomcol)
    elseif data isa AbstractVector
        data
    else
        trait = GI.trait(data)
        if trait isa GI.AbstractFeatureCollectionTrait
            [GI.geometry(f) for f in GI.getfeature(data)]
        elseif trait isa GI.AbstractGeometryCollectionTrait
            GI.getgeom(data)
        elseif trait isa GI.AbstractFeatureTrait
            GI.geometry(data)
        elseif isnothing(trait)
            collect(data)
        elseif trait isa GI.AbstractGeometryTrait
            # data is already a geometry, so return as-is
            data
        else
            ArgumentError("data has $trait, which is not handled")
        end
    end
    # check if data iterates valid geometries before returning
    _check_geometries(geoms)
    return geoms
end
function _get_geometries(data, geometrycolumn::Symbol)
    Tables.istable(data) || throw(ArgumentError("`geometrycolumn` was specified, but `data` is not a table."))
    geoms = Tables.getcolumn(Tables.columns(data), geometrycolumn)
    _check_geometries(geoms)
    return geoms
end
function _get_geometries(data, geometrycolumn::NTuple{<:Any, <:Symbol})
    Tables.istable(data) || throw(ArgumentError("`geometrycolumn` was specified, but `data` is not a table."))
    cols = Tables.columns(data)
    geomcols = (Tables.getcolumn(cols, col) for col in geometrycolumn)
    points = map(geomcols...) do (row...)
        for r in row
            ismissing(r) && return missing
        end
        return row
    end
    return points
end
function _check_geometries(geoms)
    !isnothing(GI.trait(geoms)) && return
    for g in geoms
        ismissing(g) || !isnothing(GI.geomtrait(g)) || 
            throw(ArgumentError("$g is not a valid GeoInterface.jl geometry"))
    end
    return
end
# to distinguish between objects returned by _get_geometries and other objects
struct IterableOfGeometries end

# Chunking

# NoKW means true
@inline function _chunks_to_tuple(template, dimorder, chunks::Bool)
    if chunks == true
        if template isa AbstractArray && DA.haschunks(template) == DA.Chunked()
            # Get chunks from the template
            DA.max_chunksize(DA.eachchunk(template))
        else
            # Use defaults
            _chunks_to_tuple(template, dimorder, (X(512), Y(512)))
        end
    else
        nothing
    end
end
@inline function _chunks_to_tuple(template, dimorder, chunks::NTuple{N,Integer}) where N
    n = length(dimorder)
    if n < N
        throw(ArgumentError("Length $n tuple needed for `chunks`, got $N"))
    elseif n > N
        (chunks..., ntuple(_ -> 1, Val{n-N}())...)
    else
        chunks
    end
end
@inline function _chunks_to_tuple(template, dimorder, chunks::DimTuple)
    size_one_chunk_axes = map(d -> rebuild(d, 1), otherdims(dimorder, chunks))
    alldims = (chunks..., size_one_chunk_axes...)
    int_chunks = map(val, dims(alldims, dimorder))
    if !isnothing(template)
        if !all(map(>=, size(template), int_chunks))
            @warn "Chunks $int_chunks larger than array size $(size(template)). Using defaults."
            return nothing
        end
    end
    return int_chunks
end
@inline _chunks_to_tuple(template, dimorder, chunks::NamedTuple) =
    _chunks_to_tuple(template, dimorder, DD.kw2dims(chunks))
@inline _chunks_to_tuple(template, dimorder, chunks::Nothing) = nothing
@inline _chunks_to_tuple(template, dims, chunks::NoKW) = nothing

_checkregular(A::AbstractRange) = true
function _checkregular(A::AbstractArray)
    step = stepof(A)
    for i in eachindex(A)[2:end]
        if !(A[i] - A[i-1] ≈ step)
            return false
        end
    end
    return true
end

# A range whith slice-stable elements. 
# Slicing returns a `StableRange` whose values are bit-identical 
# to the parent's at the corresponding index.
#
# This improves cat, mosaic, and Contains etc indexing and doesn't 
# degrade with slicing.
struct StableRange{T<:AbstractFloat} <: AbstractRange{T}
    start::Base.TwicePrecision{T}
    step::Base.TwicePrecision{T}
    len::Int
    offset::Int
end
# Same keyword API as `range`/`StepRangeLen`: any three of `start`, `step`,
# `stop`, `length`. Four (or fewer than three) always errors.
function StableRange(; start=nokw, step=nokw, stop=nokw, length=nokw)
    provided = !isnokw(start) + !isnokw(step) + !isnokw(stop) + !isnokw(length)
    provided == 3 || throw(ArgumentError(
        "StableRange requires exactly three of `start`, `step`, `stop`, `length` (got $provided)"
    ))
    return _stable_range(start, step, stop, length)
end

# start, step, length — canonical builder
function _stable_range(start::Real, step::Real, ::NoKW, length::Integer)
    T = float(promote_type(typeof(start), typeof(step)))
    return _stable_range_impl(T(start), T(step), Int(length))
end
# start, stop, length — match `Base.range`'s TwicePrecision step computation
# exactly, so `StableRange(; start, stop, length)` is bit-identical to
# `range(; start, stop, length)`. Going through `_stable_range_impl` would
# round step to `Float64` first, drifting some elements by a ULP (enough to
# flip touch/no-touch in rasterization on a 250-cell grid).
function _stable_range(start::Real, ::NoKW, stop::Real, length::Integer)
    T = float(promote_type(typeof(start), typeof(stop)))
    n = Int(length)
    start_tp = Base.TwicePrecision{T}(T(start))
    n < 2 && return StableRange{T}(start_tp, Base.TwicePrecision{T}(zero(T)), n, 0)
    step_tp = (Base.TwicePrecision{T}(T(stop)) - start_tp) / (n - 1)
    return StableRange{T}(start_tp, step_tp, n, 0)
end
# start, step, stop — match `Base.range`'s float length rounding
function _stable_range(start::Real, step::Real, stop::Real, ::NoKW)
    T = float(promote_type(typeof(start), typeof(step), typeof(stop)))
    h = T(step)
    iszero(h) && throw(ArgumentError("`step` cannot be zero when `stop` is provided"))
    n = max(0, round(Int, (T(stop) - T(start)) / h) + 1)
    return _stable_range_impl(T(start), h, n)
end
# step, stop, length
function _stable_range(::NoKW, step::Real, stop::Real, length::Integer)
    T = float(promote_type(typeof(step), typeof(stop)))
    n = Int(length)
    return _stable_range_impl(T(stop) - T(step) * (n - 1), T(step), n)
end

# `StableRange` for float endpoints, fall back to `range` for DateTimes/Ints
# (where slice drift isn't a concern and `StableRange` doesn't apply).
function _extent_range(; start=nokw, step=nokw, stop=nokw, length=nokw)
    args = (start, step, stop, length)
    if any(x -> x isa AbstractFloat, args)
        return StableRange(; start, step, stop, length)
    else
        kw = NamedTuple{(:start, :step, :stop, :length)}(args)
        return range(; (k => v for (k, v) in pairs(kw) if !isnokw(v))...)
    end
end

function _stable_range_impl(start::T, step::T, n::Int) where T<:AbstractFloat
    if iszero(step) || n < 2
        return StableRange{T}(
            Base.TwicePrecision{T}(start),
            Base.TwicePrecision{T}(step),
            n, 0,
        )
    end
    headroom = Base.nbitslen(T, n, 1)
    step_hi = Base.truncbits(step, headroom)
    step_lo = step - step_hi
    step_tp = Base.TwicePrecision{T}(step_hi, step_lo)
    start_tp = Base.TwicePrecision{T}(start)
    return StableRange{T}(start_tp, step_tp, n, 0)
end

Base.size(r::StableRange) = (r.len,)
Base.length(r::StableRange) = r.len
Base.step(r::StableRange{T}) where T = T(r.step)
Base.first(r::StableRange) = r[1]
Base.last(r::StableRange) = r[r.len]

@inline function Base.getindex(r::StableRange{T}, i::Int) where T
    @boundscheck checkbounds(r, i)
    T(r.start + (i - 1 + r.offset) * r.step)
end

# `getindex`, `view` and `dotview` all return a `StableRange` so the slice-stable
# invariant survives every slicing path (DimensionalData reindexes untouched
# lookups through `view` when slicing/dropping dims, which would otherwise wrap
# the range in a `SubArray` and break `typeof` equality with `getindex`-sliced
# lookups).
for f in (:getindex, :view, :dotview)
    @eval function Base.$f(r::StableRange{T}, s::AbstractUnitRange{<:Integer}) where T
        @boundscheck checkbounds(r, s)
        StableRange{T}(r.start, r.step, length(s), r.offset + Int(first(s)) - 1)
    end
end

# Default `reverse(::AbstractRange)` for a `StepRangeLen` returns a fresh
# `StepRangeLen` with recomputed `ref` — drops slice stability. Build a fresh
# `StableRange` instead so reversed ranges stay bit-stable under further slicing.
function Base.reverse(r::StableRange{T}) where T
    n = r.len
    n < 2 && return r
    last_tp = r.start + (n - 1 + r.offset) * r.step
    return StableRange{T}(last_tp, -r.step, n, 0)
end

# `Contains`/`Near` go through `searchsortedfirst`/`searchsortedlast`.
# The default `AbstractRange{<:Real}` specialization inverts using
# `first(r)` / `step(r)`, both of which drift on slices. We invert against
# the parent (`T(r.start)`, integer `offset`) so the slice's answer equals
# the parent's answer shifted by `offset` exactly.
function Base.searchsortedfirst(r::StableRange{T}, x::Real) where T
    abs_f = T(r.start)
    h = T(r.step)
    n = r.len
    iszero(h) && return x <= abs_f ? 1 : n + 1
    j = round(Int, (x - abs_f) / h + 1)
    # Verify by evaluating the parent at index j and adjusting one step if
    # needed. This recovers the correct answer when `(x - f) / h` rounds to
    # an integer at a boundary value.
    parent_at_j = T(r.start + (j - 1) * r.step)
    h > 0 ? (parent_at_j < x && (j += 1)) : (parent_at_j > x && (j += 1))
    return clamp(j - r.offset, 1, n + 1)
end

function Base.searchsortedlast(r::StableRange{T}, x::Real) where T
    abs_f = T(r.start)
    h = T(r.step)
    n = r.len
    iszero(h) && return x >= abs_f ? n : 0
    j = round(Int, (x - abs_f) / h + 1)
    parent_at_j = T(r.start + (j - 1) * r.step)
    h > 0 ? (parent_at_j > x && (j -= 1)) : (parent_at_j < x && (j -= 1))
    return clamp(j - r.offset, 0, n)
end

# Range arithmetic. Without these, `AbstractRange{<:Real} ± StableRange` hits
# `-(::AbstractArray, ::AbstractArray)` which broadcasts, dispatches back to
# `broadcasted(::DefaultArrayStyle, -, ::AbstractRange, ::AbstractRange)` at
# `broadcast.jl`, which calls `r1 - r2` — infinite recursion. Combine the
# `start` and `step` as `TwicePrecision` so callers like DimensionalData's
# `_shiftlocus` (which round-trips through `((parent .+ step) .- parent) .* offset`
# before re-adding to `parent`) get the same element values as
# `parent .+ scalar` would give.
_anchored_start(r::StableRange) = r.start + r.offset * r.step
_anchored_start(r::AbstractRange{T}) where T<:AbstractFloat = Base.TwicePrecision{T}(T(first(r)), zero(T))
_step_tp(r::StableRange) = r.step
_step_tp(r::AbstractRange{T}) where T<:AbstractFloat = Base.TwicePrecision{T}(T(step(r)), zero(T))

function _stable_rangeop(op::F, r1, r2) where F
    length(r1) == length(r2) || throw(DimensionMismatch(
        "ranges must be the same length, got $(length(r1)) and $(length(r2))"
    ))
    T = float(promote_type(eltype(r1), eltype(r2)))
    new_start = op(_anchored_start(r1), _anchored_start(r2))
    new_step = op(_step_tp(r1), _step_tp(r2))
    StableRange{T}(new_start, new_step, length(r1), 0)
end
for op in (:+, :-)
    @eval Base.$op(r1::AbstractRange{<:AbstractFloat}, r2::StableRange) = _stable_rangeop($op, r1, r2)
    @eval Base.$op(r1::StableRange, r2::AbstractRange{<:AbstractFloat}) = _stable_rangeop($op, r1, r2)
    @eval Base.$op(r1::StableRange, r2::StableRange) = _stable_rangeop($op, r1, r2)
end

# Scalar broadcasts. `+` and `-` keep `step` unchanged (just shift start);
# `*` and `/` scale both. All preserve `TwicePrecision` on `start` and `step`.
for op in (:+, :-)
    @eval function Base.broadcasted(::Base.Broadcast.DefaultArrayStyle{1}, ::typeof($op), r::StableRange{T}, x::Number) where T
        StableRange{T}(($op)(r.start, T(x)), r.step, r.len, r.offset)
    end
end
function Base.broadcasted(::Base.Broadcast.DefaultArrayStyle{1}, ::typeof(+), x::Number, r::StableRange{T}) where T
    StableRange{T}(T(x) + r.start, r.step, r.len, r.offset)
end
function Base.broadcasted(::Base.Broadcast.DefaultArrayStyle{1}, ::typeof(-), x::Number, r::StableRange{T}) where T
    StableRange{T}(T(x) - r.start, -r.step, r.len, r.offset)
end
function Base.broadcasted(::Base.Broadcast.DefaultArrayStyle{1}, ::typeof(*), r::StableRange{T}, x::Number) where T
    xt = T(x)
    StableRange{T}(r.start * xt, r.step * xt, r.len, r.offset)
end
function Base.broadcasted(::Base.Broadcast.DefaultArrayStyle{1}, ::typeof(*), x::Number, r::StableRange{T}) where T
    xt = T(x)
    StableRange{T}(xt * r.start, xt * r.step, r.len, r.offset)
end
function Base.broadcasted(::Base.Broadcast.DefaultArrayStyle{1}, ::typeof(/), r::StableRange{T}, x::Number) where T
    xt = T(x)
    StableRange{T}(r.start / xt, r.step / xt, r.len, r.offset)
end

# Constructor helpers

function _raw_check(raw, scaled, missingval, verbose)
    if raw
        # Scaled is false if raw is true
        scaled isa Bool && scaled && verbose && @warn "`scaled=true` set to `false` because of `raw=true`"
        # Only missingval of `nothing` has a meaning with `raw=true`,
        # it turns off missingval completely. Other msissingval values are
        # ignored and a warning is thrown unless verbose=false
        if !isnokwornothing(missingval)
            verbose && @warn "`missingval=$missingval` target value is not used because of `raw=true`"
        end
        return false, isnothing(missingval) ? nothing : Rasters.missingval
    else
        # Otherwise scaled is true and missingval is unchanged
        scaled = isnokw(scaled) ? true : scaled
        return scaled, missingval 
    end
end

function _maybe_drop_single_band(x, dropband::Bool, lazy::Bool)
    dropband || return x
    if hasdim(x, Band()) && size(x, Band()) < 2
         if lazy
             return view(x, Band(1)) # TODO fix dropdims in DiskArrays
         else
             return dropdims(x; dims=Band())
         end
    else
         return x
    end
end


# Memory

function _checkobjmem(obj)
    f = bytes -> """
        required memory $(bytes) is greater than system memory $(Sys.free_memory()).
        Use `lazy=true` if you are loading dataset, and only call `read` on a subset after `view`.
        """
    _checkobjmem(f, obj)
end
_checkobjmem(f, obj) = _checkmem(f, _sizeof(obj))

# macOS `Sys.free_memory` counts only free pages, ignoring reclaimable inactive/purgeable/compressed memory
_checkmem(f, bytes::Int) = (Sys.isapple() ? Sys.total_memory() : Sys.free_memory()) > bytes || _no_memory_error(f, bytes)

function _sizeof(A::AbstractArray{T}) where T 
    if isbits(T)
        sizeof(T) * prod(size(A))
    else
        # We just guess the size if not isbits. Probably an underestimate.
        sizeof(Int) * prod(size(A))
    end
end
_sizeof(st::AbstractRasterStack) = sum(_sizeof, layers(st))
_sizeof(s::AbstractRasterSeries) =
    length(s) == 0 ? 0 : _sizeof(first(s)) * prod(size(s))

function _no_memory_error(f, bytes)
    msg = f(bytes) * """
    If you beleive this is not correct, pass the keyword `checkmem=false` or set `Rasters.checkmem!(false)`
    and try again. These options may crash your system if the file is actually larger than memory.
    """
    return error(msg)
end


# Lookups

function _as_intervals(ds::Tuple)
    # Rasterization only makes sense on Sampled Intervals
    interval_dims = map(dims(ds, DEFAULT_POINT_ORDER)) do d
        l = parent(d)
        interval_l = rebuild(l; sampling=Intervals(locus(l)))
        _check_intervals_bounds(d, interval_l)
        rebuild(d, interval_l)
    end
    return setdims(ds, interval_dims)
end

# An `Irregular` lookup with undefined bounds cannot be treated as `Intervals`:
# there is no way to know where each pixel starts and stops, so selectors like
# `Touches` compare against `nothing` bounds and fail with an opaque `MethodError`.
# This happens when a `Raster` is built from a plain `Vector` of coordinates rather
# than an `AbstractRange`, so point out the likely cause and fix.
_check_intervals_bounds(d::Dimension, l::Lookup) = nothing
function _check_intervals_bounds(d::Dimension, l::AbstractSampled)
    if span(l) isa Irregular && any(isnothing, bounds(l))
        throw(ArgumentError(
            "Cannot rasterize to the $(name(d)) dimension: its lookup is `Irregular` " *
            "with undefined bounds, so pixel intervals cannot be determined. This usually " *
            "means the `Raster` was built from a plain `Vector` of coordinates. Use an " *
            "`AbstractRange` (e.g. `range(first, last; length)` or `first:step:last`) so the " *
            "lookup is `Regular`, or set an `Irregular` span with explicit `bounds`."
        ))
    end
    return nothing
end

nolookup_to_sampled(A) = rebuild(A; dims=nolookup_to_sampled(dims(A)))
nolookup_to_sampled(dims::DimTuple) = map(nolookup_to_sampled, dims)
nolookup_to_sampled(d::Dimension) =
    lookup(d) isa NoLookup ? set(d, Sampled(; sampling=Points())) : d


# Metadata

# Create a standardised Metadata object of source T, containing a `Dict{String,Any}`
_metadatadict(s::Source, p1::Pair, pairs::Pair...) =
    _metadatadict(s, (p1, pairs...))
_metadatadict(::S) where S<:Source = Metadata{S}(Dict{String,Any}())
function _metadatadict(::S, pairs) where S<:Source
    dict = Dict{String,Any}()
    for (k, v) in pairs
        dict[String(k)] = v
    end
    return Metadata{S}(dict)
end


# Other

_progress(args...; kw...) = ProgressMeter.Progress(args...; dt=0.1, color=:blue, barlen=50, kw...)

# Function barrier for splatted vector broadcast
@noinline _do_broadcast!(f, x, args...) = broadcast!(f, x, args...)
@noinline _do_broadcast!(f, x) = x # for n = 1 - f should be something like + or |

# Run `f` threaded or not, w
function _run(f, range::OrdinalRange, threaded::Bool, progress::Bool, desc::String)
    p = progress ? _progress(length(range); desc) : nothing
    if threaded
        Threads.@threads for i in range
            f(i)
            isnothing(p) || ProgressMeter.next!(p)
        end
    else
        for i in range
            f(i)
            isnothing(p) || ProgressMeter.next!(p)
        end
    end
end

# utils for threading
function with_resource(f::F, resource::Channel{T}) where {F, T}
    x = take!(resource) # obtain shared resource
    try
        f(x) # do your work
    finally
        put!(resource, x) # put resource back
    end
end
with_resource(f, a) = f(a)

function _maybe_channel(x::T, threaded, n) where T
    if threaded
        ch = Channel{T}(n)
        for i in 1:n
            put!(ch, deepcopy(x))
        end
        ch
    else
        x
    end
end

_unwrap(::Val{X}) where X = X
_unwrap(x) = x

# Map filename suffix over a stack
function mapargs(f, st::AbstractRasterStack, args...; kw...)
    layers = map(values(st), args...) do A, mappedargs...
        f(A, mappedargs...; kw...)
    end
    return DD.rebuild_from_arrays(st, Tuple(layers))
end

_without_mapped_crs(f, x) = _without_mapped_crs(f, x, mappedcrs(x))
_without_mapped_crs(f, x, ::Nothing) = f(x)
function _without_mapped_crs(f, dims::DimTuple, mappedcrs::GeoFormat)
    dims1 = setmappedcrs(dims, nothing)
    x = f(dims1)
    if x isa DimTuple
        x = setmappedcrs(x, mappedcrs)
    end
    return x
end
function _without_mapped_crs(f, A::AbstractRaster, mappedcrs::GeoFormat)
    A = setmappedcrs(A, nothing)
    x = f(A)
    return if x isa AbstractRaster
        setmappedcrs(x, mappedcrs)
    else
        x
    end
end
function _without_mapped_crs(f, st::AbstractRasterStack, mappedcrs::GeoFormat)
    st1 = maplayers(A -> setmappedcrs(A, nothing), st)
    x = f(st1)
    return if x isa AbstractRasterStack
        setmappedcrs(x, mappedcrs)
    else
        x
    end
end


# Warnings and erros

_maybe_warn_replace_missing(replace_missing::NoKW) = nothing
function _maybe_warn_replace_missing(replace_missing)
    @warn """
    `replace_missing` keyword no longer used. Rasters now automatically replaces `missingval` with `missing`. 
    Set `missingval=Rasters.missingval`, to keep the internal missing value, or to replace with some value besides 
    `missing` use e.g. `missingval=Rasters.missingval => NaN` for `NaN`. 
    """
end

@noinline _warn_disk() = @warn "Disk-based objects may be very slow here. User `read` first."

_filenotfound_error(filename) = throw(ArgumentError("file \"$filename\" not found"))

_size_and_res_error() = throw(ArgumentError("Both `size` and `res` keywords are passed, but only one can be used"))

_no_crs_error() = throw(ArgumentError("The provided object does not have a CRS. Use `setcrs` to set one."))


# Rows for extraction etc

# _rowtype returns the complete NamedTuple type for a point row
# This code is entirely for types stability and performance.
# It is used in extract and Rasters.sample
_names(A::AbstractRaster) = (Symbol(name(A)),)
_names(A::AbstractRasterStack) = keys(A)

using DimensionalData.Lookups: _True, _False

_booltype(::_True) = _True()
_booltype(::_False) = _False()
_booltype(x) = x ? _True() : _False()

istrue(::_True) = true
istrue(::_False) = false
istrue(::Type{_True}) = true
istrue(::Type{_False}) = false

# skipinvalid: can G and I be missing. skipmissing: can nametypes be missing
_rowtype(x, g, args...; kw...) = _rowtype(x, typeof(g), args...; kw...)
function _rowtype(
    x, ::Type{G}, i::Type{I} = typeof(size(x)); 
    id=_False(), geometry, index, skipmissing, skipinvalid=skipmissing, names, kw...
) where {G, I}
    _G = istrue(skipinvalid) ? nonmissingtype(G) : G
    _I = istrue(skipinvalid) ? I : Union{Missing, I}
    keys = _rowkeys(id, geometry, index, names)
    types = _rowtypes(x, _G, _I, id, geometry, index, skipmissing, skipinvalid, names)
    NamedTuple{keys,types}
end

@generated function _rowtypes(
    x, ::Type{G}, ::Type{I}, id, geometry, index, skipmissing, skipinvalid, names::NamedTuple{Names}
) where {G,I,Names}
    ts = Expr(:tuple)
    istrue(id) && push!(ts.args, Int)
    if istrue(skipmissing)
        istrue(geometry) && push!(ts.args, G)
        istrue(index) && push!(ts.args, I)
    else
        istrue(geometry) && push!(ts.args, Union{Missing,G})
        istrue(index) && push!(ts.args, Union{Missing,I})
    end
    :(Tuple{$ts...,_nametypes(x, names, skipmissing, skipinvalid)...})
end

@inline _nametypes(::Raster{T}, ::NamedTuple{Names}, sm::_True, si=sm) where {T,Names} = 
    (nonmissingtype(T),)
@inline _nametypes(::Raster{T}, ::NamedTuple{Names}, sm::_False, si::_False = sm) where {T,Names} = 
    (Union{Missing,T},)
@inline _nametypes(::Raster{T}, ::NamedTuple{Names}, sm::_False, si::_True) where {T,Names} = 
    (T,)
# This only compiles away when generated
@generated function _nametypes(
    ::RasterStack{<:Any,T}, ::NamedTuple{PropNames}, skipmissing::_True, skipinvalid
) where {T<:NamedTuple{StackNames,Types},PropNames} where {StackNames,Types}
    nt = NamedTuple{StackNames}(map(nonmissingtype, Types.parameters))
    return values(nt[PropNames])
end
@generated function _nametypes(
    ::RasterStack{<:Any,T}, ::NamedTuple{PropNames}, skipmissing::_False, skipinvalid::_False
) where {T<:NamedTuple{StackNames,Types},PropNames} where {StackNames,Types}
    nt = NamedTuple{StackNames}(map(T -> Union{Missing,T}, Types.parameters))
    return values(nt[PropNames])
end
@generated function _nametypes(
    ::RasterStack{<:Any,T}, ::NamedTuple{PropNames}, skipmissing::_False, skipinvalid::_True
) where {T<:NamedTuple{StackNames,Types},PropNames} where {StackNames,Types}
    nt = NamedTuple{StackNames}(Types.parameters)
    return values(nt[PropNames])
end

_rowkeys(id::_True, geometry::_False, index::_False, names::NamedTuple{Names}) where Names = (:id, Names...)
_rowkeys(id::_True, geometry::_True, index::_False, names::NamedTuple{Names}) where Names = (:id, :geometry, Names...)
_rowkeys(id::_True, geometry::_True, index::_True, names::NamedTuple{Names}) where Names = (:id, :geometry, :index, Names...)
_rowkeys(id::_True, geometry::_False, index::_True, names::NamedTuple{Names}) where Names = (:id, :index, Names...)
_rowkeys(id::_False, geometry::_False, index::_False, names::NamedTuple{Names}) where Names = Names
_rowkeys(id::_False, geometry::_True, index::_False, names::NamedTuple{Names}) where Names = (:geometry, Names...)
_rowkeys(id::_False, geometry::_True, index::_True, names::NamedTuple{Names}) where Names = (:geometry, :index, Names...)
_rowkeys(id::_False, geometry::_False, index::_True, names::NamedTuple{Names}) where Names = (:index, Names...)

_stack_nt(::NamedTuple{K}, x) where K = NamedTuple{K}(map(_ -> x, K))
_stack_nt(::RasterStack{<:Any,T}, x) where T = _stack_nt(T, x)
_stack_nt(::Type{T}, x::NamedTuple{K}) where {K,T<:NamedTuple{K}} = x
_stack_nt(::Type{T}, x::NamedTuple{K1}) where {K1,T<:NamedTuple{K2}} where K2 =
    throw(ArgumentError("stack keys $K1 do not match misssingval keys $K2"))
_stack_nt(::Type{T}, x) where T<:NamedTuple{K} where K =
    NamedTuple{K}(map(_ -> x, K))

@generated function _types(::Type{<:NamedTuple{K,T}}) where {K,T}
    Tuple(T.parameters)
end
