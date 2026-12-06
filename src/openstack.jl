"""
    OpenStack{X,K}

    OpenStack{X,K}(dataset)

A wrapper for any stack-like opened dataset that can be indexed
with `Symbol` keys to retrieve `AbstractArray` layers.

`OpenStack` is usually hidden from users, wrapped in a regular `RasterStack`
passed as the function argument in `open(stack)` when the stack is
contained in a single file.

`X` is a backend type like `NCDsource`, and `K` is a tuple of `Symbol` keys.
"""
struct OpenStack{X,K,T,DS,M}
    dataset::DS
    mods::M
end
OpenStack{X,K,T}(dataset::DS, mods::M) where {X,K,T,DS,M} =
    OpenStack{X,K,T,DS,M}(dataset, mods)
function Base.open(f::Function, fs::FileStack{S,K,T}) where {S,K,T}
    _open(fs.source, filename(fs); group=fs.group) do ds
        f(OpenStack{S,K,T}(ds, fs.mods))
    end
end

dataset(os::OpenStack) = os.dataset

# OpenStack has `X` and `K` parameter that is not recoverable from fields.
ConstructionBase.constructorof(::Type{<:OpenStack{X,K,T}}) where {X,K,T} = 
    OpenStack{X,K,T} 

DD.data_eltype(::OpenStack{<:Any,<:Any,T}) where T = T

Base.keys(::OpenStack{<:Any,K}) where K = K
# TODO test this, and does it make sense to return an iterator here?
Base.values(os::OpenStack{<:Any,K}) where K = map(k -> os[k], K)
Base.NamedTuple(os::OpenStack{<:Any,K}) where K = NamedTuple{K}(values(os))
Base.map(f, os::OpenStack) = map(f, NamedTuple(os))
# Indexing OpenStack returns memory-backed Raster. 
Base.iterate(os::OpenStack) = iterate(os, 1)
Base.iterate(os::OpenStack, i::Integer) = i > length(os) ? nothing : (os[i], i + 1)
Base.length(os::OpenStack{<:Any,K}) where K = length(K)
function Base.getindex(os::OpenStack{<:Any,K}, key::Symbol) where K
    mods = os.mods
    var = _open(os, key)
    return if mods isa AbstractModifications
        _maybe_modify(var, mods)
    else
        _maybe_modify(var, NamedTuple{K}(mods)[key])
    end
end
