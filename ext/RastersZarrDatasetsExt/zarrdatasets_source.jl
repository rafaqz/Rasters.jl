RA.sourcetrait(::ZD.ZarrVariable) = Zarrsource()
RA.sourcetrait(::ZD.ZarrDataset) = Zarrsource()
RA.sourceconstructor(::Zarrsource) = ZD.ZarrDataset

RA.checkfilename(::Zarrsource, filename) =
    isfile(filename) || isdir(filename) || RA._isurl(filename) || RA._filenotfound_error(filename)

function Base.write(filename::AbstractString, source::Zarrsource, raster::RA.AbstractRaster;
    append=false, force=false, kw...
)
    _write_zarr(filename, append, force) do dest
        invoke(write, Tuple{AbstractString,RA.CDMsource,RA.AbstractRaster},
            dest, source, raster; append, force, kw...)
    end
end

function Base.write(filename::AbstractString, source::Zarrsource, stack::RA.AbstractRasterStack;
    append=false, force=false, kw...
)
    _write_zarr(filename, append, force) do dest
        invoke(write, Tuple{AbstractString,RA.CDMsource,RA.AbstractRasterStack},
            dest, source, stack; append, force, kw...)
    end
end

function _write_zarr(write_store, filename, append, force)
    if append || !force || !isdir(filename)
        return write_store(filename)
    end

    # Trailing separators affect both symbolic-link detection and the parent path.
    destination = filename
    while basename(destination) in ("", ".")
        parent = dirname(destination)
        (isempty(parent) || parent == destination) && break
        destination = parent
    end
    islink(destination) && throw(ArgumentError("Cannot overwrite a Zarr store through a symbolic link: $filename"))
    # Confirm this is a Zarr dataset before moving it out of the way.
    close(ZD.ZarrDataset(destination))
    staging = mktempdir(dirname(realpath(destination)); cleanup=false)
    previous = joinpath(staging, "previous")
    replacement = joinpath(staging, "replacement")
    try
        write_store(replacement)
        mv(destination, previous)
        try
            mv(replacement, destination)
        catch
            mv(previous, destination)
            rethrow()
        end
        rm(previous; recursive=true)
    finally
        # Keep the original data available if restoring its path failed.
        ispath(previous) || rm(staging; recursive=true, force=true)
    end
    return filename
end

# In ZarrDatasets, the file is open for reading the values and closed afterwards. 
Base.close(os::RA.OpenStack{Zarrsource}) = nothing

# TODO move this upstream to CommonDataModel.jl and Datasets packages
function RA.missingval(md::RA.Metadata{<:Zarrsource})
    fv = get(md, "_FillValue", nothing)
    mv = get(md, "missing_value", nothing)
    if isnothing(fv)
        if mv isa Vector
            length(mv) > 1 && @warn "'missing_value' $mv has multiple values. Currently we only uses the first."
            return first(mv)
        else
            return mv
        end
    else
        if !isnothing(mv) 
            fv == mv || @warn "Both '_FillValue' $fv and 'missing_value' $mv were found. Currently we only use the first."
        end
        return fv
    end
end
