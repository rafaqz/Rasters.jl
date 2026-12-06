## Dimensional operations

Rasters re-exports [DimensionalData.jl](https://rafaqz.github.io/DimensionalData.jl/stable/)
selectors and dimension types, so you can subset and reduce a raster by named
dimensions. See DimensionalData's guides for [selectors](https://rafaqz.github.io/DimensionalData.jl/stable/selectors)
and [groupby](https://rafaqz.github.io/DimensionalData.jl/stable/groupby), and
its [API reference](https://rafaqz.github.io/DimensionalData.jl/stable/api/reference)
for metadata and object changes such as `set`. Rasters adds spatial methods
such as [`crop`](@ref), which work with the same X and Y lookups.

For example, select the first two time steps by their coordinate values, take
their mean, and crop the resulting spatial raster to a smaller extent.

````@example dimensional_operations
using Rasters, Statistics

observations = Raster(reshape(1:36, 4, 3, 3), (X(10:13), Y(20:22), Ti(2000:2002)));
subset = observations[Ti=Between(2000, 2001)];
average = dropdims(mean(subset; dims=Ti); dims=Ti);
crop(average; to=(X(11:12), Y(20:21)))
````

## Point, polygon and table operations
   
| Methods                   | Description                                                                  |
| :------------------------ | :--------------------------------------------------------------------------- |
| [`rasterize`](@ref)       | rasterize points and geometries.                                             |
| [`extract`](@ref)         | extract values from points or geometries.                                    |
| [`zonal`](@ref)           | calculate zonal statistics for an object masked by geometries.               |    
    
## Methods that change the resolution or extent of an object

Click through to the function documentation for more in-depth descriptions and examples.
   
| Methods                   | Description                                                                  |
| :------------------------ | :--------------------------------------------------------------------------- |
| [`aggregate`](@ref)       | aggregate data by the same or different amounts for each axis.               |
| [`disaggregate`](@ref)    | similarly disaggregate data.                                                 |
| [`mosaic`](@ref)          | join rasters covering different extents into a single array or file.         |
| [`crop`](@ref)            | shrink objects to specific dimension sizes or the extent of another object.  |
| [`extend`](@ref)          | extend objects to specific dimension sizes or the extent of another object.  |
| [`trim`](@ref)            | trims areas of missing values for arrays and across stack layers.            |
| [`resample`](@ref)        | resample data to a different size and projection, or snap to another object. |
| [`warp`](@ref)            | use `gdalwarp` on any object, e.g. a multidimensional NetCDF stack.          |
    
    
## Methods that change an objects values
   
| Methods                   | Description                                                                  |
| :------------------------ | :--------------------------------------------------------------------------- |
| [`classify`](@ref)        | classify values into categories.                                             |
| [`mask`](@ref)            | mask an object by a polygon or `Raster` along `X/Y`, or other dimensions.    |
| [`replace_missing`](@ref) | replace all missing values in an object and update `missingval`.             |
   
!!! info
      Note that most regular Julia methods, such as `replace`, work as for a standard
      `Array`. These additional methods are commonly required in GIS applications.
   
## Methods to load, write and modify data sources
   
| Methods                   | Description                                                             |
| :------------------------ | :---------------------------------------------------------------------- |
| [`modify`](@ref)          | replace the data in objects. Useful to e.g. move objects to/from a GPU. |
| [`read`](@ref)            | read data to memory if it is on disk.                                   |
| [`read!`](@ref)           | read data to predefined memory.                                         |
| [`open`](@ref)            | open the underlying data for manually reading or writing.               |
| [`write`](@ref)           | write objects to file.                                                  |