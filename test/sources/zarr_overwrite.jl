using Rasters, Test, ZarrDatasets

@testset "Overwrite a Zarr store" begin
    mktempdir() do dir
        path = joinpath(dir, "output.zarr")
        dimensions = (X(1:2), Y(1:2))
        original = Raster(reshape(collect(1:4), 2, 2), dimensions; name=:signal)
        replacement = Raster(reshape(collect(5:8), 2, 2), dimensions; name=:signal)

        @test write(path, original) == path
        @test_throws ArgumentError write(path, replacement)
        @test Array(Raster(path)) == Array(original)

        unsupported = Raster(complex.(Array(replacement)), dimensions; name=:signal)
        @test_throws ArgumentError write(path, unsupported; force=true)
        @test Array(Raster(path)) == Array(original)
        @test readdir(dir) == ["output.zarr"]

        @test write(path, replacement; force=true) == path
        @test Array(Raster(path)) == Array(replacement)
        @test readdir(dir) == ["output.zarr"]

        unrelated = mkdir(joinpath(dir, "unrelated.zarr"))
        keep = joinpath(unrelated, "keep.txt")
        write(keep, "unrelated data")
        @test_throws Exception write(unrelated, replacement; force=true)
        @test read(keep, String) == "unrelated data"

        stack_path = joinpath(dir, "stack.zarr")
        @test write(stack_path, RasterStack((signal=original,))) == stack_path
        @test write(stack_path, RasterStack((signal=replacement,)); force=true) == stack_path
        @test Array(RasterStack(stack_path).signal) == Array(replacement)
    end
end
