using Test
using GSD

const EXAMPLE_GSD = joinpath(@__DIR__, "data", "example.gsd")

@testset "GSD.jl" begin
    include("test_read.jl")
    include("test_write.jl")
    include("test_hoomd.jl")
end
