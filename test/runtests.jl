using SophiaJL
using Test


@testset "SophiaJL.jl" begin
    # Write your tests here.
    include("test_data.jl")
    include("test_types.jl")
    include("test_math.jl")
    include("test_crossection.jl")
    include("test_sampling.jl")
    include("test_decays.jl")
end
