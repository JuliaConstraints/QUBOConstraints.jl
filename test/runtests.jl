using Test
using TestItemRunner
using TestItems

@testset "Package tests: QUBOConstraints" begin
    include("Aqua.jl")
    include("TestItemRunner.jl")
    include("qubo.jl")
end
