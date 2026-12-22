@testset "Aqua.jl" begin
    import Aqua
    import QUBOConstraints

    # Cold Julia 1.10 workers can spend over 30 seconds finalizing the cache.
    Aqua.test_all(QUBOConstraints; persistent_tasks = (tmax = 180,))
end
