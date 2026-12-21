using PerfChecker

function catalog()
    specs = PerfChecker.ScenarioSpec[]
    for mode in ("one_hot", "domain_wall"),
        operation in ("encode", "decode", "encode!", "decode!")

        push!(specs,
            PerfChecker.ScenarioSpec("qubo-$(replace(operation, "!" => "-reuse"))-$mode";
                source = joinpath(@__DIR__, "workloads.jl"), factory = "EncodingWorkloads.make_case",
                requirements = ["QUBOConstraints"], repeatable = true,
                parameters = Dict("operation" => operation, "mode" => mode),
                collectors = [:benchmark, :chairmark, :profile_alloc]))
    end
    return PerfChecker.ScenarioCatalog(@__DIR__, specs)
end

if abspath(PROGRAM_FILE) == @__FILE__
    PerfChecker.foreach_scenario_run(catalog();
        project = @__DIR__, reports = joinpath(@__DIR__, "reports")) do bundle
        println(bundle.manifest["qualification"])
        PerfChecker.bundle_passed(bundle) || error("Encoding scenario did not qualify")
    end
end
