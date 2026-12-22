using Documenter
using QUBOConstraints

makedocs(;
    modules = [QUBOConstraints],
    sitename = "QUBOConstraints.jl",
    remotes = nothing,
    checkdocs = :exports,
    format = Documenter.HTML(; prettyurls = false, edit_link = nothing, repolink = nothing),
    pages = ["Getting started" => "index.md", "Performance" => "performance.md",
        "API reference" => "api.md"]
)
