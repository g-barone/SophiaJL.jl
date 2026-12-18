using SophiaJL
using Documenter

DocMeta.setdocmeta!(SophiaJL, :DocTestSetup, :(using SophiaJL); recursive=true)

makedocs(;
    modules=[SophiaJL],
    authors="Gabriel Barone <gbarone@usp.br>",
    sitename="SophiaJL.jl",
    format=Documenter.HTML(;
        canonical="https://g-barone.github.io/SophiaJL.jl",
        edit_link="main",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
        "Migração Fortran para Julia" => "migracao-fortran-julia.md",
    ],
)

deploydocs(;
    repo="github.com/g-barone/SophiaJL.jl",
    devbranch="main",
)
