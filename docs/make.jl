# Run `julia --project=docs docs/make.jl` from the top directory to execute this script.
# Run `julia --project=docs docs/serve.jl` to build and serve the docs locally.

# Pretty-print the current time
using Dates
println("\n")
@info """Building docs starting at $(Dates.format(Dates.now(), "HH:MM:SS"))."""

start = time()  # We'll display the total after everything has finished

using Scri
using Documenter
using DocumenterCitations
using DocumenterCodeBlocks
using DocumenterInterLinks
using Revise

# When run via `docs/serve.jl`, this ensures that any changes in the docstrings are picked
# up without needing to restart the server.
Revise.revise()

include("local_notes.jl")

bibliography = CitationBibliography(
    joinpath(@__DIR__, "src", "references.bib"); style=:numeric
)

# Add ability to link to other packages' docs.  The keys are the names of packages used in
# external references by this package's docs, and the values are the base URLs of the
# documentation for those packages.  Use these as, e.g., [`Quaternionic.rotor`](@extref).
links = InterLinks(
    "Quaternionic" => "https://moble.github.io/Quaternionic.jl/stable/",
    "SphericalFunctions" => "https://moble.github.io/SphericalFunctions.jl/stable/",
    "DoubleFloats" => "https://juliamath.github.io/DoubleFloats.jl/stable/",
    "Julia" => "https://docs.julialang.org/en/v1/",
)

# Highlight Julia code at build time, number the lines (continuing the count from block to
# block on each page), and link identifiers in code to their docstrings, with hover
# tooltips showing each target's signature and first sentence.
codeblocks = CodeBlocks(; line_counter=:continue)

# Add titles of sections and overrides page titles
const titles = Dict(
    "10-Usage" => "Usage",
    "20-Conventions" => "Conventions",
    "30-BMS" => "BMS Transformations",
    "40-Details" => "Implementation Details",
    "91-developer.md" => "Developer docs",
    "99-local_notes" => "Local Notes",
)

function recursively_list_pages(folder; path_prefix="")
    pages_list = Any[]
    for file ∈ readdir(folder)
        if file == "index.md"
            # We add index.md separately to make sure it is the first in the list
            continue
        end
        # this is the relative path according to our prefix, not @__DIR__, i.e., relative to `src`
        relpath = joinpath(path_prefix, file)
        # full path of the file
        fullpath = joinpath(folder, file)

        if isdir(fullpath)
            # If this is a folder, enter the recursion case
            subsection = recursively_list_pages(fullpath; path_prefix=relpath)

            # Ignore empty folders
            if length(subsection) > 0
                title = if haskey(titles, relpath)
                    titles[relpath]
                else
                    @error "Bad usage: '$relpath' does not have a title set. Fix in 'docs/make.jl'"
                    relpath
                end
                push!(pages_list, title => subsection)
            end

            continue
        end

        if splitext(file)[2] != ".md" # non .md files are ignored
            continue
        elseif haskey(titles, relpath) # case 'title => path'
            push!(pages_list, titles[relpath] => relpath)
        else # case 'title'
            push!(pages_list, relpath)
        end
    end

    return pages_list
end

function list_pages()
    root_dir = joinpath(@__DIR__, "src")
    pages_list = recursively_list_pages(root_dir)

    return ["index.md"; pages_list]
end

makedocs(;
    modules=[Scri],
    authors="Michael Boyle <michael.oliver.boyle@gmail.com>",
    # repo="https://github.com/moble/Scri.jl/blob/{commit}{path}#{line}",
    repo=Documenter.Remotes.GitHub("moble", "Scri.jl"),
    sitename="Scri.jl",
    format=Documenter.HTML(;
        prettyurls=(!("local" in ARGS)),  # Use clean URLs, unless built as a "local" build
        edit_link="main",  # Link out to "main" branch on github
        canonical="https://moble.github.io/Scri.jl",
        assets=String["assets/citations.css", "assets/custom.css"],
        size_threshold_ignore=["50-api.md"],  # the API page is deliberately one long page
        size_threshold=400 * 2^10, # 400 KiB
        size_threshold_warn=200 * 2^10, # 200 KiB
        search_size_threshold_warn=1 * 2^20, # 1 MiB
    ),
    remotes=notes_remotes,
    pages=[list_pages()..., notes_pages...],
    plugins=[bibliography, links, codeblocks],
)

if get(ENV, "CI", "false") == "true"
    deploydocs(; repo="github.com/moble/Scri.jl", devbranch="main", push_preview=true)
else
    @info "Skipping docs deployment because CI environment variable is not set."
end

println("Docs built in ", time() - start, " seconds.\n")
