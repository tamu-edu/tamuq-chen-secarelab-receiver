# Derive an isolated environment by restoring optional-dependency UUID metadata.
# No Pkg.resolve, installation, package-version changes or production writes.
# Run Julia 1.12.6 --project=. R1_prepare_validation_env.jl
using TOML, UUIDs

source_dir = @__DIR__
validation_dir = joinpath(source_dir, "R1_validation_environment")
mkpath(validation_dir)
original = TOML.parsefile(joinpath(source_dir, "Manifest.toml"))
derived = deepcopy(original)
repaired = String[]
for (name, entries) in derived["deps"], entry in entries
    weak = get(entry, "weakdeps", nothing)
    weak isa Vector || continue
    any(!haskey(derived["deps"], w) for w in weak) || continue
    candidates = String[]
    for depot in DEPOT_PATH
        package_root = joinpath(depot, "packages", name)
        isdir(package_root) || continue
        for folder in readdir(package_root; join=true)
            path = joinpath(folder, "Project.toml")
            isfile(path) && push!(candidates, path)
        end
    end
    metadata = nothing
    for path in candidates
        project = TOML.parsefile(path)
        if get(project,"uuid",nothing) == get(entry,"uuid",nothing) &&
           get(project,"version",nothing) == get(entry,"version",nothing)
            metadata = project
            break
        end
    end
    metadata === nothing && error("No matching local source metadata for " * name)
    uuids = get(metadata, "weakdeps", Dict())
    all(haskey(uuids,w) for w in weak) || error("Incomplete weakdep UUIDs for " * name)
    entry["weakdeps"] = Dict(w => uuids[w] for w in weak)
    push!(repaired, name)
end
for (name, entries) in original["deps"], (i, entry) in enumerate(entries)
    for key in ("uuid", "version", "git-tree-sha1")
        get(entry,key,nothing) == get(derived["deps"][name][i],key,nothing) ||
            error("Pinned package identity changed: " * name)
    end
end
cp(joinpath(source_dir,"Project.toml"), joinpath(validation_dir,"Project.toml"); force=true)
open(joinpath(validation_dir,"Manifest.toml"),"w") do io
    TOML.print(io, derived; sorted=true)
end
open(joinpath(validation_dir,"R1_environment_note.md"),"w") do io
    println(io,"# R1 isolated validation environment\n")
    println(io,"Derived from the original Project.toml and Manifest.toml. No packages were resolved or installed. All pinned UUIDs, versions and git-tree hashes were verified unchanged.\n")
    println(io,"Only ambiguous array-form weak dependencies were replaced with explicit UUID tables read from matching locally installed package Project.toml files. Owners: ", join(sort(repaired),", "), ".\n")
    println(io,"The production environment was not modified. Reproduce this metadata repair with R1_prepare_validation_env.jl before running checks from this directory using --project=.")
end
println("Weakdep metadata repaired in isolated copy: ", join(sort(repaired),", "))
println("All pinned UUIDs, versions and git-tree hashes preserved.")
