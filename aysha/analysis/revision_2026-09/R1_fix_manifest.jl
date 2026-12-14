# R1_fix_manifest.jl
#
# Diagnoses and repairs the unresolvable weak dependencies in the pinned Julia
# environment (finding F6 of R1_v10_corrections.md).
#
# NON-DESTRUCTIVE. Project.toml and Manifest.toml in the source directory are
# read and never written. The resolve happens on a copy in a temporary
# directory, and the only file written next to this script is the report.
#
#   julia --project=. R1_fix_manifest.jl [source_dir]
#
# source_dir defaults to the directory holding this script.

using Pkg, TOML, Dates

const SRC    = length(ARGS) >= 1 ? abspath(ARGS[1]) : @__DIR__
const REPORT = joinpath(@__DIR__, "R1_manifest_check_report.txt")
const io     = IOBuffer()

say(args...) = (println(args...); println(io, args...); flush(stdout))

say("R1 manifest check, ", Dates.now())
say("julia ", VERSION)
say("source ", SRC)
say("depot  ", DEPOT_PATH[1])
say("")

# ---------------------------------------------------------------- before state
manifest_path = joinpath(SRC, "Manifest.toml")
project_path  = joinpath(SRC, "Project.toml")
isfile(manifest_path) || error("no Manifest.toml in $SRC")

before = TOML.parsefile(manifest_path)
before_deps = get(before, "deps", Dict{String,Any}())
before_ver = Dict(name => get(first(entries), "version", "stdlib")
                  for (name, entries) in before_deps)

say("pinned packages: ", length(before_deps))
say("project_hash present: ", haskey(before, "project_hash"))

# a weak dependency named by a package but absent from the manifest is what
# Pkg cannot resolve to a UUID, and what makes PythonCall reject the manifest
unresolved = Tuple{String,String}[]
for (name, entries) in before_deps, entry in entries
    for w in get(entry, "weakdeps", String[])
        haskey(before_deps, w) || push!(unresolved, (name, w))
    end
end
if isempty(unresolved)
    say("unresolvable weak dependencies: none")
else
    say("unresolvable weak dependencies:")
    for (owner, w) in unresolved
        say("    ", owner, " -> ", w)
    end
end
say("")

# ------------------------------------------------------------------- resolve
scratch = mktempdir()
cp(project_path,  joinpath(scratch, "Project.toml"))
cp(manifest_path, joinpath(scratch, "Manifest.toml"))
say("resolving a copy in ", scratch)

Pkg.activate(scratch; io = devnull)
offline_ok = true
try
    Pkg.offline(true)
    Pkg.resolve(; io = devnull)
    say("resolve succeeded offline, using only packages already in the depot")
catch err
    offline_ok = false
    say("offline resolve failed: ", sprint(showerror, err)[1:min(end, 300)])
    say("retrying with the registry online")
    try
        Pkg.offline(false)
        Pkg.resolve(; io = devnull)
        say("resolve succeeded online")
    catch err2
        say("ONLINE RESOLVE ALSO FAILED: ", sprint(showerror, err2)[1:min(end, 600)])
        say("stop here and send this report back")
        write(REPORT, String(take!(io)))
        if !isinteractive(); exit(1); end
    end
end

try
    Pkg.instantiate(; io = devnull)
    say("instantiate succeeded")
catch err
    say("instantiate failed: ", sprint(showerror, err)[1:min(end, 400)])
end
say("")

# ---------------------------------------------------------------- what moved
after = TOML.parsefile(joinpath(scratch, "Manifest.toml"))
after_deps = get(after, "deps", Dict{String,Any}())
after_ver = Dict(name => get(first(entries), "version", "stdlib")
                 for (name, entries) in after_deps)

added   = sort(collect(setdiff(keys(after_ver), keys(before_ver))))
removed = sort(collect(setdiff(keys(before_ver), keys(after_ver))))
changed = sort([n for n in intersect(keys(before_ver), keys(after_ver))
                if before_ver[n] != after_ver[n]])

say("packages before / after: ", length(before_ver), " / ", length(after_ver))
say("project_hash after: ", haskey(after, "project_hash"))
say("")
say("ADDED (", length(added), "):")
for n in added; say("    ", n, " ", after_ver[n]); end
say("CHANGED VERSION (", length(changed), "):")
for n in changed; say("    ", n, " ", before_ver[n], " -> ", after_ver[n]); end
say("REMOVED (", length(removed), "):")
for n in removed; say("    ", n, " ", before_ver[n]); end
say("")
if isempty(changed) && isempty(removed)
    say("VERDICT: no pinned version moved. The repaired manifest is safe to copy back.")
else
    say("VERDICT: pinned versions moved. Read the CHANGED list before copying back,")
    say("         because the archived run was produced with the former versions.")
end
say("")

# ------------------------------------------------------- does plotting load now
say("loading PythonPlot against the repaired environment")
try
    @eval using PythonPlot
    say("PythonPlot LOADED, so make_figures.jl can run")
catch err
    say("PythonPlot STILL FAILS: ", sprint(showerror, err)[1:min(end, 600)])
end
say("")
say("repaired manifest left at ", joinpath(scratch, "Manifest.toml"))
say("nothing in ", SRC, " was modified")
say("copy it over Manifest.toml only after reading the VERDICT above")

write(REPORT, String(take!(io)))
println("\nreport written to ", REPORT)
