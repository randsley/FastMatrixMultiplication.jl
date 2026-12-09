# Markdown tables for docs/src/performance.md from the CSV written by performance.jl.
#
#   julia --project=benchmark benchmark/report.jl [path.csv ...]
#
# With no arguments, every benchmark/results/*.csv (one per machine).
using Printf

const DIR = joinpath(@__DIR__, "results")
const CSVS = isempty(ARGS) ? filter(endswith(".csv"), readdir(DIR; join = true)) : ARGS

function readcsv(path)
    lines = readlines(path)
    header = split(lines[1], ',')
    rows = Dict{String,String}[]
    for l in lines[2:end]
        # Quoted method names contain no commas, so a plain split is enough.
        push!(rows, Dict(zip(header, replace.(split(l, ','), "\"" => ""))))
    end
    return rows
end

for CSV in CSVS
info = splitext(CSV)[1] * ".txt"
println("\n## ", splitext(basename(CSV))[1])
isfile(info) && (println(); foreach(l -> println("- ", l), readlines(info)))
rows = readcsv(CSV)
groups = unique((r["julia"], r["blas"], r["threads"], r["type"]) for r in rows)
methods = unique(r["method"] for r in rows if r["method"] != "mul!")
# Ratios are recomputed from the times, against the `mul!` row of the same group and size,
# so that configurations timed in separate processes (benchmark/bigfloat.sh) compare too.
BASE = Dict((r["julia"], r["blas"], r["threads"], r["type"], r["N"]) => parse(Float64, r["time"])
                  for r in rows if r["method"] == "mul!")
ratio(r) = parse(Float64, r["time"]) / BASE[(r["julia"], r["blas"], r["threads"], r["type"], r["N"])]

for (jl, blas, threads, T) in groups
    g = filter(r -> (r["julia"], r["blas"], r["threads"], r["type"]) == (jl, blas, threads, T), rows)
    Ns = sort(unique(parse(Int, r["N"]) for r in g))
    println("\n### ", T, ", ", threads, " BLAS thread", threads == "1" ? "" : "s", " (", blas,
            ", Julia ", jl, ")\n")
    println("Time relative to `mul!` (below 1 is faster; bold below 0.97, beyond run-to-run variation), best cut-off over those tried, ",
            "with sharing (CSE); in brackets the cut-off and number of levels.\n")
    blas = T in ("Float64", "Float32", "ComplexF64", "ComplexF32")
    scale, unit = blas ? (1.0, "GFLOP/s") : (1000.0, "MFLOP/s")
    print("| N | `mul!` ", unit, " |")
    foreach(m -> print(" ", m, " |"), methods)
    println(" Strassen–Winograd, no CSE |")
    println("|", repeat("---|", length(methods) + 3))
    for N in Ns
        gn = filter(r -> parse(Int, r["N"]) == N, g)
        base = only(filter(r -> r["method"] == "mul!", gn))
        @printf("| %d | %.1f |", N, scale * parse(Float64, base["gflops"]))
        for (m, cse) in [[(m, "true") for m in methods]; ("Strassen–Winograd", "false")]
            c = filter(r -> r["method"] == m && r["cse"] == cse, gn)
            if isempty(c)
                print(" – |")
            else
                b = c[argmin(ratio.(c))]
                s = @sprintf("%.2f (%s, %s)", ratio(b), b["cutoff"], b["levels"])
                print(" ", ratio(b) < 0.97 ? "**$s**" : s, " |")
            end
        end
        println()
    end
    # Cut-off sweep for Strassen–Winograd with sharing.
    sw = filter(r -> r["method"] == "Strassen–Winograd" && r["cse"] == "true", g)
    isempty(sw) && continue
    cuts = sort(unique(parse(Int, r["cutoff"]) for r in sw))
    println("\nStrassen–Winograd with sharing, time relative to `mul!` by cut-off ",
            "(a cut-off that gives the same number of levels as a smaller one is not repeated):\n")
    print("| N |")
    foreach(c -> print(" ", c, " |"), cuts)
    println()
    println("|", repeat("---|", length(cuts) + 1))
    for N in Ns
        print("| ", N, " |")
        for c in cuts
            r = filter(r -> parse(Int, r["N"]) == N && parse(Int, r["cutoff"]) == c, sw)
            print(isempty(r) ? " |" : @sprintf(" %.2f |", ratio(only(r))))
        end
        println()
    end
end
end
