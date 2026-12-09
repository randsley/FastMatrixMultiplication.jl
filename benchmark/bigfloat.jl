# BigFloat part of the performance study: every configuration in a fresh Julia process (see
# the note in performance.jl). Appends to the same per-machine CSV as performance.jl.
#
#   julia --project=benchmark benchmark/bigfloat.jl [--out=path.csv]
const SCRIPT = joinpath(@__DIR__, "performance.jl")
const EXTRA = filter(startswith("--out="), ARGS)

function study(args...)
    cmd = `$(Base.julia_cmd()) --project=$(@__DIR__) $SCRIPT --types=BigFloat $args $EXTRA`
    run(cmd)
end

for N in (64, 128, 256)
    study("--sizes=$N", "--methods=mul!")
    for c in (16, 32, 64)
        2c <= N || continue
        for (method, cse) in (("Strassen–Winograd", true), ("Strassen–Winograd", false),
                              ("Strassen", true), ("48 accurate_261", true),
                              ("classical 2x2x2 (control)", true))
            study("--sizes=$N", "--cutoffs=$c", "--methods=$method", "--cse=$cse")
        end
    end
end
