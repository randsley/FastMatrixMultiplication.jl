# Roadmap

## v0.1: schemes and verification
- [ ] `BilinearScheme` type and Brent-equation verifier over `Rational{BigInt}`
- [ ] Built-in classical, Strassen, Strassen-Winograd and rational 4x4x4:48 schemes
- [ ] Readers for Perminov JSON and SMS formats
- [ ] Scheme metrics: rank, exponent, additions, error-bound exponent

## v0.2: execution
- [ ] Base-case kernel generation with shared additions
- [ ] Recursive driver with workspace reuse and BLAS cut-off
- [ ] Error study: ‖Ĉ − AB‖ / (‖A‖‖B‖) per scheme and recursion depth

## v0.3: domains and hardware
- [ ] Nemo.jl extension (finite fields, number fields, polynomial rings)
- [ ] Crossover benchmarks vs OpenBLAS, Apple Accelerate and FLINT
- [ ] Lazy scheme downloads via Julia artifacts (the Perminov catalogue is ~3.7 GB)

## Pending
- [ ] Package name: awaiting reply from Ian McInerney; fallback name BilinearSchemes.jl
