# Shared by the tests that run the ROHSA-FITS Fortran binary: build it once per test session
# in a temporary copy of the source (the tree itself stays clean) with gfortran and the system cfitsio.
const ROHSA_TEST_BINARY = Ref{Union{Nothing, String}}(nothing)

function rohsa_fits_test_binary()
    if ROHSA_TEST_BINARY[] === nothing
        (Sys.which("gfortran") === nothing || Sys.which("make") === nothing) && return nothing
        src = joinpath(@__DIR__, "..", "rohsa", "upstream", "ROHSA-FITS", "src")
        build = mktempdir()  # removed at exit
        for f in readdir(src)
            (endswith(f, ".f") || endswith(f, ".f90") || endswith(f, ".h") || f == "Makefile") &&
                cp(joinpath(src, f), joinpath(build, f))
        end
        run(pipeline(Cmd(`make all FC=gfortran OUT=ROHSA`; dir=build); stdout=devnull, stderr=devnull))
        ROHSA_TEST_BINARY[] = joinpath(build, "ROHSA")
    end
    return ROHSA_TEST_BINARY[]
end
