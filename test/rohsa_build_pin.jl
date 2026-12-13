# Contract of hpc/irgetas/build_rohsa.sh: the build fails on a compiler other than the pin
# unless overridden, and records the compiler it used. A stand-in gfortran and Makefile
# keep this to seconds; nothing is compiled.
using Test

@testset "ROHSA build pins the compiler" begin
    script = joinpath(@__DIR__, "..", "hpc", "irgetas", "build_rohsa.sh")
    pin = strip(read(`bash -c "source $(joinpath(@__DIR__, "..", "hpc", "irgetas", "gcc_pin.sh")); echo \$ROHSA_GCC_PINNED_VERSION"`, String))
    if Sys.which("bash") === nothing || Sys.which("make") === nothing || Sys.which("sha256sum") === nothing
        @test_skip "bash, make or sha256sum not available"
    else
        mktempdir() do dir
            bin = joinpath(dir, "bin"); src = joinpath(dir, "src")
            mkpath(bin); mkpath(src)
            write(joinpath(src, "Makefile"), "clean:\n\trm -f ROHSA\nall:\n\techo fake > ROHSA\n\tchmod +x ROHSA\n")
            function fake_gfortran(version)
                write(joinpath(bin, "gfortran"), """#!/bin/sh
                    case "\$1" in
                      -dumpfullversion) echo $version ;;
                      --version) echo "GNU Fortran (GCC) $version" ;;
                    esac
                    """)
                chmod(joinpath(bin, "gfortran"), 0o755)
            end
            function build(version; allow=false)
                fake_gfortran(version)
                env = Dict("PATH" => bin * ":" * ENV["PATH"], "ROHSA_SRC_DIR" => src,
                           "ROHSA_ALLOW_GCC_MISMATCH" => allow ? "1" : "")
                p = run(pipeline(ignorestatus(setenv(`bash $script`, env)); stdout=devnull, stderr=devnull))
                return p.exitcode
            end
            info = joinpath(src, "ROHSA.build-info")

            @test build("1.2.3") == 3                   # wrong compiler: loud failure, no build
            @test !isfile(joinpath(src, "ROHSA")) && !isfile(info)

            @test build(pin) == 0                       # pinned compiler: builds and records it
            @test occursin("gfortran_version=$pin\n", read(info, String))
            @test occursin("pinned=yes\n", read(info, String))
            @test occursin("binary_sha256=", read(info, String))

            @test build("1.2.3") == 3                   # still refused after a good build
            @test occursin("gfortran_version=$pin\n", read(info, String))

            @test build("1.2.3"; allow=true) == 0       # override rebuilds, since the compiler differs
            @test occursin("gfortran_version=1.2.3\n", read(info, String))
            @test occursin("pinned=no\n", read(info, String))
        end
    end
end
