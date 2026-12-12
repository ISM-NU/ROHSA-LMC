using Test
using Random

# Contract of the optimiser trace and strict stop (mod_array.f90 trace_prefix, strict_stop): the trace only
# reads the optimiser state, so a traced fit is byte-identical to an untraced one, and the last record of the
# full-resolution trace is the fit ROHSA writes. strict_stop and strict_stop_spec are off by default; on, they let
# a level or a spectrum fit run past the cost-change test. Studies of how two fits of nearly equal inputs move apart rest on these.
@testset "ROHSA optimiser trace leaves the fit unchanged" begin
    if Sys.which("gfortran") === nothing || Sys.which("make") === nothing
        @test_skip "gfortran or make not available"
    else
        src = joinpath(@__DIR__, "..", "rohsa", "upstream", "ROHSA", "src")
        mktempdir() do dir
            build = joinpath(dir, "src")
            mkpath(build)
            for f in readdir(src)
                (endswith(f, ".f") || endswith(f, ".f90") || endswith(f, ".h") || f == "Makefile") &&
                    cp(joinpath(src, f), joinpath(build, f))
            end
            run(pipeline(Cmd(`make all`; dir=build); stdout=devnull, stderr=devnull))

            nv, ny, nx, ng = 40, 8, 8, 3
            rng = MersenneTwister(3)
            cube = Array{Float64}(undef, nv, ny, nx)
            for x in 1:nx, y in 1:ny, v in 1:nv
                s = 0.0
                for (a, mu, sig) in ((4.0, 12.0 + 0.3x, 2.5), (2.0, 24.0 - 0.3y, 1.5))
                    s += a * exp(-(v - mu)^2 / (2sig^2))
                end
                cube[v, y, x] = s + 0.1randn(rng)
            end
            open(joinpath(dir, "cube.bin"), "w") do io
                write(io, Int32(nv), Int32(ny), Int32(nx))
                write(io, cube)
            end

            function fit(name, extra)
                out = joinpath(dir, name)
                mkpath(out)
                params = joinpath(out, "parameters.txt")
                write(params, """
                &user_parameters
                    filename = '$(joinpath(dir, "cube.bin"))'
                    ,fileout = '$(joinpath(out, "out.dat"))'
                    ,timeout = '$(joinpath(out, "timestep.dat"))'
                    ,n_gauss = $ng
                    ,lambda_amp = 10.0d0
                    ,lambda_mu = 10.0d0
                    ,lambda_sig = 10.0d0
                    ,amp_fact_init = 0.66d0
                    ,sig_init = 4.0d0
                    ,lb_sig_init = 1.0d0
                    ,ub_sig_init = 12.0d0
                    ,lb_sig = 1.0d0
                    ,ub_sig = 100.0d0
                    ,init_option = 'mean'
                    ,maxiter_init = 15000
                    ,maxiter = 60
                    ,m = 10
                    ,noise = .false.
                    ,regul = .true.
                    ,descent = .true.
                    ,lstd = 1
                    ,ustd = 6
                    ,iprint = -1
                    ,iprint_init = -1
                    ,save_grid = .false.
                    $extra
                    /
                """)
                cmd = addenv(Cmd(`$(joinpath(build, "ROHSA")) $params`; dir=out), "OMP_NUM_THREADS" => "2")
                run(pipeline(cmd; stdout=joinpath(out, "stdout.log"), stderr=joinpath(out, "stderr.log")))
                return out
            end

            plain = fit("plain", "")
            traced = fit("traced", ",trace_prefix = '$(joinpath(dir, "traced", "tr"))'")
            @test read(joinpath(plain, "out.dat")) == read(joinpath(traced, "out.dat"))

            # Level trace: header int64 n_gauss, ny, nx, n; records of 6 int64 counters, 3 float64, x(n).
            io = open(joinpath(traced, "tr_y8x8.trace"))
            h = [read(io, Int64) for _ in 1:4]
            @test h == [ng, ny, nx, 3ng * ny * nx + ng]
            n = h[4]
            recs = Vector{Vector{Float64}}()
            iters = Int64[]
            while !eof(io)
                c = [read(io, Int64) for _ in 1:6]
                _ = [read(io, Float64) for _ in 1:3]
                push!(iters, c[1])
                push!(recs, [read(io, Float64) for _ in 1:n])
            end
            close(io)
            @test iters[1] == 0 && issorted(iters) && length(iters) > 2
            # x is (3*n_gauss, y, x) raveled with the Gaussian parameters fastest; out.dat rows are y, x, Gaussian
            # (0-based pixels) with amp, mu, sigma.
            rows = [parse.(Float64, split(l)) for l in eachline(joinpath(traced, "out.dat")) if !startswith(strip(l), "#")]
            last = recs[end]
            seen = Dict{Tuple{Int,Int},Int}()
            matches = map(rows) do r
                y, x = Int(r[1]), Int(r[2])
                g = get(seen, (y, x), 0)
                seen[(y, x)] = g + 1
                base = 3ng * (y + ny * x) + 3g
                # out.dat is list-directed text, so allow its last-digit rounding.
                isapprox(r[3:5], last[base+1:base+3]; rtol=1e-12, atol=1e-12)
            end
            @test length(rows) == ng * ny * nx && all(matches)
            @test filesize(joinpath(traced, "tr_spec.trace")) > 0

            strict = fit("strict", ",strict_stop = .true.\n,maxiter = 3000")
            loose = fit("loose", ",maxiter = 3000")
            evals(path) = [parse(Int, match(r"evals=(\d+)", l)[1]) for l in eachline(joinpath(path, "stdout.log"))
                           if occursin("lbfgsb_stop n=$(3ng * ny * nx + ng) ", l)]
            @test evals(strict)[end] >= evals(loose)[end]
            @test read(joinpath(strict, "out.dat")) != read(joinpath(loose, "out.dat"))

            # strict_stop_spec: the spectrum fits of the initialisation run at least as long as with the default stop.
            specstrict = fit("specstrict", ",strict_stop_spec = .true.")
            spec_evals(path) = sum(parse(Int, match(r"evals=(\d+)", l)[1]) for l in eachline(joinpath(path, "stdout.log"))
                                   if occursin(r"lbfgsb_stop n=\d+ ", l) && parse(Int, match(r"n=(\d+)", l)[1]) <= 3ng)
            @test spec_evals(specstrict) >= spec_evals(plain)
        end
    end
end
