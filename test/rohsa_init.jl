using Test
using Random

# Start points for a ROHSA fit (src/rohsa_init.jl): the Julia helpers on known answers, and the contract of ROHSA's
# `init_grid` / `fileinit` path that they feed. Standard library only, so it runs in CI without VGT.jl.
module InitUnderTest
include(joinpath(@__DIR__, "..", "src", "rohsa.jl"))        # read_rohsa_parameters
include(joinpath(@__DIR__, "..", "src", "rohsa_init.jl"))
end
const IN = InitUnderTest

@testset "write_rohsa_start round-trips and the upsampling reproduces a smooth field" begin
    rng = MersenneTwister(3)
    p = rand(rng, 6, 5, 4) .* 10
    mktempdir() do dir
        f = IN.write_rohsa_start(joinpath(dir, "start.dat"), p)
        @test IN.read_rohsa_parameters(f, 2, 5, 4) ≈ p rtol = 1e-15   # 17 digits; the centre is shifted by 1 on the way
        # ROHSA's own layout: y, x, Gaussian rows, 0-based pixels, centre counted from channel 1.
        first = split(readlines(f)[1])
        @test first[1:2] == ["0", "0"] && parse(Float64, first[4]) == p[2, 1, 1] + 1
        @test split(readlines(f)[3])[1:2] == ["0", "1"]                # y outer, x inner, Gaussians innermost
        @test_throws ArgumentError IN.write_rohsa_start(joinpath(dir, "bad.dat"), fill(NaN, 3, 2, 2))
        # stage_rohsa_start: a rows-only file is used as it is; comment and blank lines are dropped into a copy.
        @test IN.stage_rohsa_start(f, joinpath(dir, "st")) == f
        hdr = joinpath(dir, "with_header.dat")
        write(hdr, " # \n # i, j, A, mean, sigma\n" * read(f, String) * "\n")
        s = IN.stage_rohsa_start(hdr, joinpath(dir, "st"); name = "s.dat")
        @test s == joinpath(dir, "st", "s.dat") && readlines(s) == readlines(f)
        @test IN.read_rohsa_parameters(s, 2, 5, 4) ≈ p rtol = 1e-15
    end

    # A field linear in x and y sampled at the cell centres of a coarse and of a fine grid: the interior of the
    # upsampled coarse map equals the fine samples (the clamped outer cells are not exact), for ratios 2 and 1.5.
    field(nx, ny) = [(1.0 + 0.2q) * (3.0 + 0.5 * (x - 0.5) / nx * 8 + 0.25 * (y - 0.5) / ny * 6) for q in 1:3, x in 1:nx, y in 1:ny]
    for (mx, my, nx, ny) in ((8, 6, 16, 12), (8, 6, 12, 9))
        up = IN.upsample_rohsa_parameters(field(mx, my), nx, ny)
        fine = field(nx, ny)
        sl = (:, 2:nx-1, 2:ny-1)
        @test size(up) == (3, nx, ny)
        @test up[sl...] ≈ fine[sl...] rtol = 1e-12
    end
    # Ratio 2 is the 3/4, 1/4 weighting of upsample = 'bilinear' (clamped at the ends); same size is the identity.
    a = rand(rng, 3, 4, 4)
    up = IN.upsample_rohsa_parameters(a, 8, 8)
    X(j) = 0.75 .* a[:, 1, j] .+ 0.25 .* a[:, 2, j]      # fine x = 2 sits between coarse x = 1 and 2
    @test up[:, 1, 1] == a[:, 1, 1]
    @test up[:, 2, 3] ≈ 0.25 .* X(1) .+ 0.75 .* X(2)      # fine y = 3: coarse y = 2 weighs 3/4, y = 1 weighs 1/4
    @test IN.upsample_rohsa_parameters(a, 4, 4) == a
    @test_throws ArgumentError IN.upsample_rohsa_parameters(a, 2, 4)

    # Channel axes: a centre moves with the velocity axis, a width scales with the channel width, amplitude stays.
    vc = collect(range(-50.0, 50.0; length = 51))      # 2 km/s channels
    vf = collect(range(-52.0, 51.0; length = 104))     # 1 km/s channels, first channel 2 km/s lower
    cm = IN.rohsa_channel_map(vc, vf)
    @test cm.scale ≈ 2.0 && cm.offset ≈ 2.0
    p1 = reshape([3.0, 25.0, 4.0], 3, 1, 1)             # centre channel 25 = 0 km/s, width 4 channels = 8 km/s
    q = IN.upsample_rohsa_parameters(p1, 2, 2; channel_scale = cm.scale, channel_offset = cm.offset)
    @test q[1, 1, 1] == 3.0 && q[3, 1, 1] ≈ 8.0
    @test vf[1] + q[2, 1, 1] * (vf[2] - vf[1]) ≈ vc[1] + 25 * (vc[2] - vc[1])
end

# Contract of the full-resolution-only start: a start grid equal to a converged fit stays at it (its first cost is
# the converged cost, the run cannot raise it and the parameters barely move), the start grid is what the optimiser
# starts from, and a run without init_grid does not mention it.
@testset "ROHSA fit from a given start grid" begin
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

            nv, ny, nx, ng = 40, 8, 8, 2
            rng = MersenneTwister(5)
            cube = Array{Float64}(undef, nv, ny, nx)
            for x in 1:nx, y in 1:ny, v in 1:nv
                s = 0.0
                for (a, mu, sig) in ((4.0, 12.0 + 0.6x, 2.5), (2.0, 26.0 - 0.5y, 1.5))
                    s += a * exp(-(v - mu)^2 / (2sig^2))
                end
                cube[v, y, x] = s + 0.1randn(rng)
            end
            open(joinpath(dir, "cube.bin"), "w") do io
                write(io, Int32(nv), Int32(ny), Int32(nx))
                write(io, cube)
            end

            function fit(name, extra; maxiter=500, check=true)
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
                    ,maxiter = $maxiter
                    ,m = 10
                    ,noise = .false.
                    ,regul = .true.
                    ,descent = .true.
                    ,lstd = 1
                    ,ustd = 6
                    ,iprint = -1
                    ,iprint_init = -1
                    ,save_grid = .true.
                    ,trace_prefix = '$(joinpath(out, "tr"))'
                    $extra
                    /
                """)
                cmd = addenv(Cmd(`$(joinpath(build, "ROHSA")) $params`; dir=out), "OMP_NUM_THREADS" => "2")
                ok = success(pipeline(cmd; stdout=joinpath(out, "stdout.log"), stderr=joinpath(out, "stderr.log")))
                check ? (@test ok) : (@test !ok)
                return out
            end

            # Trace of the full-resolution level: records of 6 int64 counters, 3 float64 (cost first), x(n).
            function read_trace(path)
                io = open(path)
                h = [read(io, Int64) for _ in 1:4]
                cost, xs = Float64[], Vector{Vector{Float64}}()
                while !eof(io)
                    _ = [read(io, Int64) for _ in 1:6]
                    push!(cost, read(io, Float64))
                    _ = [read(io, Float64) for _ in 1:2]
                    push!(xs, [read(io, Float64) for _ in 1:h[4]])
                end
                close(io)
                return cost, xs
            end

            base = fit("base", "")
            @test !occursin("Ignore logical keyword descent", read(joinpath(base, "stdout.log"), String))
            @test isfile(joinpath(base, "out_nside_0.dat"))
            p0 = IN.read_rohsa_parameters(joinpath(base, "out.dat"), ng, nx, ny)
            cost0, _ = read_trace(joinpath(base, "tr_y$(ny)x$(nx).trace"))

            start = IN.write_rohsa_start(joinpath(dir, "start.dat"), p0)
            seeded = fit("seeded", ",init_grid = .true.\n,fileinit = '$start'")
            log = read(joinpath(seeded, "stdout.log"), String)
            @test occursin("Ignore logical keyword descent", log)
            @test !isfile(joinpath(seeded, "out_nside_0.dat"))          # no coarse level ran
            cost, xs = read_trace(joinpath(seeded, "tr_y$(ny)x$(nx).trace"))
            # Starts at the converged cost (up to b_params, the mean width, which ROHSA re-derives), cannot rise.
            @test cost[1] ≈ cost0[end] rtol = 1e-6
            @test all(diff(cost) .<= 1e-9 * cost[1])
            p1 = IN.read_rohsa_parameters(joinpath(seeded, "out.dat"), ng, nx, ny)
            @test maximum(abs.(p1 .- p0)) < 1e-3

            # The optimiser's first iterate is the start cube: x is (3N, y, x) with the Gaussian parameters fastest
            # and the centre counted from channel 1; p0 is (3N, nx, ny) with the centre from channel 0.
            x0 = xs[1]
            ok = all(Iterators.product(1:ng, 0:ny-1, 0:nx-1)) do (g, y, x)
                base_i = 3ng * (y + ny * x) + 3 * (g - 1)
                isapprox(x0[base_i+1:base_i+3], p0[3g-2:3g, x+1, y+1] .+ [0.0, 1.0, 0.0]; rtol=1e-12, atol=1e-12)
            end
            @test ok

            # ROHSA's own output, comment header included, cannot be a start as it is (read_output takes every line as
            # a row); staged by stage_rohsa_start it starts the run exactly as write_rohsa_start's file does.
            raw = fit("raw_header", ",init_grid = .true.\n,fileinit = '$(joinpath(base, "out.dat"))'"; check = false)
            @test !isfile(joinpath(raw, "out.dat"))
            staged = IN.stage_rohsa_start(joinpath(base, "out.dat"), joinpath(dir, "stage"))
            st = fit("staged", ",init_grid = .true.\n,fileinit = '$staged'")
            @test read_trace(joinpath(st, "tr_y$(ny)x$(nx).trace"))[2][1] ≈ xs[1] rtol = 1e-14

            # A different start is used and costs more at the start, then descends below it.
            shifted = copy(p0)
            shifted[2:3:end, :, :] .+= 1.5
            seeded2 = fit("shifted", ",init_grid = .true.\n,fileinit = '$(IN.write_rohsa_start(joinpath(dir, "shifted.dat"), shifted))'";
                          maxiter=40)
            cost2, _ = read_trace(joinpath(seeded2, "tr_y$(ny)x$(nx).trace"))
            @test cost2[1] > 2 * cost0[end]
            @test cost2[end] < cost2[1]
        end
    end
end
