using Test
using Random

# Contract of the upsampling between levels of the hierarchical descent (mod_array.f90 upsample, mod_functions.f90
# go_up_level_bilinear): the default 'replicate' and an explicit 'replicate' give byte-identical output, and with
# 'bilinear' the start point of each finer level is the cell-centred bilinear interpolation of the coarser level's
# saved grid (edges clamped, along y then along x), cut at the amplitude cap. The Fortran side is checked against the Julia reference below.

# Along axis `d`, parent values p(1:m) give children c(2i-1) = 0.75 p(i) + 0.25 p(max(i-1,1)) and
# c(2i) = 0.75 p(i) + 0.25 p(min(i+1,m)).
function upsample_axis(A::AbstractArray{<:Real}, d::Int)
    m = size(A, d)
    sz = collect(size(A))
    sz[d] = 2m
    C = zeros(Float64, Tuple(sz))
    for i in 1:m
        im, ip = max(i - 1, 1), min(i + 1, m)
        selectdim(C, d, 2i - 1) .= 0.75 .* selectdim(A, d, i) .+ 0.25 .* selectdim(A, d, im)
        selectdim(C, d, 2i) .= 0.75 .* selectdim(A, d, i) .+ 0.25 .* selectdim(A, d, ip)
    end
    return C
end

# A is (parameter, y, x), the layout of ROHSA's fit_params.
bilinear_up(A) = upsample_axis(upsample_axis(A, 2), 3)

@testset "Julia reference of the bilinear upsampling" begin
    # A linear ramp p(i) = a + b i gives the linear function at the child centres, (k + 0.5) / 2 in parent units,
    # except for the two clamped end children, which equal the end parents.
    a, b = 1.5, 0.7
    m = 6
    p = [a + b * i for i in 1:m]
    c = upsample_axis(p, 1)
    @test length(c) == 2m
    for k in 2:2m-1
        @test c[k] ≈ a + b * (k + 0.5) / 2 rtol = 1e-14
    end
    @test c[1] == p[1] && c[2m] == p[m]

    # The same along y and x of a (parameter, y, x) array with different slopes: separable.
    A = [1.0 * q + 0.5 * i + 2.0 * j for q in 1:3, i in 1:4, j in 1:5]
    U = bilinear_up(A)
    @test size(U) == (3, 8, 10)
    for q in 1:3, k in 2:7, l in 2:9
        @test U[q, k, l] ≈ q + 0.5 * (k + 0.5) / 2 + 2.0 * (l + 0.5) / 2 rtol = 1e-14
    end

    # A 1 x 1 parent is replicated, and every child is a convex combination of parents.
    one = reshape([3.0, 1.0, 4.0], 3, 1, 1)
    @test all(bilinear_up(one) .== one)
    @test size(bilinear_up(one)) == (3, 2, 2)
    R = rand(MersenneTwister(1), 3, 4, 4)
    @test minimum(bilinear_up(R)) >= minimum(R) && maximum(bilinear_up(R)) <= maximum(R)
end

@testset "ROHSA bilinear upsampling" begin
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

            function fit(name, extra; check=true)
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
                    ,maxiter = 30
                    ,m = 10
                    ,noise = .false.
                    ,regul = .true.
                    ,descent = .true.
                    ,lstd = 1
                    ,ustd = 6
                    ,iprint = -1
                    ,iprint_init = -1
                    ,save_grid = .true.
                    $extra
                    /
                """)
                cmd = addenv(Cmd(`$(joinpath(build, "ROHSA")) $params`; dir=out), "OMP_NUM_THREADS" => "2")
                ok = success(pipeline(ignorestatus(cmd); stdout=joinpath(out, "stdout.log"), stderr=joinpath(out, "stderr.log")))
                check && @test ok
                return check ? out : (out, ok)
            end

            # Default and explicit 'replicate': every file the run writes is identical.
            plain = fit("plain", "")
            repl = fit("repl", ",upsample = 'replicate'")
            files = ["out.dat"; ["out_nside_$n.dat" for n in 0:2]]
            for f in files
                @test read(joinpath(plain, f)) == read(joinpath(repl, f))
            end
            @test !occursin("upsample", read(joinpath(plain, "stdout.log"), String))

            # 'bilinear': the start of level n + 1 is the bilinear interpolation of the grid saved at level n.
            bil = fit("bil", ",upsample = 'bilinear'\n,trace_prefix = '$(joinpath(dir, "bil", "tr"))'")
            @test occursin("upsample = 'bilinear'", read(joinpath(bil, "stdout.log"), String))
            @test read(joinpath(bil, "out.dat")) != read(joinpath(plain, "out.dat"))

            # save_grid file: rows "i j A mean sigma" (0-based y, x) for each Gaussian; returns (3ng, side, side).
            function read_grid(path, side)
                G = zeros(Float64, 3ng, side, side)
                rows = [parse.(Float64, split(l)) for l in eachline(path) if !startswith(strip(l), "#")]
                @test length(rows) == ng * side^2
                for (r, row) in enumerate(rows)
                    g = (r - 1) % ng
                    G[3g+1:3g+3, Int(row[1])+1, Int(row[2])+1] = row[3:5]
                end
                return G
            end
            # Trace: header int64 n_gauss, ny, nx, n; the first record is the start point (6 int64, 3 float64,
            # then x(n) with the parameters of a pixel fastest, then y, then x).
            function trace_start(path, side)
                open(path) do io
                    h = [read(io, Int64) for _ in 1:4]
                    @test h == [ng, side, side, 3ng * side^2 + ng]
                    _ = [read(io, Int64) for _ in 1:6]
                    _ = [read(io, Float64) for _ in 1:3]
                    return reshape([read(io, Float64) for _ in 1:3ng*side^2], 3ng, side, side)
                end
            end
            for n in 0:2
                side = 2^(n + 1)
                coarse = read_grid(joinpath(bil, "out_nside_$n.dat"), 2^n)
                start = trace_start(joinpath(bil, "tr_y$(side)x$(side).trace"), side)
                # L-BFGS-B projects the start onto the amplitude cap of init_bounds, the maximum of the pixel's own
                # spectrum at that level (block mean of the cube); the interpolation does not preserve that cap.
                b = div(ny, side)
                cap = [maximum(sum(cube[:, (y-1)*b+1:y*b, (x-1)*b+1:x*b]; dims=(2, 3)) ./ b^2) for y in 1:side, x in 1:side]
                expected = bilinear_up(coarse)
                for g in 0:ng-1
                    expected[3g+1, :, :] .= min.(expected[3g+1, :, :], cap)
                end
                @test isapprox(start, expected; rtol=1e-10)
                # From a 2 x 2 grid on it is not the copy; a 1 x 1 parent is.
                @test isapprox(start, repeat(coarse; inner=(1, 2, 2)); rtol=1e-10) == (n == 0)
            end

            # Any other value stops the run with a message and a nonzero exit status.
            bad, okbad = fit("bad", ",upsample = 'cubic'"; check=false)
            @test !okbad
            @test occursin("upsample keyword should be", read(joinpath(bad, "stdout.log"), String))
            @test !isfile(joinpath(bad, "out.dat"))
        end
    end
end
