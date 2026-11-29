using FITSIO
using Test
using Random

# Contract of the vendored Fortran: every OpenMP sum has a fixed order (omp_block.h,
# f_g_cube_fast), so the output does not depend on OMP_NUM_THREADS. Replicate runs
# therefore have to come from perturbed inputs, and a thread-count change must not
# change a result (with and without a noise cube). n = 3 * 14 * 40^2 + 14 = 67214 is above the L-BFGS-B block length
# (65536), so the blocked sums are exercised too.
include("rohsa_build.jl")

@testset "ROHSA output does not depend on OMP_NUM_THREADS ($(noise_cube ? "noise cube" : "no noise input"))" for noise_cube in (false, true)
    bin = rohsa_fits_test_binary()
    if bin === nothing
        @test_skip "gfortran or make not available"
    else
        mktempdir() do dir
            # Three spatially smooth Gaussians plus noise, Julia cube (x, y, v).
            nv, ny, nx = 48, 40, 40
            rng = MersenneTwister(1)
            cube = Array{Float32}(undef, nx, ny, nv)
            for x in 1:nx, y in 1:ny, v in 1:nv
                s = 0.0
                for (a, mu, sig) in ((5.0, 14.0 + 0.1x, 2.0), (3.0, 26.0 - 0.1y, 4.0), (1.5, 33.0, 1.5 + 0.02(x + y)))
                    s += a * exp(-(v - mu)^2 / (2sig^2))
                end
                cube[x, y, v] = s + 0.1randn(rng)
            end
            input = joinpath(dir, "cube.fits")
            FITS(input, "w") do f
                write(f, cube)
            end

            # Noise that grows with brightness; the noise-cube data term has its own loops and weights.
            sigma = joinpath(dir, "sigma.fits")
            noise_line = if noise_cube
                FITS(sigma, "w") do f
                    write(f, 0.1f0 .* (1 .+ max.(cube, 0) ./ 20))
                end
                ",filename_noise_cube = '$sigma'"
            else
                ""
            end

            outputs = Vector{UInt8}[]
            for threads in (1, 3)
                out = joinpath(dir, "t$threads")
                mkpath(out)
                params = joinpath(out, "parameters.txt")
                write(params, """
                &user_parameters
                    filename = '$input'
                    ,fileout = '!$(joinpath(out, "out.fits"))'
                    ,timeout = '$(joinpath(out, "timestep.dat"))'
                    ,n_gauss = 14
                    ,lambda_amp = 10.0d0
                    ,lambda_mu = 10.0d0
                    ,lambda_sig = 10.0d0
                    ,lambda_var_sig = 1.0d0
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
                    $noise_line
                    ,regul = .true.
                    ,descent = .true.
                    ,lstd = 1
                    ,ustd = 8
                    ,iprint = -1
                    ,iprint_init = -1
                    ,save_grid = .false.
                    ,norm_var = .true.
                    /
                """)
                cmd = addenv(Cmd(`$bin $params`; dir=out), "OMP_NUM_THREADS" => string(threads))
                run(pipeline(cmd; stdout=joinpath(out, "stdout.log"), stderr=joinpath(out, "stderr.log")))
                push!(outputs, read(joinpath(out, "out.fits")))
            end
            @test !isempty(outputs[1])
            @test outputs[1] == outputs[2]
        end
    end
end
