using FITSIO
using Random
using Statistics
using Test
using VGT

include("rohsa_build.jl")

# Noise cube (filename_noise_cube): the data term weights every voxel by 1 / sigma(x, y, v)^2.
# Tiny synthetic inputs only; the science check is docs/validation/noise-cube-synthetic-2026-11-29.md.

# Fortran level: test/fortran/noise_cube_driver.f90 links against the objects of the test build and calls the
# cost routines directly (a binary run cannot show the cost or the gradient).
@testset "noise cube: cost and gradient (Fortran)" begin
    bin = rohsa_fits_test_binary()
    if bin === nothing
        @test_skip "gfortran or make not available"
    else
        build = dirname(bin)
        objs = filter(f -> endswith(f, ".o") && f != "main.o", readdir(build))
        driver = joinpath(build, "noise_cube_driver")
        run(pipeline(Cmd(`gfortran -O2 -fopenmp -I. $(joinpath(@__DIR__, "fortran", "noise_cube_driver.f90")) $objs
                          -lcfitsio -o $driver`; dir=build); stdout=devnull, stderr=devnull))
        out = Dict{String, Float64}()
        for line in readlines(Cmd(`$driver`; dir=build))
            k, v = split(line)
            out[k] = parse(Float64, v)
        end

        # (b) against central finite differences, non-uniform sigma and one voxel without weight, both routines
        @test out["fd_rel_1"] < 1e-6
        @test out["fd_rel_2"] < 1e-6
        @test out["fd_gmax_2"] > 1  # the gradient is not trivially small

        # (a) a noise cube that repeats a noise map equals that map, to rounding
        for c in 1:2
            @test out["const_f_rel_$c"] < 1e-12
            @test out["const_g_rel_$c"] < 1e-12
        end
        @test out["const_coarse_rel"] < 1e-12  # coarse levels use the same rule per channel

        # (c) a voxel with sigma 0, 1e10 or +Inf does not move the cost or the gradient when its data change,
        # and the same change on a voxel with an ordinary sigma does
        for label in ("zero", "huge", "inf")
            @test out["$(label)_f_abs"] < 1e-12
            @test out["$(label)_g_abs"] < 1e-12
            @test out["$(label)_control_f_abs"] > 1.0
        end
    end
end

# Wrapper level: the option reaches the namelist, bad combinations are refused, and a fit with a noise cube runs.
@testset "noise cube: wrapper and fit" begin
    bin = rohsa_fits_test_binary()
    if bin === nothing
        @test_skip "gfortran or make not available"
    else
        wrapper = Module(:RohsaNoiseCubeTest)
        Core.eval(wrapper, :(using Test))
        Base.include(wrapper, joinpath(@__DIR__, "..", "rohsa", "cli", "preprocess.jl"))

        nx, ny, nv = 12, 9, 40  # not powers of two: the noise cube is padded like the data
        rng = MersenneTwister(11)
        sigma0 = 0.2f0
        truth = Array{Float32}(undef, nx, ny, nv)
        for x in 1:nx, y in 1:ny, k in 1:nv
            c = k - 1
            truth[x, y, k] = 5.0f0 * exp(-(c - (12.0 + 0.3x))^2 / (2 * 3.0^2)) +
                             3.0f0 * exp(-(c - (28.0 - 0.3y))^2 / (2 * 4.0^2))
        end
        cube = truth .+ sigma0 .* randn(rng, Float32, nx, ny, nv)
        names = ["SIMPLE", "BITPIX", "NAXIS", "NAXIS1", "NAXIS2", "NAXIS3", "CRPIX1", "CRPIX2", "CRPIX3",
                 "CRVAL1", "CRVAL2", "CRVAL3", "CDELT1", "CDELT2", "CDELT3"]
        header = FITSHeader(names, [true, -32, 3, nx, ny, nv, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                            fill("", length(names)))

        mktempdir() do dir
            input = joinpath(dir, "cube.fits")
            FITS(input, "w") do f
                write(f, cube; header)
            end
            write_fits(name, a) = (path = joinpath(dir, name); VGT.write_fits(path, a); path)
            const_map = write_fits("map.fits", fill(sigma0, nx, ny))
            const_cube = write_fits("const_cube.fits", fill(sigma0, nx, ny, nv))

            function config(label; input_extra="", rohsa_extra="")
                path = joinpath(dir, "$label.toml")
                write(path, """
                [input]
                input = "$input"
                output_dir = "$(joinpath(dir, "out_$label"))"
                crop_size = 0
                crop_x0 = 1
                crop_y0 = 1
                reuse = false
                write_visuals = false
                clip_negative = false
                $input_extra

                [rohsa]
                n_gauss = [2]
                lambda_amp = 10.0
                lambda_mu = 10.0
                lambda_sig = 10.0
                lambda_var_amp = 0.0
                lambda_var_mu = 0.0
                lambda_var_sig = 0.0
                amp_fact_init = 0.66
                sig_init = 4.0
                lb_sig_init = 1.0
                ub_sig_init = 12.0
                lb_sig = 1.0
                ub_sig = 20.0
                init_option = "mean"
                maxiter_init = 500
                maxiter = 200
                m = 10
                noise = true
                regul = true
                descent = true
                lstd = 1
                ustd = 8
                iprint = -1
                iprint_init = -1
                save_grid = false
                $rohsa_extra
                """)
                return path
            end

            region = wrapper.InputRegion(label="r", x0=1, y0=1, nx=nx, ny=ny)
            function fit(label; kwargs...)
                opts = wrapper.parse_args(["--config", config(label; kwargs...)])
                region_dir = joinpath(dir, "out_$label", "r")
                products = wrapper.write_region_products(input, header, region, region_dir;
                                                         clip_negative=false, noise_map=opts["noise-map"],
                                                         noise_cube=opts["noise-cube"])
                stage = wrapper.run_rohsa_decomposition_stage!(region_dir, region, products, 2, opts, bin, false)
                @test stage.status == "ran"
                return (; params=RohsaLMC.read_rohsa_parameters(stage.rohsa_out, 2, nx, ny), products, stage)
            end

            # The key reaches the namelist; the noise map is then not named (ROHSA does not read it)
            with_map = fit("map"; input_extra="noise_map = \"$const_map\"")
            with_cube = fit("cube"; input_extra="noise_cube = \"$const_cube\"")
            text_map = read(with_map.stage.params_path, String)
            text_cube = read(with_cube.stage.params_path, String)
            @test occursin("filename_noise = ", text_map) && !occursin("filename_noise_cube", text_map)
            @test occursin("filename_noise_cube = ", text_cube) && !occursin("filename_noise = ", text_cube)
            @test isfile(with_cube.products.noise_cube_path)
            @test size(VGT.read_fits_image(with_cube.products.noise_cube_path)) == (nx, ny, nv)

            # (a) one level repeated in a cube equals the same level as a map. The two cost routines agree to
            # 1e-12 (above); the fit differs only through the rounding of 1 / sigma^2 and L-BFGS-B amplifies it,
            # so the fitted parameters are compared at 1e-5 of their range, well below any real change.
            p_map, p_cube = with_map.params, with_cube.params
            @test maximum(abs.(p_map .- p_cube)) < 1e-5 * maximum(abs.(p_map))

            # A cube is not the unweighted fit: doubling sigma in one half of the channels changes it.
            half = fill(sigma0, nx, ny, nv)
            half[:, :, 1:(nv ÷ 2)] .*= 4
            changed = fit("half"; input_extra="noise_cube = \"$(write_fits("half.fits", half))\"")
            @test maximum(abs.(changed.params .- p_cube)) > 1e-3 * maximum(abs.(p_map))

            # (c) a voxel with sigma 1e10 has no influence: a spike of +30 K in its data moves the fit far
            # less than the same spike on a voxel with the ordinary sigma. (The level-0 start of the descent
            # uses the unweighted mean spectrum, so "far less" and not "nothing".)
            spike_at = (5, 4, 20)
            spiked = copy(cube)
            spiked[spike_at...] += 30.0f0
            spiked_path = joinpath(dir, "spiked.fits")
            FITS(spiked_path, "w") do f
                write(f, spiked; header)
            end
            big = fill(sigma0, nx, ny, nv)
            big[spike_at...] = 1.0f10
            function fit_input(label, input_path, noise_cube_path)
                opts = wrapper.parse_args(["--config", config(label; input_extra="noise_cube = \"$noise_cube_path\"")])
                opts["input"] = input_path
                region_dir = joinpath(dir, "out_$label", "r")
                products = wrapper.write_region_products(input_path, header, region, region_dir;
                                                         clip_negative=false, noise_cube=opts["noise-cube"])
                stage = wrapper.run_rohsa_decomposition_stage!(region_dir, region, products, 2, opts, bin, false)
                return RohsaLMC.read_rohsa_parameters(stage.rohsa_out, 2, nx, ny)
            end
            big_path = write_fits("big.fits", big)
            clean = fit_input("big_clean", input, big_path)
            ignored = fit_input("big_spike", spiked_path, big_path)
            counted = fit_input("norm_spike", spiked_path, const_cube)
            reference = fit_input("norm_clean", input, const_cube)
            @test maximum(abs.(ignored .- clean)) < 0.1 * maximum(abs.(counted .- reference))

            # Refusals
            @test_throws ArgumentError wrapper.write_region_products(input, header, region, joinpath(dir, "bad1");
                                                                     noise_cube=const_cube, noise_map=const_map)
            @test_throws ArgumentError wrapper.write_region_products(input, header, region, joinpath(dir, "bad2");
                                                                     noise_cube=const_cube, regul=false)
            @test_throws ArgumentError wrapper.write_region_products(input, header, region, joinpath(dir, "bad3");
                                                                     noise_cube=const_cube, spectral_kernel="hanning")
            wrong = write_fits("wrong.fits", fill(sigma0, nx, ny, nv - 1))
            @test_throws ArgumentError wrapper.write_region_products(input, header, region, joinpath(dir, "bad4");
                                                                     noise_cube=wrong)
        end
    end
end
