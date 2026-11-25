using FITSIO
using Random
using Statistics
using Test
using VGT

include("rohsa_build.jl")

# End to end through the wrapper (input writer, namelist, runner, output reader) on a cube whose axes are
# all different (20 x 13 pixels, not powers of two, 60 channels): a transposed x/y, a padded-grid mix-up
# or a one-channel shift in mu would put the recovered lines at the wrong place.
@testset "ROHSA-FITS run recovers injected lines at the right pixels" begin
    bin = rohsa_fits_test_binary()
    if bin === nothing
        @test_skip "gfortran or make not available"
    else
        wrapper = Module(:RohsaFitsRunTest)
        Core.eval(wrapper, :(using Test))
        Base.include(wrapper, joinpath(@__DIR__, "..", "rohsa", "cli", "preprocess.jl"))

        nx, ny, nv = 20, 13, 60
        # Zero-based centres and widths in channels; mu varies along x (line 1) and along y (line 2).
        mu1(x, y) = 14.0 + 0.4 * (x - 1)
        mu2(x, y) = 44.0 - 0.5 * (y - 1)
        sig1, sig2, amp1, amp2 = 2.5, 4.0, 6.0, 4.0
        rng = MersenneTwister(7)
        cube = Array{Float32}(undef, nx, ny, nv)
        for x in 1:nx, y in 1:ny, k in 1:nv
            c = k - 1
            cube[x, y, k] = amp1 * exp(-(c - mu1(x, y))^2 / (2sig1^2)) + amp2 * exp(-(c - mu2(x, y))^2 / (2sig2^2)) +
                            0.05f0 * randn(rng, Float32)
        end

        mktempdir() do dir
            names = ["SIMPLE", "BITPIX", "NAXIS", "NAXIS1", "NAXIS2", "NAXIS3", "CRPIX1", "CRPIX2", "CRPIX3",
                     "CRVAL1", "CRVAL2", "CRVAL3", "CDELT1", "CDELT2", "CDELT3"]
            header = FITSHeader(names, [true, -32, 3, nx, ny, nv, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                                fill("", length(names)))
            input = joinpath(dir, "asym.fits")
            FITS(input, "w") do f
                write(f, cube; header)
            end
            config = joinpath(dir, "run.toml")
            write(config, """
            [input]
            input = "$input"
            output_dir = "$(joinpath(dir, "out"))"
            crop_size = 0
            crop_x0 = 1
            crop_y0 = 1
            reuse = false
            write_visuals = false

            [rohsa]
            n_gauss = [2]
            lambda_amp = 1.0
            lambda_mu = 1.0
            lambda_sig = 1.0
            lambda_var_amp = 0.0
            lambda_var_mu = 0.0
            lambda_var_sig = 0.0
            amp_fact_init = 0.66
            sig_init = 3.0
            lb_sig_init = 1.0
            ub_sig_init = 12.0
            lb_sig = 1.0
            ub_sig = 20.0
            init_option = "mean"
            maxiter_init = 500
            maxiter = 150
            m = 10
            noise = true
            regul = true
            descent = true
            lstd = 1
            ustd = 8
            iprint = -1
            iprint_init = -1
            save_grid = false
            """)
            opts = wrapper.parse_args(["--config", config])
            @test wrapper.parse_bool(opts["norm-var"])
            region = wrapper.InputRegion(label="asym", x0=1, y0=1, nx=nx, ny=ny)
            region_dir = joinpath(dir, "out", "asym")
            products = wrapper.write_region_products(input, header, region, region_dir)
            @test products.rohsa_input_path == products.fits_path  # the region FITS is the ROHSA input

            stage = wrapper.run_rohsa_decomposition_stage!(region_dir, region, products, 2, opts, bin, false)
            @test stage.status == "ran"
            @test endswith(stage.rohsa_out, "rohsa_n2.fits")
            @test RohsaLMC.rohsa_output_path(region_dir, 2) == stage.rohsa_out
            @test isfile(joinpath(region_dir, "fort.11"))  # runs in the region directory
            @test VGT.read_fits_image(stage.rohsa_out) |> size == (nx, ny, 6)

            # Running again over an existing output must replace it (no stale file passes).
            before = read(stage.rohsa_out)
            @test wrapper.run_rohsa_decomposition_stage!(region_dir, region, products, 2, opts, bin, true).status == "reused"
            @test read(stage.rohsa_out) == before
            @test wrapper.run_rohsa_decomposition_stage!(region_dir, region, products, 2, opts, bin, false).status == "ran"
            @test read(stage.rohsa_out) == before  # deterministic

            params = RohsaLMC.read_rohsa_parameters(stage.rohsa_out, 2, nx, ny)
            @test size(params) == (6, nx, ny)
            # Components come in either order: compare the lower-centre line with line 1, the other with line 2.
            lo = [params[3 * (params[2, x, y] <= params[5, x, y] ? 1 : 2) - 1, x, y] for x in 1:nx, y in 1:ny]
            hi = [params[3 * (params[2, x, y] <= params[5, x, y] ? 2 : 1) - 1, x, y] for x in 1:nx, y in 1:ny]
            slo = [params[3 * (params[2, x, y] <= params[5, x, y] ? 1 : 2), x, y] for x in 1:nx, y in 1:ny]
            shi = [params[3 * (params[2, x, y] <= params[5, x, y] ? 2 : 1), x, y] for x in 1:nx, y in 1:ny]
            truth_lo = [mu1(x, y) for x in 1:nx, y in 1:ny]
            truth_hi = [mu2(x, y) for x in 1:nx, y in 1:ny]
            # Zero-based centres: an off-by-one in mu would show as a median error of 1 channel.
            @test abs(median(lo .- truth_lo)) < 0.5
            @test abs(median(hi .- truth_hi)) < 0.5
            @test median(abs.(lo .- truth_lo)) < 0.3
            @test median(abs.(hi .- truth_hi)) < 0.3
            @test median(abs.(slo .- sig1)) < 0.3
            @test median(abs.(shi .- sig2)) < 0.3
            # Pixel position: the fitted centres follow the injected gradients (x for line 1, y for line 2).
            @test cor(vec(lo), vec(truth_lo)) > 0.9
            @test cor(vec(hi), vec(truth_hi)) > 0.9
        end
    end
end
