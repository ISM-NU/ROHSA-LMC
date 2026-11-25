using FITSIO
using Test
using Random

@testset "ROHSA preprocessing wrapper parses focused options" begin
    wrapper = Module(:RohsaComponentPipelineSmoke)
    Core.eval(wrapper, :(using Test))
    Base.include(wrapper, joinpath(@__DIR__, "..", "rohsa", "cli", "preprocess.jl"))

    opts = wrapper.parse_args(String[])
    @test opts["input"] == "data/exp_raw/Tb_combined_mw_full_hnv_resOG_reprojected_on_gass.fits"
    @test opts["output-dir"] == "validation_output/rohsa_preprocessing"
    @test wrapper.parse_int_list(opts["n-gauss"]) == [6]
    @test wrapper.parse_bool(opts["write-visuals"]) == true
    @test opts["spatial-stride"] == "1"
    @test opts["derive-products"] == "true"
    @test opts["memory-gb"] == "auto"
    @test opts["lambda-amp"] == "100.0"
    @test opts["lambda-mu"] == "100.0"
    @test opts["sig-init"] == "4.0"
    @test isfile(opts["config-path"])
    @test wrapper.upstream_rohsa_source_dir() == normpath(joinpath(@__DIR__, "..", "rohsa", "upstream", "ROHSA-FITS"))
    @test wrapper.upstream_rohsa_binary() == joinpath(wrapper.upstream_rohsa_source_dir(), "src", "ROHSA")

    override_opts = mktempdir() do dir
        config_path = joinpath(dir, "rohsa.toml")
        write(config_path, """
        [input]
        input = "data/exp_raw/component.fits"
        output_dir = "validation_output/rohsa_example"
        crop_size = 64
        crop_x0 = 1
        crop_y0 = 1
        reuse = true
        write_visuals = false

        [rohsa]
        n_gauss = [4, 6]
        lambda_amp = 250.0
        lambda_mu = 100.0
        lambda_sig = 100.0
        lambda_var_amp = 0.0
        lambda_var_mu = 0.0
        lambda_var_sig = 0.0
        amp_fact_init = 0.66
        sig_init = 4.0
        lb_sig_init = 1.0
        ub_sig_init = 12.0
        lb_sig = 1.0
        ub_sig = 100.0
        init_option = "mean"
        maxiter_init = 15000
        maxiter = 800
        m = 10
        noise = false
        regul = true
        descent = true
        lstd = 1
        ustd = 20
        iprint = -1
        iprint_init = -1
        save_grid = false
        """)
        wrapper.parse_args(["--config", config_path])
    end
    @test wrapper.parse_int_list(override_opts["n-gauss"]) == [4, 6]
    @test override_opts["lambda-amp"] == "250.0"
    @test override_opts["lambda-mu"] == "100.0"
    @test override_opts["sig-init"] == "4.0"
    @test override_opts["lb-sig"] == "1.0"
    @test wrapper.parse_bool(override_opts["write-visuals"]) == false
    @test override_opts["spatial-stride"] == "1"
    @test override_opts["derive-products"] == "true"
    @test_throws ArgumentError wrapper.parse_args(["--unknown-option", "value"])

    laptop_opts = wrapper.parse_args(["--config", joinpath(@__DIR__, "..", "configs", "rohsa", "full_cube_laptop_stride8.toml")])
    @test laptop_opts["spatial-stride"] == "8"
    @test wrapper.parse_bool(laptop_opts["derive-products"]) == false
    @test wrapper.parse_bool(laptop_opts["write-region-fits"]) == false
    estimate = wrapper.rohsa_memory_estimate(453, 453, 106, 6, 10)
    @test estimate.padded_side == 512
    @test estimate.peak_gib < 10

    mktempdir() do dir
        input_path = joinpath(dir, "input.fits")
        cube = reshape(Float32.(1:48), 4, 4, 3)
        header = FITSHeader(
            [
                "SIMPLE", "BITPIX", "NAXIS", "NAXIS1", "NAXIS2", "NAXIS3",
                "CRPIX1", "CRPIX2", "CRPIX3",
                "CRVAL1", "CRVAL2", "CRVAL3",
                "CDELT1", "CDELT2", "CDELT3",
            ],
            [
                true, -32, 3, 4, 4, 3,
                1.0, 1.0, 1.0,
                0.0, 0.0, 0.0,
                1.0, 1.0, 1.0,
            ],
            fill("", 15),
        )
        f = FITS(input_path, "w")
        try
            write(f, cube, header=header)
        finally
            close(f)
        end
        region = wrapper.InputRegion(
            label="full_stride2",
            x0=1,
            y0=1,
            nx=2,
            ny=2,
            source_nx=4,
            source_ny=4,
            x_stride=2,
            y_stride=2,
        )
        products = wrapper.write_region_products(input_path, header, region, joinpath(dir, "out");
                                                 retain_cube=false, write_region_fits=false)
        @test products.cube === nothing
        @test !isfile(products.fits_path)
        @test isfile(products.rohsa_input_path)
        @test isfile(products.rms_path)
        # Streamed ROHSA-FITS input: plane-by-plane writer, same values as the in-memory path would give.
        @test endswith(products.rohsa_input_path, "_rohsa.fits")
        @test wrapper.rohsa_input_fits_ok(products.rohsa_input_path)
        @test products.rms_path == joinpath(dirname(products.rohsa_input_path), "rms_map.fits")
        @test VGT.read_fits_image(products.rohsa_input_path) == cube[1:2:4, 1:2:4, :]
        @test_throws ArgumentError wrapper.write_region_products(input_path, header, region, joinpath(dir, "out_k");
                                                                 retain_cube=false, write_region_fits=false,
                                                                 spectral_kernel="hanning")
    end

    # spectral_kernel: the in-memory writer smooths, records the kernel in the crop
    # header, and scales the raw noise estimate by sqrt(sum k^2).
    mktempdir() do dir
        input_path = joinpath(dir, "noise.fits")
        noise = Float32.(0.3 .* randn(Random.MersenneTwister(3), 16, 16, 60))
        header = FITSHeader(
            ["SIMPLE", "BITPIX", "NAXIS", "NAXIS1", "NAXIS2", "NAXIS3",
             "CRPIX1", "CRPIX2", "CRPIX3", "CRVAL1", "CRVAL2", "CRVAL3", "CDELT1", "CDELT2", "CDELT3"],
            [true, -32, 3, 16, 16, 60, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            fill("", 15),
        )
        f = FITS(input_path, "w")
        try
            write(f, noise, header=header)
        finally
            close(f)
        end
        region = wrapper.InputRegion(label="full", x0=1, y0=1, nx=16, ny=16)
        plain = wrapper.write_region_products(input_path, header, region, joinpath(dir, "plain"))
        hann = wrapper.write_region_products(input_path, header, region, joinpath(dir, "hann");
                                             spectral_kernel="hanning")
        # The region FITS is the ROHSA input as it is (a plain float32 cube), not a copy.
        @test plain.rohsa_input_path == plain.fits_path
        @test wrapper.rohsa_input_fits_ok(plain.fits_path)
        @test hann.sigma ≈ plain.sigma * sqrt(0.375)
        @test hann.kernel_sigma_chan ≈ sqrt(0.5)
        @test read_header(FITS(hann.fits_path)[1])["SPKERNEL"] == "hanning"

        # holdout_mask: held-out pixels get noise 0 (ROHSA skips their data term), the rest keep the cube's level.
        mask = zeros(Float32, 16, 16); mask[3:4, 5:8] .= 1  # mask[x, y]
        mask_path = joinpath(dir, "holdout.fits")
        FITS(mask_path, "w") do f
            write(f, mask)
        end
        held = wrapper.write_region_products(input_path, header, region, joinpath(dir, "held"); holdout_mask=mask_path)
        @test held.sigma ≈ plain.sigma
        vals = VGT.read_fits_image(held.rms_path)  # [x, y]
        @test eltype(vals) == Float32
        @test count(==(0), vals) == 8
        @test vals[3, 5] == 0
        @test vals[1, 1] ≈ Float32(plain.sigma)
        @test RohsaLMC.read_rms_map(dirname(held.rms_path)) == Float64.(vals)
    end

    rows = [
        Dict{String, Any}("n_gauss" => 4, "total_model_over_data" => 1.2,
                          "moment_relative_rmse" => 0.20, "moment_mean_relative_bias" => 0.10,
                          "moment_residual_skew" => 1.0, "selection_score" => 0.60,
                          "product_root" => "n4", "run_trace" => "run4.toml",
                          "products_trace" => "products4.toml"),
        Dict{String, Any}("n_gauss" => 6, "total_model_over_data" => 1.01,
                          "moment_relative_rmse" => 0.03, "moment_mean_relative_bias" => 0.01,
                          "moment_residual_skew" => 0.1, "selection_score" => 0.06,
                          "product_root" => "n6", "run_trace" => "run6.toml",
                          "products_trace" => "products6.toml"),
    ]
    @test wrapper.select_best_rohsa_n(rows)["n_gauss"] == 6
    selected_rows = wrapper.selected_rohsa_summary_rows(Dict("full" => wrapper.select_best_rohsa_n(rows)))
    @test only(selected_rows)["region"] == "full"
    @test only(selected_rows)["selected_n_gauss"] == 6
    @test only(selected_rows)["product_root"] == "n6"

    mktempdir() do dir
        params_path = joinpath(dir, "parameters.txt")
        dat_path = joinpath(dir, "cube.dat")
        rms_path = joinpath(dir, "rms.dat")
        out_path = joinpath(dir, "out.dat")
        timeout_path = joinpath(dir, "timeout.dat")
        wrapper.write_rohsa_parameters(params_path, dat_path, rms_path, out_path, timeout_path, 6, override_opts)
        text = read(params_path, String)
        @test occursin("lambda_amp = 250.0d0", text)
        @test occursin("lambda_mu = 100.0d0", text)
        @test occursin("sig_init = 4.0d0", text)
        @test occursin("noise = .false.", text)
        # ROHSA-FITS has no regul_grad_adjoint key (an unknown key aborts the namelist read); norm_var is
        # always written, true by default; the output name carries cfitsio's overwrite prefix.
        @test !occursin("regul_grad_adjoint", text)
        @test occursin("norm_var = .true.", text)
        @test occursin("fileout = '!$(out_path)'", text)
        wrapper.write_rohsa_parameters(params_path, dat_path, rms_path, out_path, timeout_path, 6,
                                       merge(override_opts, Dict("norm-var" => "false", "regul-grad-adjoint" => "true")))
        text = read(params_path, String)
        @test occursin("norm_var = .false.", text)
        @test !occursin("regul_grad_adjoint", text)
        err = try
            wrapper.write_rohsa_parameters(params_path, dat_path, rms_path, out_path, timeout_path, 6,
                                           merge(override_opts, Dict("regul-grad-adjoint" => "false")))
            nothing
        catch e
            e
        end
        @test err isa ArgumentError && occursin("26f9552", err.msg)
    end

    # Per-pixel noise map for ROHSA-FITS: 2D float32 FITS, NAXIS1 = x, bad pixels written as 0 (ROHSA then
    # skips their data term), Julia sigma[x, y] order.
    mktempdir() do dir
        sigma = [0.2 NaN; -1.0 0.3]  # sigma[x, y]
        path = wrapper.write_rms_map(joinpath(dir, "rms_map.fits"), sigma)
        m = VGT.read_fits_image(path)
        @test eltype(m) == Float32 && size(m) == (2, 2)
        @test m == Float32[0.2 0; 0 0.3]
        @test wrapper.write_rms_map(joinpath(dir, "scalar.fits"), 3, 2, 0.5) |> VGT.read_fits_image == fill(0.5f0, 3, 2)
    end

    # ROHSA-FITS input contract (mod_fits.f90 read_fits): float32 cube, NAXIS1 = x, NAXIS2 = y, NAXIS3 = v,
    # no BSCALE/BZERO/BLANK. The plane writer must give a file FITSIO reads back unchanged, including data
    # that is not a multiple of one FITS block.
    mktempdir() do dir
        cube = reshape(Float32.(1:60), 3, 4, 5)  # Julia (x, y, v)
        path = wrapper.write_rohsa_fits(joinpath(dir, "crop_rohsa.fits"), cube)
        @test filesize(path) % 2880 == 0
        @test VGT.read_fits_image(path) == cube
        @test wrapper.rohsa_input_fits_ok(path)
        # cfitsio would apply a BSCALE card to the data: such a file must not be used as ROHSA input.
        scaled = joinpath(dir, "scaled.fits")
        cp(path, scaled)
        open(scaled, "r+") do io
            seek(io, 6 * 80)  # replace the END card (7th) by BSCALE, then END
            write(io, rpad("BSCALE  =                  2.0", 80), rpad("END", 80))
        end
        @test !wrapper.rohsa_input_fits_ok(scaled)
        @test !wrapper.rohsa_input_fits_ok(joinpath(dir, "missing.fits.fz"))
    end
end
