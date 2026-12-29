# A ROHSA fit must not silently use a wrong setting or fit missing data as gas:
# 1. A config that does not set regul_grad_adjoint, or turns the width term on without naming its form, is refused
#    with a message that says what to write.
# 2. A config that names them writes the same ROHSA namelist as before they were required.
# 3. With missing_data left out, pixels and channels set to 0 or to NaN give the same fit byte for byte and carry no
#    data term. NaN between a pixel's first and last channel with data, which ROHSA cannot leave out, is refused.
using FITSIO
using Random
using Test
using RohsaLMC: read_rohsa_parameters

@testset "ROHSA config guard" begin
    wrapper = Module(:RohsaConfigGuard)
    Base.include(wrapper, joinpath(@__DIR__, "..", "rohsa", "cli", "preprocess.jl"))

    nv, nx, ny, ng = 80, 32, 32, 3
    base = """
    [input]
    input = "cube.fits"
    output_dir = "out"
    crop_size = 0
    crop_x0 = 1
    crop_y0 = 1
    reuse = false
    write_visuals = false
    clip_negative = false

    [rohsa]
    n_gauss = [$ng]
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
    ub_sig = 100.0
    init_option = "mean"
    maxiter_init = 15000
    maxiter = 200
    m = 10
    noise = true
    regul = true
    descent = true
    lstd = 1
    ustd = 10
    iprint = -1
    iprint_init = -1
    save_grid = false
    """
    gradient = "regul_grad_adjoint = false\n"
    load(text) = mktempdir() do dir
        path = joinpath(dir, "rohsa.toml")
        write(path, text)
        wrapper.load_rohsa_config(path)
    end

    @testset "settings without a safe default" begin
        @test_throws "regul_grad_adjoint = false" load(base)
        wide = replace(base, "lambda_var_sig = 0.0" => "lambda_var_sig = 10.0") * gradient
        @test_throws "norm_var = false" load(wide)
        @test_throws "only the un-normalised" load(wide * "norm_var = true\n")
        @test load(wide * "norm_var = false\n").lambda_var_sig == 10.0
        swept = base * gradient * "\n[auto_config]\nenabled = true\nlambda_var_sig = [0.0, 10.0]\n"
        @test_throws "norm_var = false" load(swept)
        @test_throws "missing_data = \"zero\"" load(replace(base, "noise = true" => "noise = false") * gradient)
    end

    @testset "a named setting writes the same namelist" begin
        cfg = load(base * gradient * "norm_var = false\n")
        cand = only(wrapper.resolved_rohsa_candidates(cfg))
        mktempdir() do dir
            path = wrapper.write_rohsa_parameters(joinpath(dir, "p.txt"), "cube.bin", "rms.dat", "out.dat", "t.dat",
                                                  cfg, cand)
            text = read(path, String)
            @test !occursin("norm_var", text) && !occursin("regul_grad_adjoint", text)
            @test !occursin("filename_range", text)
        end
    end

    if Sys.which("gfortran") === nothing || Sys.which("make") === nothing
        @test_skip "gfortran or make not available"
    else
        @testset "blank pixels and channels carry no data" begin
            mktempdir() do dir
                build = joinpath(dir, "src")
                mkpath(build)
                src = joinpath(@__DIR__, "..", "rohsa", "upstream", "ROHSA", "src")
                for f in readdir(src)
                    (endswith(f, ".f") || endswith(f, ".f90") || endswith(f, ".h") || f == "Makefile") &&
                        cp(joinpath(src, f), joinpath(build, f))
                end
                run(pipeline(Cmd(`make all`; dir=build); stdout=devnull, stderr=devnull))

                gauss(v, a, mu, s) = a * exp(-(v - mu)^2 / (2s^2))
                truth = [gauss(v, 3.0, 30.0 + 0.15x, 3.0) + gauss(v, 1.5, 50.0 - 0.1y, 2.0)
                         for x in 1:nx, y in 1:ny, v in 1:nv]
                observed = Float32.(truth .+ 0.1 .* randn(MersenneTwister(12), nx, ny, nv))
                # A corner without data, and channels 1-28 missing in half of the field (they cut the first line).
                blank = falses(nx, ny, nv)
                blank[1:6, 1:6, :] .= true
                blank[17:end, :, 1:28] .= true
                nodata = falses(nx, ny)
                nodata[1:6, 1:6] .= true
                cube_with(v) = (c = copy(observed); c[blank] .= v; c)

                header = FITSHeader(
                    ["SIMPLE", "BITPIX", "NAXIS", "NAXIS1", "NAXIS2", "NAXIS3",
                     "CRPIX1", "CRPIX2", "CRPIX3", "CRVAL1", "CRVAL2", "CRVAL3", "CDELT1", "CDELT2", "CDELT3"],
                    [true, -32, 3, nx, ny, nv, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0], fill("", 15))
                region = wrapper.InputRegion(label="full", x0=1, y0=1, nx=nx, ny=ny)

                # The wrapper's input files and namelist, then ROHSA itself. Returns (output bytes, model cube).
                function fit(name, cube, cfg)
                    out = joinpath(dir, name)
                    path = joinpath(dir, "$name.fits")
                    FITS(path, "w") do f
                        write(f, cube, header=header)
                    end
                    p = wrapper.write_region_products(path, header, region, out; missing_data=cfg.missing_data,
                                                      clip_negative=cfg.clip_negative)
                    cand = only(wrapper.resolved_rohsa_candidates(cfg))
                    dat = joinpath(out, "out.dat")
                    params = wrapper.write_rohsa_parameters(joinpath(out, "parameters.txt"), p.rohsa_input_path,
                                                            p.rms_path, dat, joinpath(out, "timestep.dat"), cfg, cand;
                                                            range_path=p.range_path)
                    cmd = addenv(Cmd(`$(joinpath(build, "ROHSA")) $params`; dir=out), "OMP_NUM_THREADS" => "2")
                    run(pipeline(cmd; stdout=joinpath(out, "stdout.log"), stderr=joinpath(out, "stderr.log")))
                    q = read_rohsa_parameters(dat, ng, nx, ny)
                    fitted = zeros(nx, ny, nv)  # not `model`: a name shared with the block around would be one variable
                    for y in 1:ny, x in 1:nx, g in 1:ng, v in 1:nv
                        fitted[x, y, v] += gauss(v - 1, q[3g - 2, x, y], q[3g - 1, x, y], max(q[3g, x, y], 1e-6))
                    end
                    return read(dat), fitted
                end

                unnamed = load(base * gradient)
                @test unnamed.missing_data == "skip"
                zeros_out, model = fit("zeros", cube_with(0.0f0), unnamed)
                nan_out, _ = fit("nan", cube_with(NaN32), unnamed)
                @test zeros_out == nan_out
                _, full = fit("full", observed, unnamed)
                _, as_data = fit("as_data", cube_with(0.0f0),
                                 load(replace(base, "reuse = false" => "reuse = false\nmissing_data = \"zero\"") *
                                      gradient))

                # Known answer: the noise-free cube. In the half that lost channels, the fit that leaves them out is
                # about as close as the fit of the whole cube; the one that takes the zeros as data is not.
                half = [x >= 17 && !nodata[x, y] for x in 1:nx, y in 1:ny]
                err(m) = sqrt(sum(abs2, (m .- truth)[half, :]) / (count(half) * nv))
                @test err(model) <= 1.25 * err(full)
                @test err(as_data) > 1.5 * err(model)
                # Pixels without data: pinned at 0 when their zeros are data, filled by the smoothing term otherwise.
                @test maximum(abs, as_data[nodata, :]) < 0.05
                @test 0.5 < sum(model[nodata, :]) / sum(truth[nodata, :]) < 1.5

                holed = copy(observed)
                holed[10, 10, 40] = NaN32
                @test_throws "NaN channels between" fit("holed", holed, unnamed)
            end
        end
    end
end
