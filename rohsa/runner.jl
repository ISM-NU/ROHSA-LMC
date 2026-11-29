upstream_rohsa_source_dir() = joinpath(@__DIR__, "upstream", "ROHSA-FITS")
upstream_rohsa_binary() = joinpath(upstream_rohsa_source_dir(), "src", "ROHSA")

# The binary is a build product (not in git): rebuild it when it is missing or
# older than a Fortran source, header or the Makefile, as hpc/irgetas/rohsa.slurm does.
function rohsa_binary_stale(bin::AbstractString, src_dir::AbstractString)
    isfile(bin) || return true
    built = mtime(bin)
    is_source(f) = endswith(f, ".f") || endswith(f, ".f90") || endswith(f, ".h") || f == "Makefile"
    return any(f -> is_source(f) && mtime(joinpath(src_dir, f)) > built, readdir(src_dir))
end

# `make` arguments for the ROHSA-FITS Makefile. Laptop and CI: gfortran with the system cfitsio. On Irgetas the
# job script (hpc/irgetas/rohsa.slurm) builds with ifort itself; set ROHSA_FC to build there from Julia too.
function rohsa_make_cmd(src_dir)
    fc = get(ENV, "ROHSA_FC", "gfortran")
    Sys.which(fc) === nothing &&
        throw(ArgumentError("No $fc found. Install gfortran and libcfitsio-dev, or build $(upstream_rohsa_binary()) manually."))
    return Cmd(`make clean all FC=$fc OUT=ROHSA`, dir=src_dir)
end

function ensure_rohsa_binary()
    bin = upstream_rohsa_binary()
    rohsa_binary_stale(bin, dirname(bin)) || return abspath(bin)
    source_dir = upstream_rohsa_source_dir()
    isdir(source_dir) ||
        throw(ArgumentError("Bundled upstream ROHSA source not found at $source_dir"))
    # Build only the nested upstream source; do not look for or mutate any
    # system-wide ROHSA checkout.
    run(rohsa_make_cmd(joinpath(source_dir, "src")))
    isfile(bin) || throw(ErrorException("ROHSA build completed but binary was not found at $bin"))
    return abspath(bin)
end

# A finished run must leave one FITS cube (x, y, 3N) of finite float32 values. cfitsio does not report write
# errors to ROHSA, so a truncated or partly written file is possible.
function check_rohsa_output(out_path::AbstractString, expected_size)
    isfile(out_path) || throw(ErrorException("ROHSA did not write expected output $out_path"))
    if endswith(lowercase(out_path), ".fits")
        data = VGT.read_fits_image(out_path)
        size(data) == Tuple(expected_size) ||
            throw(ErrorException("ROHSA output $out_path has size $(size(data)), expected $(Tuple(expected_size)) (x, y, 3N)"))
        all(isfinite, data) ||
            throw(ErrorException("ROHSA output $out_path contains $(count(!isfinite, data)) non-finite values"))
    end
    return nothing
end

# Runs in `region_dir` so the stray `fort.11` file ROHSA-FITS writes lands in the run directory.
function run_rohsa(rohsa_bin::String, params_path::String, out_path::String, reuse::Bool;
                   expected_size=nothing, dir::AbstractString=dirname(abspath(params_path)))
    if reuse && isfile(out_path)
        return "reused"
    end
    # A stale output must not pass the existence check below if this run fails to write.
    rm(out_path; force=true)
    run(Cmd(`$rohsa_bin $(abspath(params_path))`; dir))
    expected_size === nothing ? isfile(out_path) || throw(ErrorException("ROHSA did not write expected output $out_path")) :
                                check_rohsa_output(out_path, expected_size)
    return "ran"
end

function rohsa_run_label(n_gauss::Int, opts)
    candidate_id = get(opts, "candidate-id", "")
    return isempty(candidate_id) ? "rohsa_n$(n_gauss)" : "rohsa_$(candidate_id)"
end

function run_rohsa_decomposition_stage!(region_dir, region, region_products, n_gauss::Int, opts, rohsa_bin::String, reuse::Bool)
    candidate_id = get(opts, "candidate-id", "")
    run_label = rohsa_run_label(n_gauss, opts)
    params_name = isempty(candidate_id) ? "parameters_n$(n_gauss).txt" : "$(run_label)_parameters.txt"
    timeout_name = isempty(candidate_id) ? "timestep_n$(n_gauss).dat" : "$(run_label)_timestep.dat"
    params_path = joinpath(region_dir, params_name)
    rohsa_out = joinpath(region_dir, "$(run_label).fits")
    timeout_path = joinpath(region_dir, timeout_name)
    # Parameter files are regenerated on every attempt so trace files always
    # capture the current TOML options, even when a fitted output is reused.
    write_rohsa_parameters(params_path, region_products.rohsa_input_path, region_products.rms_path,
                           rohsa_out, timeout_path, n_gauss, opts;
                           noise_cube_path=region_products.noise_cube_path)
    status = run_rohsa(rohsa_bin, params_path, rohsa_out, reuse;
                       expected_size=(region.nx, region.ny, 3n_gauss), dir=region_dir)
    trace_path = joinpath(region_dir, "$(run_label)_run_trace.toml")
    open(trace_path, "w") do io
        TOML.print(io, Dict(
            "stage" => "rohsa_decomposition",
            "region" => region.label,
            "n_gauss" => n_gauss,
            "candidate_id" => candidate_id,
            "status" => status,
            "rohsa_input" => region_products.rohsa_input_path,
            "rms_map" => region_products.rms_path,
            "noise_cube" => region_products.noise_cube_path,
            "parameters" => params_path,
            "rohsa_output" => rohsa_out,
            # ROHSA-FITS writes the timestep file only with save_grid = true.
            "timeout" => timeout_path,
            "timeout_written" => parse_bool(opts["save-grid"]),
            "config" => rohsa_trace_config(opts, n_gauss),
        ); sorted=true)
    end
    return (; params_path, rohsa_out, timeout_path, trace_path, status, run_label, candidate_id)
end
