upstream_rohsa_source_dir() = joinpath(@__DIR__, "upstream", "ROHSA")
upstream_rohsa_binary() = joinpath(upstream_rohsa_source_dir(), "src", "ROHSA")

# The binary is a build product (not in git): rebuild it when it is missing or
# older than a Fortran source, header or the Makefile, as hpc/irgetas/rohsa.slurm does.
function rohsa_binary_stale(bin::AbstractString, src_dir::AbstractString)
    isfile(bin) || return true
    built = mtime(bin)
    is_source(f) = endswith(f, ".f") || endswith(f, ".f90") || endswith(f, ".h") || f == "Makefile"
    return any(f -> is_source(f) && mtime(joinpath(src_dir, f)) > built, readdir(src_dir))
end

function ensure_rohsa_binary()
    bin = upstream_rohsa_binary()
    rohsa_binary_stale(bin, dirname(bin)) || return abspath(bin)
    source_dir = upstream_rohsa_source_dir()
    isdir(source_dir) ||
        throw(ArgumentError("Bundled upstream ROHSA source not found at $source_dir"))
    src_dir = joinpath(source_dir, "src")
    # Build only the nested upstream source; do not look for or mutate any
    # system-wide ROHSA checkout.
    if Sys.which("gfortran") !== nothing
        run(Cmd(`make clean all`, dir=src_dir))
    else
        throw(ArgumentError("No gfortran found. Install gfortran or build $(upstream_rohsa_binary()) manually."))
    end
    isfile(bin) || throw(ErrorException("ROHSA build completed but binary was not found at $bin"))
    return abspath(bin)
end

function run_rohsa(rohsa_bin::String, params_path::String, out_path::String, reuse::Bool)
    if reuse && isfile(out_path)
        return "reused"
    end
    run(`$rohsa_bin $params_path`)
    isfile(out_path) || throw(ErrorException("ROHSA did not write expected output $out_path"))
    return "ran"
end

function rohsa_run_label(cand::RohsaCandidate)
    return isempty(cand.id) ? "rohsa_n$(cand.n_gauss)" : "rohsa_$(cand.id)"
end

# The start grid of a run (config option init_params): the path with "{region}" and "{run}" filled in, or "" without
# one. A grid of the wrong size would make ROHSA stop on a read error far from the cause, so the row count is checked
# here: one row per Gaussian per pixel. ROHSA reads every line of the file as a row, so a file with comment lines (the
# header of ROHSA's own output) is staged as a rows-only copy in stage_dir (stage_rohsa_start) and that path returned.
function resolve_init_params(cfg::RohsaConfig, region, cand::RohsaCandidate; stage_dir::AbstractString = "")
    isempty(cfg.init_params) && return ""
    path = replace(cfg.init_params, "{region}" => region.label, "{run}" => rohsa_run_label(cand))
    isfile(path) || throw(ArgumentError("init_params file not found: $path"))
    rows = count(l -> !isempty(strip(l)) && !startswith(strip(l), "#"), eachline(path))
    expected = cand.n_gauss * region.nx * region.ny
    rows == expected ||
        throw(ArgumentError("init_params $path has $rows rows; N = $(cand.n_gauss) on $(region.nx) x $(region.ny) needs $expected"))
    return stage_rohsa_start(path, isempty(stage_dir) ? dirname(abspath(path)) : stage_dir;
                             name = "$(rohsa_run_label(cand))_start.dat")
end

function run_rohsa_decomposition_stage!(region_dir, region, region_products, cfg::RohsaConfig, cand::RohsaCandidate,
                                        rohsa_bin::String)
    n_gauss = cand.n_gauss
    candidate_id = cand.id
    run_label = rohsa_run_label(cand)
    params_name = isempty(candidate_id) ? "parameters_n$(n_gauss).txt" : "$(run_label)_parameters.txt"
    timeout_name = isempty(candidate_id) ? "timestep_n$(n_gauss).dat" : "$(run_label)_timestep.dat"
    params_path = joinpath(region_dir, params_name)
    rohsa_out = joinpath(region_dir, "$(run_label).dat")
    timeout_path = joinpath(region_dir, timeout_name)
    # Parameter files are regenerated on every attempt so trace files always
    # capture the current TOML options, even when a fitted output is reused.
    init_path = resolve_init_params(cfg, region, cand; stage_dir=region_dir)
    write_rohsa_parameters(params_path, region_products.rohsa_input_path, region_products.rms_path,
                           rohsa_out, timeout_path, cfg, cand; range_path=region_products.range_path, init_path)
    status = run_rohsa(rohsa_bin, params_path, rohsa_out, cfg.reuse)
    trace_path = joinpath(region_dir, "$(run_label)_run_trace.toml")
    trace = Dict(
        "stage" => "rohsa_decomposition",
        "region" => region.label,
        "n_gauss" => n_gauss,
        "candidate_id" => candidate_id,
        "status" => status,
        "rohsa_input" => region_products.rohsa_input_path,
        "rms_map" => region_products.rms_path,
        "parameters" => params_path,
        "rohsa_output" => rohsa_out,
        "timeout" => timeout_path,
        "config" => rohsa_trace_config(cfg, cand),
    )
    # Only with missing_data = "skip" (the default); a "zero" run has no range file.
    isempty(region_products.range_path) || (trace["live_channel_range"] = region_products.range_path)
    isempty(init_path) || (trace["init_params_file"] = init_path)
    open(io -> TOML.print(io, trace; sorted=true), trace_path, "w")
    return (; params_path, rohsa_out, timeout_path, trace_path, status, run_label, candidate_id)
end
