using Printf

const GIB = 1024.0^3

function rohsa_padded_side(nx::Int, ny::Int)
    side = max(nx, ny)
    side <= 1 && return 1
    # Upstream ROHSA pads spatial grids to a square power-of-two hierarchy.
    return 2 ^ ceil(Int, log2(side))
end

function rohsa_memory_estimate(nx::Int, ny::Int, nv::Int, n_gauss::Int, m::Int; noise_cube::Bool=false)
    padded = rohsa_padded_side(nx, ny)
    original_pixels = nx * ny
    padded_pixels = padded * padded
    n_beta = 3 * n_gauss * padded_pixels + n_gauss

    # This is a conservative model of the largest ROHSA-FITS arrays, plus L-BFGS-B workspace. It is a
    # launch guard, not a profiler, and must stay an upper bound of the real peak.
    # The float32 copy read by cfitsio is freed after conversion to the float64 `data` (patch 0011), so
    # it only adds to the load-time peak (12 bytes per voxel), which the later peak exceeds.
    data_original = 8 * nv * original_pixels
    data_padded = 8 * nv * padded_pixels
    grid_params = 8 * 3 * n_gauss * padded_pixels
    bounds_and_beta = 8 * 5 * n_beta
    lbfgs_work = 8 * (2 * m * n_beta + 5 * n_beta + 11 * m * m + 8 * m)
    # Every call of the cost routines f_g_cube_fast and f_g_cube_fast_norm (mod_optimize.f90) allocates a
    # residual cube (nv x ny x nx, float64) plus `params` and `deriv` (3N x ny x nx each), at the level
    # being fitted; the last level is the padded full grid. Counting them at the padded size covers all
    # levels (the coarser ones are smaller).
    residual_cube = 8 * nv * padded_pixels
    cost_params_deriv = 2 * 8 * 3 * n_gauss * padded_pixels
    # Float32 output cube (x, y, 3N) and its float64 source `grid_params` at the original size, plus
    # the small ny x nx maps of the cost routines (conv_*, image_*, fpix, std_map).
    output_arrays = (4 + 8) * 3 * n_gauss * original_pixels
    small_maps = 8 * 20 * padded_pixels

    # Noise cube (mod_rohsa): sigma at the original size and on the padded grid during the descent, then
    # the weights of one level. At the last level the weights replace sigma in place, so two data-sized
    # cubes (original and padded) are an upper bound of every stage.
    noise_cubes = noise_cube ? 8 * nv * (original_pixels + padded_pixels) : 0

    lower_bound = data_original + data_padded + grid_params + bounds_and_beta +
                  lbfgs_work + residual_cube + cost_params_deriv + output_arrays + small_maps + noise_cubes
    peak = ceil(Int, lower_bound * 1.15)
    return (;
        nx,
        ny,
        nv,
        n_gauss,
        m,
        padded_side=padded,
        data_original,
        data_padded,
        grid_params,
        residual_cube,
        cost_params_deriv,
        lbfgs_work,
        lower_bound,
        peak,
        peak_gib=peak / GIB,
    )
end

function memory_budget_gib(opts)
    fraction = parse(Float64, opts["safe-memory-fraction"])
    0 < fraction <= 1 ||
        throw(ArgumentError("--safe-memory-fraction must be in (0, 1], got $(opts["safe-memory-fraction"])"))
    raw = opts["memory-gb"]
    # Keep automatic budgets below physical RAM so the Fortran optimizer has
    # room for allocator overhead and the Julia wrapper.
    base = lowercase(string(raw)) == "auto" ? Sys.total_memory() / GIB : parse(Float64, raw)
    base > 0 || throw(ArgumentError("--memory-gb must be positive or auto"))
    return base * fraction
end

function suggested_spatial_stride(image_nx::Int, image_ny::Int, nv::Int, n_gauss::Int, m::Int, budget_gib::Real)
    # Return the smallest stride that fits the configured budget so exploratory
    # runs preserve as much spatial resolution as the preflight estimate allows.
    for stride in 1:128
        nx = cld(image_nx, stride)
        ny = cld(image_ny, stride)
        rohsa_memory_estimate(nx, ny, nv, n_gauss, m).peak_gib <= budget_gib && return stride
    end
    return 128
end

function format_gib(bytes::Integer)
    return @sprintf("%.1f GiB", bytes / GIB)
end
