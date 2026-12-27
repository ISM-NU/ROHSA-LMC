# Start points for a ROHSA fit. ROHSA normally starts from the mean-spectrum fit and climbs the 2^n levels of the
# hierarchical descent. With `init_grid = .true.` and `fileinit` (already in upstream ROHSA, mod_rohsa.f90) it skips
# the descent and runs only the full-resolution level from a parameter grid in the format of its own output file
# (rows "y x A mean sigma", 0-based pixels, `mean` counted from channel 1). `write_rohsa_start` writes that file from
# a parameter cube; `upsample_rohsa_parameters` moves the parameters of a fit of a coarser cube to a finer grid.
#
# Standard library only (Printf), so the test runs in CI without the private VGT.jl. Layout as read_rohsa_parameters:
# params (3N, nx, ny) = amplitude, centre, width of each Gaussian in turn, centres zero-based channels, widths in
# channels.

using Printf

"""
    stage_rohsa_start(path, dir; name = "start.dat") -> path

The start file ROHSA can read. ROHSA's `read_output` (`init_grid`) takes every line of `fileinit` as a parameter row,
so the comment header that ROHSA writes at the top of its own output (`save_process`) stops it with a read error.
A file of rows only is returned as it is; otherwise its rows are copied, unchanged, to `joinpath(dir, name)` and that
path is returned, so the `.dat` of any earlier run works as a start.
"""
function stage_rohsa_start(path::AbstractString, dir::AbstractString; name::AbstractString = "start.dat")
    lines = readlines(path)
    is_row(l) = !isempty(strip(l)) && !startswith(strip(l), "#")
    all(is_row, lines) && return path
    out = joinpath(dir, name)
    abspath(out) == abspath(path) && throw(ArgumentError("staged start would overwrite its source: $path"))
    mkpath(dir)
    open(io -> foreach(l -> println(io, l), filter(is_row, lines)), out, "w")
    return out
end

"""
    write_rohsa_start(path, params) -> path

Write `params` (3N, nx, ny; centres zero-based channels, as `read_rohsa_parameters` returns them) as a ROHSA start
file for `fileinit` (`init_grid = .true.`). The inverse of `read_rohsa_parameters`: reading the file back returns
`params` to 17 digits. Throws on a non-finite value, since ROHSA would start from it and never leave it.
"""
function write_rohsa_start(path::AbstractString, params::AbstractArray{<:Real, 3})
    np, nx, ny = size(params)
    np % 3 == 0 && np > 0 || throw(ArgumentError("first dimension must be 3N, got $np"))
    all(isfinite, params) || throw(ArgumentError("start parameters must be finite"))
    ng = np ÷ 3
    open(path, "w") do io
        # ROHSA reads rows in y, x, Gaussian order and counts the centre from channel 1.
        for y in 1:ny, x in 1:nx, g in 1:ng
            @printf(io, "%d %d %.17g %.17g %.17g\n", y - 1, x - 1,
                    params[3g - 2, x, y], params[3g - 1, x, y] + 1.0, params[3g, x, y])
        end
    end
    return path
end

# Cell-centred linear interpolation along one axis: fine cell i of n sits at coarse coordinate
# (i - 1/2) m / n + 1/2 (1-based, clamped to the ends). For n = 2m this is the 3/4, 1/4 weighting of the
# `upsample = 'bilinear'` option of the descent (patch 0017).
function _interp_axis(A::AbstractArray, d::Int, n::Int)
    m = size(A, d)
    sz = collect(size(A)); sz[d] = n
    C = Array{Float64}(undef, Tuple(sz))
    for i in 1:n
        u = clamp((i - 0.5) * m / n + 0.5, 1.0, Float64(m))
        lo = min(floor(Int, u), m)
        hi = min(lo + 1, m)
        w = u - lo
        selectdim(C, d, i) .= (1 - w) .* selectdim(A, d, lo) .+ w .* selectdim(A, d, hi)
    end
    return C
end

"""
    rohsa_channel_map(v_coarse, v_fine) -> (; scale, offset)

Channel conversion between two uniform velocity axes (any one velocity unit). A centre `c` (zero-based channel of the
coarse cube) is channel `offset + scale * c` of the fine cube, a width `s` in coarse channels is `scale * s` fine
channels, with `scale = dv_coarse / dv_fine` and `offset = (v_coarse[1] - v_fine[1]) / dv_fine`. Pass the result's
fields to `upsample_rohsa_parameters`.
"""
function rohsa_channel_map(v_coarse::AbstractVector{<:Real}, v_fine::AbstractVector{<:Real})
    length(v_coarse) > 1 && length(v_fine) > 1 || throw(ArgumentError("each velocity axis needs two channels"))
    dvc = (v_coarse[end] - v_coarse[1]) / (length(v_coarse) - 1)
    dvf = (v_fine[end] - v_fine[1]) / (length(v_fine) - 1)
    return (; scale = dvc / dvf, offset = (v_coarse[1] - v_fine[1]) / dvf)
end

"""
    upsample_rohsa_parameters(params, nx, ny; channel_scale=1.0, channel_offset=0.0) -> Array{Float64,3}

Move the Gaussian parameters of a fit on a coarse map to a finer `nx` x `ny` map (both at least the coarse size).

Space: each of the 3N parameter planes is interpolated linearly in x, then in y, with cell-centred coordinates and the
ends clamped (fine cell i of n at coarse coordinate (i - 1/2) m / n + 1/2). Any ratio works, not only 2. For a map
twice as large this is the `upsample = 'bilinear'` start of ROHSA's own descent. Gaussians are interpolated by
index, as in ROHSA: where the labelling of the components swaps between neighbouring pixels the result mixes them.

Channels (when the fine cube has other channels than the coarse one; see `rohsa_channel_map`): a centre c becomes
`channel_offset + channel_scale * c` and a width s becomes `channel_scale * s`. Amplitudes are brightness values and
stay as they are. Defaults leave the channel axis unchanged. The Fortran keeps the widths and amplitudes inside
its bounds (`lb_sig`, `ub_sig`, the amplitude cap) on its own by projecting the start point.
"""
function upsample_rohsa_parameters(params::AbstractArray{<:Real, 3}, nx::Integer, ny::Integer;
                                   channel_scale::Real=1.0, channel_offset::Real=0.0)
    np, mx, my = size(params)
    np % 3 == 0 || throw(ArgumentError("first dimension must be 3N, got $np"))
    nx >= mx && ny >= my || throw(ArgumentError("target $nx x $ny is smaller than the source $mx x $my"))
    channel_scale > 0 || throw(ArgumentError("channel_scale must be positive"))
    out = _interp_axis(_interp_axis(params, 2, nx), 3, ny)
    out[2:3:end, :, :] .= channel_offset .+ channel_scale .* out[2:3:end, :, :]
    out[3:3:end, :, :] .*= channel_scale
    return out
end
