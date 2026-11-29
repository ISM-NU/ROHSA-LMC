const MAD_NORMAL = 0.6744897501960817

# Region geometry is expressed in the source FITS coordinate system, while nx
# and ny are the dimensions written to ROHSA after optional spatial striding.
Base.@kwdef struct InputRegion
    label::String
    x0::Int
    y0::Int
    nx::Int
    ny::Int
    source_nx::Int = nx
    source_ny::Int = ny
    x_stride::Int = 1
    y_stride::Int = 1
end

function region_from_options(input::AbstractString, image_nx::Int, image_ny::Int, opts)
    crop_size = parse(Int, opts["crop-size"])
    spatial_stride = parse(Int, opts["spatial-stride"])
    spatial_stride >= 1 ||
        throw(ArgumentError("--spatial-stride must be >= 1, got $spatial_stride"))
    if crop_size <= 0
        # crop_size <= 0 means "use the full footprint"; stride can still reduce
        # the grid to make exploratory laptop runs feasible.
        nx = cld(image_nx, spatial_stride)
        ny = cld(image_ny, spatial_stride)
        return InputRegion(
            label=spatial_stride == 1 ? "full" : "full_stride$(spatial_stride)",
            x0=1,
            y0=1,
            nx=nx,
            ny=ny,
            source_nx=image_nx,
            source_ny=image_ny,
            x_stride=spatial_stride,
            y_stride=spatial_stride,
        )
    end

    crop_size <= min(image_nx, image_ny) ||
        throw(ArgumentError("--crop-size must fit inside input image dimensions ($image_nx, $image_ny)"))
    x0 = parse(Int, opts["crop-x0"])
    y0 = parse(Int, opts["crop-y0"])
    1 <= x0 <= image_nx - crop_size + 1 ||
        throw(ArgumentError("--crop-x0=$x0 does not fit crop size $crop_size inside image width $image_nx"))
    1 <= y0 <= image_ny - crop_size + 1 ||
        throw(ArgumentError("--crop-y0=$y0 does not fit crop size $crop_size inside image height $image_ny"))

    return InputRegion(
        label=spatial_stride == 1 ? @sprintf("crop_y%d_x%d", y0, x0) :
              @sprintf("crop_y%d_x%d_stride%d", y0, x0, spatial_stride),
        x0=x0,
        y0=y0,
        nx=cld(crop_size, spatial_stride),
        ny=cld(crop_size, spatial_stride),
        source_nx=crop_size,
        source_ny=crop_size,
        x_stride=spatial_stride,
        y_stride=spatial_stride,
    )
end

function maybe_reused_region(output_dir::AbstractString, opts, image_nx::Int, image_ny::Int)
    manifest_path = joinpath(output_dir, "manifest.toml")
    region_path = joinpath(output_dir, "region_selection.csv")
    (isfile(manifest_path) && isfile(region_path)) || return nothing
    manifest = TOML.parsefile(manifest_path)
    old_opts = get(manifest, "options", Dict{String, Any}())
    # Only reuse a previous region when the geometry-defining options match.
    # ROHSA parameters may change without changing the input selection.
    for key in ("input", "crop-size", "crop-x0", "crop-y0", "spatial-stride")
        string(get(old_opts, key, "")) == string(opts[key]) || return nothing
    end
    lines = readlines(region_path)
    length(lines) >= 2 || return nothing
    header = split(lines[1], ",")
    col(name) = something(findfirst(==(name), header), 0)
    needed = ["region", "x0", "y0", "nx", "ny"]
    all(col(name) > 0 for name in needed) || return nothing
    parts = split(lines[2], ",")
    region = InputRegion(
        label=parts[col("region")],
        x0=parse(Int, parts[col("x0")]),
        y0=parse(Int, parts[col("y0")]),
        nx=parse(Int, parts[col("nx")]),
        ny=parse(Int, parts[col("ny")]),
        source_nx=parse(Int, parts[col("nx")]),
        source_ny=parse(Int, parts[col("ny")]),
        x_stride=parse(Int, opts["spatial-stride"]),
        y_stride=parse(Int, opts["spatial-stride"]),
    )
    region.x0 + (region.nx - 1) * region.x_stride <= image_nx || return nothing
    region.y0 + (region.ny - 1) * region.y_stride <= image_ny || return nothing
    return region
end

function select_input_regions(input::AbstractString, image_nx::Int, image_ny::Int, opts; reuse::Bool)
    reused = reuse ? maybe_reused_region(opts["output-dir"], opts, image_nx, image_ny) : nothing
    reused !== nothing && return [reused]
    return [region_from_options(input, image_nx, image_ny, opts)]
end

function update_region_header!(header, region::InputRegion)
    # Preserve WCS for cropped and strided products by shifting the reference
    # pixel into the output grid and scaling pixel size by the stride.
    header["CRPIX1"] = Float64(header["CRPIX1"]) - (region.x0 - 1)
    header["CRPIX2"] = Float64(header["CRPIX2"]) - (region.y0 - 1)
    if region.x_stride != 1
        header["CRPIX1"] = 1.0 + (Float64(header["CRPIX1"]) - 1.0) / region.x_stride
        header["CDELT1"] = Float64(header["CDELT1"]) * region.x_stride
    end
    if region.y_stride != 1
        header["CRPIX2"] = 1.0 + (Float64(header["CRPIX2"]) - 1.0) / region.y_stride
        header["CDELT2"] = Float64(header["CDELT2"]) * region.y_stride
    end
    return header
end

function robust_channel_difference_noise(cube; max_samples::Int=2_000_000)
    # Adjacent-channel MAD gives a scalar RMS estimate without assuming the cube
    # is line-free; sqrt(2) converts difference noise back to per-channel noise.
    # Call this on the raw cube, before the ROHSA zero-clipping: pairs involving
    # a non-finite or exactly-zero voxel are mask/fill, not noise, and counting
    # them (or clipped negatives) biases sigma low by about an order of magnitude.
    nx, ny, nv = size(cube)
    total = nx * ny * max(nv - 1, 0)
    total == 0 && return NaN
    step = max(1, cld(total, max_samples))
    diffs = CartesianIndices((nx, ny, nv - 1))
    vals = Float64[]
    sizehint!(vals, min(total, max_samples))
    for n in 1:step:total
        i = diffs[n]
        a = cube[i]
        b = cube[i[1], i[2], i[3] + 1]
        (isfinite(a) && isfinite(b) && a != 0 && b != 0) || continue
        push!(vals, Float64(b) - Float64(a))
    end
    isempty(vals) && return NaN
    med = median(vals)
    sigma = median(abs.(vals .- med)) / MAD_NORMAL / sqrt(2)
    return sigma > 0 ? sigma : NaN
end

"""
    spectral_kernel_weights(name)

Normalized channel weights for `spectral_kernel` ("none", "hanning", or "gauss<s>" with
the Gaussian sigma `s` in channels, e.g. "gauss1", "gauss1.5"), truncated at ±4σ.
"""
function spectral_kernel_weights(name::AbstractString)
    name == "none" && return [1.0]
    name == "hanning" && return [0.25, 0.5, 0.25]
    if startswith(name, "gauss")
        s = tryparse(Float64, name[6:end])
        (s === nothing || s <= 0) && throw(ArgumentError("spectral_kernel `$name`: expected gauss<sigma in channels>"))
        h = ceil(Int, 4s)
        w = [exp(-0.5 * (i / s)^2) for i in -h:h]
        return w ./ sum(w)
    end
    throw(ArgumentError("Unknown spectral_kernel `$name` (none, hanning, gauss<sigma_chan>)"))
end

# White noise of rms σ has rms σ·sqrt(Σk²) after smoothing. The channel-difference
# estimator cannot measure this on a smoothed cube (neighbours become correlated and
# it reads 2-4x low), so ROHSA's noise must come from the raw cube times this factor.
spectral_kernel_noise_factor(w) = sqrt(sum(abs2, w))

# Equivalent Gaussian sigma of the kernel in channels: fitted line widths add it in
# quadrature (σ_fit² = σ_true² + σ_k² · Δv²); analyses must deconvolve with it.
spectral_kernel_sigma(w) = (h = length(w) ÷ 2; sqrt(sum(w[i + h + 1] * i^2 for i in -h:h)))

"""
    smooth_spectra(cube, w)

Convolve every spectrum (third axis) with the odd-length kernel `w`. Non-finite voxels
stay non-finite and are left out of their neighbours' sums; weights are renormalized
over the finite channels so the cube edges are not dimmed. Apply to the raw cube,
before zero-clipping: smoothing clipped data would bias faint channels upward.
"""
function smooth_spectra(cube::AbstractArray{T, 3}, w::AbstractVector) where {T}
    length(w) == 1 && return copy(cube)
    nx, ny, nv = size(cube)
    h = length(w) ÷ 2
    out = similar(cube)
    Threads.@threads for j in 1:ny
        for i in 1:nx, k in 1:nv
            v = cube[i, j, k]
            if !isfinite(v)
                out[i, j, k] = v
                continue
            end
            acc = 0.0
            wsum = 0.0
            for d in -h:h
                kk = k + d
                1 <= kk <= nv || continue
                x = cube[i, j, kk]
                isfinite(x) || continue
                acc += w[d + h + 1] * x
                wsum += w[d + h + 1]
            end
            out[i, j, k] = T(acc / wsum)
        end
    end
    return out
end

function read_region_cube(input::AbstractString, region::InputRegion)
    f = FITS(input)
    try
        _, _, nv = size(f[1])
        x_range = region.x0:region.x_stride:region.x0 + (region.nx - 1) * region.x_stride
        y_range = region.y0:region.y_stride:region.y0 + (region.ny - 1) * region.y_stride
        return Float32.(read(f[1], x_range, y_range, 1:nv))
    finally
        close(f)
    end
end

# ROHSA-FITS reads its input with cfitsio (read_fits): NAXIS1 = x, NAXIS2 = y, NAXIS3 = v, float32.
# cfitsio would apply BSCALE, BZERO and BLANK, and the file must be a plain (uncompressed) FITS.
const ROHSA_SCALING_KEYS = ("BSCALE", "BZERO", "BLANK")

# True when `path` can be handed to ROHSA-FITS as the input cube: 3D, BITPIX -32 and no scaling keys.
function rohsa_input_fits_ok(path::AbstractString)
    endswith(lowercase(path), ".fz") && return false
    isfile(path) || return false
    f = FITS(path)
    try
        hdu = f[1]
        header = read_header(hdu)
        return length(size(hdu)) == 3 && Int(header["BITPIX"]) == -32 &&
               !any(k -> haskey(header, k), ROHSA_SCALING_KEYS)
    finally
        close(f)
    end
end

# Minimal float32 FITS cube writer, one (x, y) plane per call of `plane_of`, so a cube that does not fit in
# memory can be written. The header carries only the structure (no WCS): ROHSA-FITS reads NAXIS1..3 and data.
function write_rohsa_fits(plane_of::Function, path::AbstractString, nx::Int, ny::Int, nv::Int)
    card(s) = rpad(s, 80)
    cards = [card("SIMPLE  =                    T"), card("BITPIX  =                  -32"),
             card("NAXIS   =                    3"), card(@sprintf("NAXIS1  = %20d", nx)),
             card(@sprintf("NAXIS2  = %20d", ny)), card(@sprintf("NAXIS3  = %20d", nv)), card("END")]
    header = join(cards)
    header *= " "^(mod(-length(header), 2880))
    nbytes = 4 * nx * ny * nv
    open(path, "w") do io
        write(io, header)
        buf = Vector{Float32}(undef, nx * ny)
        for k in 1:nv
            plane = plane_of(k)
            size(plane) == (nx, ny) || throw(ArgumentError("plane $k is $(size(plane)), expected $((nx, ny))"))
            copyto!(buf, plane)
            buf .= hton.(buf)  # FITS data are big-endian
            write(io, buf)
        end
        write(io, zeros(UInt8, mod(-nbytes, 2880)))
    end
    return path
end

write_rohsa_fits(path::AbstractString, cube::AbstractArray{<:Real, 3}) =
    write_rohsa_fits(k -> view(cube, :, :, k), path, size(cube)...)

function estimate_streamed_noise(input::AbstractString, region::InputRegion; max_samples::Int=2_000_000)
    f = FITS(input)
    vals = Float64[]
    try
        _, _, nv = size(f[1])
        total_diffs = region.nx * region.ny * max(nv - 1, 0)
        # Streamed full-footprint runs avoid materializing the cube. Subsampling
        # the channel differences keeps the RMS estimate bounded in memory.
        sample_step = max(1, cld(total_diffs, max_samples))
        counter = 0
        sizehint!(vals, min(total_diffs, max_samples))
        for y_out in 1:region.ny
            y_src = region.y0 + (y_out - 1) * region.y_stride
            row = Float32.(read(f[1], region.x0:region.x_stride:region.x0 + (region.nx - 1) * region.x_stride,
                                y_src:y_src, 1:nv))
            for x in 1:region.nx, k in 1:(nv - 1)
                counter += 1
                counter % sample_step == 0 || continue
                a = row[x, 1, k]
                b = row[x, 1, k + 1]
                if isfinite(a) && isfinite(b) && a != 0 && b != 0
                    push!(vals, Float64(b) - Float64(a))
                end
            end
        end
    finally
        close(f)
    end
    isempty(vals) && return NaN
    med = median(vals)
    sigma = median(abs.(vals .- med)) / MAD_NORMAL / sqrt(2)
    return sigma > 0 ? sigma : NaN
end

# Streamed variant for runs that do not keep the cube: reads one channel plane of the region at a time
# from the source FITS and writes it as one plane of the ROHSA-FITS input (peak memory one plane, not the
# cube). Chosen over a row-wise writer because the FITS data are stored plane by plane (x fastest, then y,
# then v), so each plane is a single contiguous append.
function write_streamed_cube_fits(input::AbstractString, path::AbstractString, region::InputRegion;
                                  clip_negative::Bool=true)
    f = FITS(input)
    try
        x_range = region.x0:region.x_stride:region.x0 + (region.nx - 1) * region.x_stride
        y_range = region.y0:region.y_stride:region.y0 + (region.ny - 1) * region.y_stride
        _, _, nv = size(f[1])
        write_rohsa_fits(path, region.nx, region.ny, nv) do k
            # Same rule as the in-memory path (clean_voxel).
            clean_voxel.(Float32.(read(f[1], x_range, y_range, k:k)[:, :, 1]), clip_negative)
        end
    finally
        close(f)
    end
    return path
end

# The noise map is a 2D float32 FITS (NAXIS1 = x, NAXIS2 = y), as ROHSA-FITS reads it (read_fits2D).
function write_rms_map(rms_path::AbstractString, nx::Int, ny::Int, sigma::Real)
    return write_rms_map(rms_path, fill(Float64(sigma), nx, ny))
end

# Per-pixel version: sigma[x, y] (Julia order). NaN, Inf or <= 0 become 0, which ROHSA treats as "no data term"
# for that pixel at the full-resolution level (mod_optimize.f90: std_map > 0 test).
function write_rms_map(rms_path::AbstractString, sigma::AbstractMatrix{<:Real})
    m = Float32[(isfinite(v) && v > 0) ? Float32(v) : 0.0f0 for v in sigma]
    VGT.write_fits(rms_path, m)
    return rms_path
end

# The noise cube is a float32 FITS with the shape of the crop (NAXIS1 = x, NAXIS2 = y, NAXIS3 = v), as ROHSA-FITS
# reads the data cube. NaN and values <= 0 become 0 (no weight at the full-resolution level); +Inf is kept (a voxel
# without information at every level).
function write_noise_cube(path::AbstractString, sigma::AbstractArray{<:Real,3})
    VGT.write_fits(path, Float32[v > 0 ? Float32(v) : 0.0f0 for v in sigma])
    return path
end

function read_noise_cube(path::AbstractString, region, nv::Int)
    s = VGT.read_fits_image(path)
    ndims(s) == 3 && size(s) == (region.nx, region.ny, nv) ||
        throw(ArgumentError("noise_cube $path is $(size(s)), the crop is $((region.nx, region.ny, nv))"))
    return s
end

function read_noise_map(path::AbstractString, region)
    m = Float64.(VGT.read_fits_image(path))
    size(m) == (region.nx, region.ny) ||
        throw(ArgumentError("noise_map $path is $(size(m)), the crop is $((region.nx, region.ny))"))
    return m
end

# NaN/Inf become 0 (ROHSA needs finite values). Negative voxels become 0 only when
# clip_negative: upstream ROHSA does not require it, and clipping zero-mean noise
# leaves a positive pedestal (mean ~0.4 sigma per channel) that ROHSA fits with
# broad components, which dominates noise-only areas such as most of a CO cube.
clean_voxel(v, clip_negative::Bool) = !isfinite(v) ? 0.0f0 : (clip_negative && v < 0 ? 0.0f0 : Float32(v))

function write_region_products(input::AbstractString, header, region::InputRegion, region_dir::AbstractString;
                               retain_cube::Bool=true, write_region_fits::Bool=true,
                               fits_extension::AbstractString=".fits",
                               spectral_kernel::AbstractString="none",
                               clip_negative::Bool=true,
                               noise_map::AbstractString="",
                               noise_cube::AbstractString="",
                               regul::Bool=true,
                               holdout_mask::AbstractString="")
    if !isempty(noise_cube)
        isempty(noise_map) || throw(ArgumentError("noise_cube and noise_map are alternatives: set one"))
        spectral_kernel == "none" ||
            throw(ArgumentError("noise_cube is not supported with a spectral_kernel (smoothing correlates the noise)"))
        regul || throw(ArgumentError("noise_cube needs regul = true: the data term of a fit without regularisation uses no noise"))
    end
    mkpath(region_dir)
    kernel = spectral_kernel_weights(spectral_kernel)
    kernel_sigma_chan = spectral_kernel_sigma(kernel)
    region_header = deepcopy(header)
    update_region_header!(region_header, region)
    if length(kernel) > 1
        region_header["SPKERNEL"] = spectral_kernel
        region_header["SPKSIGCH"] = kernel_sigma_chan
    end
    clip_negative || (region_header["CLIPNEG"] = false)
    fits_ext = VGT.normalize_fits_extension(fits_extension)
    fits_path = joinpath(region_dir, string(region.label, fits_ext))
    # Deriving products or visuals needs the cube later; preflight-style runs can
    # stream directly to the ROHSA input FITS to avoid a second full cube in memory.
    cube = retain_cube || write_region_fits ? read_region_cube(input, region) : nothing
    if cube !== nothing
        sigma = robust_channel_difference_noise(cube)  # raw cube, before clipping
        if length(kernel) > 1
            cube = smooth_spectra(cube, kernel)
            sigma *= spectral_kernel_noise_factor(kernel)
        end
        cube .= clean_voxel.(cube, clip_negative)
        write_region_fits && VGT.write_fits(fits_path, cube; header=region_header)
        # The region FITS is the ROHSA input when it is a plain float32 cube without BSCALE/BZERO/BLANK
        # (cfitsio would apply them); otherwise write a separate clean copy.
        if write_region_fits && rohsa_input_fits_ok(fits_path)
            rohsa_input_path = fits_path
        else
            rohsa_input_path = write_rohsa_fits(joinpath(region_dir, string(region.label, "_rohsa.fits")), cube)
        end
    else
        length(kernel) == 1 ||
            throw(ArgumentError("spectral_kernel needs the cube in memory; set write_region_fits = true"))
        rohsa_input_path = write_streamed_cube_fits(input, joinpath(region_dir, string(region.label, "_rohsa.fits")),
                                                    region; clip_negative=clip_negative)
        sigma = estimate_streamed_noise(input, region)
    end
    isfinite(sigma) || (sigma = 1.0)
    rms_path = joinpath(region_dir, "rms_map.fits")
    if isempty(noise_map) && isempty(holdout_mask)
        write_rms_map(rms_path, region.nx, region.ny, sigma)
    else
        m = isempty(noise_map) ? fill(Float64(sigma), region.nx, region.ny) : read_noise_map(noise_map, region)
        good = filter(v -> isfinite(v) && v > 0, m)
        sigma = isempty(good) ? sigma : median(good)  # reported level; ROHSA uses the map
        isempty(holdout_mask) || (m[read_noise_map(holdout_mask, region) .!= 0] .= 0.0)
        write_rms_map(rms_path, m)
    end
    noise_cube_path = ""
    if !isempty(noise_cube)
        s = read_noise_cube(noise_cube, region, Int(region_header["NAXIS3"]))
        isempty(holdout_mask) || (s[read_noise_map(holdout_mask, region) .!= 0, :] .= 0)
        noise_cube_path = write_noise_cube(joinpath(region_dir, "noise_cube.fits"), s)
    end
    return (; fits_path, rohsa_input_path, rms_path, noise_cube_path, sigma, header=region_header, cube, kernel_sigma_chan)
end
