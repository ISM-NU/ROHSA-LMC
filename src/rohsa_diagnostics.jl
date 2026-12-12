# Diagnostics of one ROHSA decomposition, in the form Marchal and co-authors use to judge a fit (Marchal et al. 2019
# Sect. 3.3.1 and Fig. 16; Taank et al. 2022 Sect. 3.3-3.4, Eq. 1 and 5, Fig. 3 and 5): per-Gaussian maps of column,
# centre and width, the column-weighted sigma-mu histogram, the model spectra of every Gaussian at a pixel, the mean
# chi-square per channel, and how much each Gaussian's width varies over the map.
#
# Standard library only (Statistics), so the test runs in CI without the private VGT.jl. Layout as
# read_rohsa_parameters: params (3N, nx, ny) = amplitude, centre and width per Gaussian, centres zero-based channels,
# widths in channels; cubes (nx, ny, nv). dv is the channel width in km/s and v0 the velocity of channel 0.

using Statistics

"""
    gaussian_maps(params; dv=1.0, v0=0.0) -> (; column, mu, sigma)

Per-Gaussian maps, each (nx, ny, N): column = amplitude x width x sqrt(2 pi) x dv (K km/s for a cube in K), centre
velocity v0 + dv mu, width dv sigma (km/s for dv in km/s). A Gaussian with zero amplitude has column 0.
"""
function gaussian_maps(params; dv::Real=1.0, v0::Real=0.0)
    n = size(params, 1) ÷ 3
    nx, ny = size(params, 2), size(params, 3)
    column = zeros(nx, ny, n); mu = zeros(nx, ny, n); sigma = zeros(nx, ny, n)
    for g in 1:n, y in 1:ny, x in 1:nx
        a, m, s = params[3g - 2, x, y], params[3g - 1, x, y], params[3g, x, y]
        column[x, y, g] = a * s * sqrt(2pi) * abs(dv)
        mu[x, y, g] = v0 + dv * m
        sigma[x, y, g] = abs(dv) * s
    end
    return (; column, mu, sigma)
end

"""
    sigma_mu_histogram(params, mu_edges, sigma_edges; dv=1.0, v0=0.0, mask=nothing) -> Matrix

Column-weighted 2-D histogram of every Gaussian of every pixel (Marchal et al. 2019 Fig. 16, Taank et al. 2022 Fig. 5):
entry [i, j] is the column (K km/s) of the Gaussians with centre velocity in mu_edges[i]..mu_edges[i+1] and width in
sigma_edges[j]..sigma_edges[j+1] (km/s; left-closed bins, the last bin closed). `mask` (nx, ny) keeps pixels where true.
"""
function sigma_mu_histogram(params, mu_edges::AbstractVector, sigma_edges::AbstractVector;
                            dv::Real=1.0, v0::Real=0.0, mask=nothing)
    m = gaussian_maps(params; dv, v0)
    h = zeros(length(mu_edges) - 1, length(sigma_edges) - 1)
    nx, ny, n = size(m.column)
    for g in 1:n, y in 1:ny, x in 1:nx
        (mask === nothing || mask[x, y]) || continue
        c = m.column[x, y, g]
        c > 0 || continue
        i = _bin(mu_edges, m.mu[x, y, g]); j = _bin(sigma_edges, m.sigma[x, y, g])
        (i == 0 || j == 0) && continue
        h[i, j] += c
    end
    return h
end

function _bin(edges, v)
    (isfinite(v) && edges[1] <= v <= edges[end]) || return 0
    v == edges[end] && return length(edges) - 1
    return searchsortedlast(edges, v)
end

"""
    gaussian_spectra(params, x, y, nv) -> Matrix (nv, N)

The model spectrum of each Gaussian at pixel (x, y) on channels 0..nv-1; their row sum is the model spectrum.
"""
function gaussian_spectra(params, x::Integer, y::Integer, nv::Integer)
    n = size(params, 1) ÷ 3
    out = zeros(nv, n)
    for g in 1:n
        a, m, s = params[3g - 2, x, y], params[3g - 1, x, y], max(params[3g, x, y], 1e-6)
        for k in 1:nv
            out[k, g] = a * exp(-((k - 1 - m)^2) / (2s^2))
        end
    end
    return out
end

"""
    rohsa_model_cube(params, nv) -> Array{Float64,3} (nx, ny, nv)

Sum of all Gaussians on channels 0..nv-1.
"""
function rohsa_model_cube(params, nv::Integer)
    n = size(params, 1) ÷ 3
    nx, ny = size(params, 2), size(params, 3)
    out = zeros(nx, ny, nv)
    Threads.@threads for y in 1:ny
        for x in 1:nx, g in 1:n
            a, m, s = params[3g - 2, x, y], params[3g - 1, x, y], max(params[3g, x, y], 1e-6)
            a == 0 && continue
            @inbounds for k in 1:nv
                out[x, y, k] += a * exp(-((k - 1 - m)^2) / (2s^2))
            end
        end
    end
    return out
end

"""
    window_channels(vel, windows; tol=0.05) -> Vector{Int}

Indices (1-based, sorted, unique) of the channels whose centre velocity lies in any `(a, b)` window, in either order.
Windows quote their edges to 0.1 km/s, so a centre within `tol` km/s outside an edge still belongs to the window
(a centre at -45.37 km/s is in the window ending at -45.4).
"""
function window_channels(vel::AbstractVector{<:Real}, windows; tol::Real=0.05)
    chans = Int[]
    for (a, b) in windows
        append!(chans, [k for k in eachindex(vel) if min(a, b) - tol <= vel[k] <= max(a, b) + tol])
    end
    return sort(unique(chans))
end

"""
    line_free_noise(cube, channels) -> Matrix (nx, ny)

Standard deviation (ddof 1) of each pixel's spectrum over the given channel indices (1-based), the line-free noise.
"""
function line_free_noise(cube, channels::AbstractVector{<:Integer})
    nx, ny = size(cube, 1), size(cube, 2)
    out = fill(NaN, nx, ny)
    for y in 1:ny, x in 1:nx
        v = [Float64(cube[x, y, k]) for k in channels if isfinite(cube[x, y, k])]
        length(v) >= 2 && (out[x, y] = std(v))
    end
    return out
end

"""
    smooth_map(m, sigma_px) -> Matrix

Gaussian smoothing (standard deviation sigma_px pixels, truncated at 4 sigma) of a 2-D map that ignores non-finite
pixels: each output pixel is the weighted mean of the finite pixels around it. NaN where no finite pixel is in reach.
"""
function smooth_map(m::AbstractMatrix, sigma_px::Real)
    sigma_px > 0 || return Float64.(m)
    r = ceil(Int, 4sigma_px)
    k = [exp(-0.5 * (i / sigma_px)^2) for i in -r:r]
    v = map(x -> isfinite(x) ? Float64(x) : 0.0, m); w = map(x -> isfinite(x) ? 1.0 : 0.0, m)
    conv(a, dim) = begin
        out = zeros(size(a))
        n = size(a, dim)
        for I in CartesianIndices(a)
            i = I[dim]; s = 0.0
            for (j, kj) in zip(-r:r, k)
                1 <= i + j <= n || continue
                J = dim == 1 ? CartesianIndex(i + j, I[2]) : CartesianIndex(I[1], i + j)
                s += kj * a[J]
            end
            out[I] = s
        end
        out
    end
    num = conv(conv(v, 1), 2); den = conv(conv(w, 1), 2)
    return [d > 0 ? n / d : NaN for (n, d) in zip(num, den)]
end

"""
    brightness_noise(sigma_e, model; tsys) -> Array (nx, ny, nv)

Radiometer noise that grows with brightness, sigma_e (1 + T / tsys) (Taank et al. 2022 Eq. 1), with T the model
brightness (K) and sigma_e a number or an (nx, ny) map. tsys = Inf (or 0) gives sigma_e everywhere.
"""
function brightness_noise(sigma_e, model; tsys::Real)
    t = (tsys == 0 || !isfinite(tsys)) ? Inf : Float64(tsys)
    nx, ny, nv = size(model)
    out = Array{Float64}(undef, nx, ny, nv)
    for k in 1:nv, y in 1:ny, x in 1:nx
        s = sigma_e isa Real ? sigma_e : sigma_e[x, y]
        out[x, y, k] = s * (1 + max(model[x, y, k], 0.0) / t)
    end
    return out
end

"""
    emission_mask(cube, sigma_e; nsig=5) -> BitMatrix

Pixels whose spectrum summed over its finite channels exceeds nsig sigma_e sqrt(channels).
"""
function emission_mask(cube, sigma_e; nsig::Real=5)
    nx, ny, nv = size(cube)
    m = falses(nx, ny)
    for y in 1:ny, x in 1:nx
        s = 0.0; n = 0
        for k in 1:nv
            v = cube[x, y, k]; isfinite(v) || continue
            s += v; n += 1
        end
        se = sigma_e isa Real ? sigma_e : sigma_e[x, y]
        m[x, y] = n > 0 && isfinite(se) && s > nsig * se * sqrt(n)
    end
    return m
end

"""
    chi2_per_channel(cube, model, noise, mask) -> Vector (nv)

Taank et al. 2022 Eq. 5: per channel the mean over the masked pixels of ((data - model) / noise)^2. `noise` is a number,
an (nx, ny) map or an (nx, ny, nv) cube. Non-finite data and noise <= 0 are skipped.
"""
function chi2_per_channel(cube, model, noise, mask)
    nx, ny, nv = size(cube)
    out = zeros(nv)
    for k in 1:nv
        s = 0.0; n = 0
        for y in 1:ny, x in 1:nx
            mask[x, y] || continue
            d = cube[x, y, k]; isfinite(d) || continue
            sg = noise isa Real ? noise : ndims(noise) == 2 ? noise[x, y] : noise[x, y, k]
            (isfinite(sg) && sg > 0) || continue
            s += ((d - model[x, y, k]) / sg)^2; n += 1
        end
        out[k] = n > 0 ? s / n : NaN
    end
    return out
end

"""
    signal_channels(cube, mask; frac=0.05) -> Vector{Int}

Channels where the mean data spectrum over the masked pixels is at least `frac` of its peak: the range of interest
over which the chi-square is averaged.
"""
function signal_channels(cube, mask; frac::Real=0.05)
    nv = size(cube, 3)
    mean_spec = fill(NaN, nv)                 # NaN for a channel with no finite masked voxel (a blank channel)
    for k in 1:nv
        s = 0.0; n = 0
        for y in axes(cube, 2), x in axes(cube, 1)
            (mask[x, y] && isfinite(cube[x, y, k])) || continue
            s += cube[x, y, k]; n += 1
        end
        n > 0 && (mean_spec[k] = s / n)
    end
    peak = maximum(filter(isfinite, mean_spec))
    return [k for k in 1:nv if isfinite(mean_spec[k]) && mean_spec[k] >= frac * peak]
end

"""
    width_spread(params; dv=1.0, mask=nothing) -> (; spread, share)

Per Gaussian: spread = column-weighted standard deviation of its width over the pixels where it holds column, divided by
its column-weighted mean width (0 when the Gaussian keeps one width everywhere); share = its part of the total model
column. NaN spread for a Gaussian with no column.
"""
function width_spread(params; dv::Real=1.0, mask=nothing)
    m = gaussian_maps(params; dv)
    nx, ny, n = size(m.column)
    spread = fill(NaN, n); col = zeros(n)
    for g in 1:n
        w = 0.0; s1 = 0.0; s2 = 0.0
        for y in 1:ny, x in 1:nx
            (mask === nothing || mask[x, y]) || continue
            c = m.column[x, y, g]; c > 0 || continue
            w += c; s1 += c * m.sigma[x, y, g]; s2 += c * m.sigma[x, y, g]^2
        end
        col[g] = w
        if w > 0
            mu = s1 / w
            spread[g] = sqrt(max(s2 / w - mu^2, 0.0)) / mu
        end
    end
    tot = sum(col)
    return (; spread, share=tot > 0 ? col ./ tot : col)
end

"""
    narrow_share(params, cut_kms; dv=1.0, mask=nothing) -> Float64

Column in Gaussians narrower than cut_kms over the total model column, over the masked pixels.
"""
function narrow_share(params, cut_kms::Real; dv::Real=1.0, mask=nothing)
    m = gaussian_maps(params; dv)
    nar = 0.0; tot = 0.0
    nx, ny, n = size(m.column)
    for g in 1:n, y in 1:ny, x in 1:nx
        (mask === nothing || mask[x, y]) || continue
        c = m.column[x, y, g]; c > 0 || continue
        tot += c
        m.sigma[x, y, g] < cut_kms && (nar += c)
    end
    return tot > 0 ? nar / tot : NaN
end

"""
    skewness(values) -> Float64

Sample skewness of the finite values (NaN for fewer than one distinct value).
"""
function skewness(values)
    vals = [Float64(v) for v in values if isfinite(v)]
    isempty(vals) && return NaN
    m = mean(vals)
    s = std(vals)
    s == 0 && return NaN
    return mean(((vals .- m) ./ s).^3)
end
