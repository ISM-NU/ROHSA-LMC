using DrWatson
Base.exit_on_sigint(false)
quickactivate(@__DIR__, "RohsaLMC")

using Printf
using Statistics
using VGT
using RohsaLMC
using CairoMakie

# Diagnostics of finished ROHSA fits, as Marchal and co-authors judge a decomposition (src/rohsa_diagnostics.jl):
# per-Gaussian mosaics of column, centre and width; the column-weighted sigma-mu histogram; spectra with every Gaussian
# overlaid; the mean chi-square per channel (Taank et al. 2022 Eq. 5) and its mean over the signal channels; residual
# maps in channel windows; each Gaussian's width spread; residual skewness; the narrow share.
#
#   julia --project=. rohsa/cli/diagnostics.jl --jobs <jobs.tsv> [--figures 1]
#
# jobs.tsv, one fit per line, tab-separated, no header:
#   name  cube  rohsa_dat  n_gauss  out_dir  noise  tsys_k  rms_map
# cube = the cube ROHSA fitted (FITS, the region file); rohsa_dat = rohsa_n<N>.dat (.zst is read through zstd);
# noise = "linefree:<v1>:<v2>[,<v1>:<v2>...]" (km/s windows, channel centres within 0.05 km/s: per-pixel variance with ddof 1 over those channels,
# smoothed with an 8-pixel Gaussian, square root; smoothing the variance, not the std, keeps it unbiased, and a
# smoothed map avoids the chi-square inflation of a noisy per-pixel noise, about (n-1)/(n-3) for n channels) or
# "sigma:<K>" (one value); tsys_k = T_sys of the brightness term
# sigma_e (1 + model / T_sys), 0 for none; rms_map = the rms_map.dat ROHSA used ("" to skip the second chi-square).
#
# Writes <out_dir>/diag.json, chi2_per_channel.csv and, with --figures 1, mosaics.png, sigma_mu.png, spectra.png,
# chi2.png, residual_windows.png. A fit whose diag.json exists is skipped. Exact zeros in the cube are blank channels and
# count as missing data everywhere.

const NARROW_CUTS = (2.03, 3.0)          # km/s: the project's cut (Doppler temperature 500 K) and the wider one
const USED_SHARE = 0.01                  # a Gaussian "holds column" above this share of the model column
const NOISE_SMOOTH_PX = 8.0              # Gaussian sigma of the noise-map smoothing (as the MW reference-tile record)

function parse_opts(args)
    o = Dict("--jobs" => "", "--figures" => "0")
    iseven(length(args)) || throw(ArgumentError("options come in pairs"))
    for i in 1:2:length(args)
        haskey(o, args[i]) || throw(ArgumentError("unknown option $(args[i])"))
        o[args[i]] = args[i + 1]
    end
    isempty(o["--jobs"]) && throw(ArgumentError("--jobs is required"))
    return o["--jobs"], o["--figures"] == "1"
end

function read_dat(path, n, nx, ny)
    endswith(path, ".zst") || return read_rohsa_parameters(path, n, nx, ny)
    tmp = tempname() * ".dat"
    try
        run(pipeline(`zstd -q -dc $path`; stdout=tmp))
        return read_rohsa_parameters(tmp, n, nx, ny)
    finally
        rm(tmp; force=true)
    end
end

function read_rms_map(path, nx, ny)
    m = fill(NaN, nx, ny)
    for (i, line) in enumerate(eachline(path))
        i == 1 && continue
        f = split(line)
        m[parse(Int, f[2]) + 1, parse(Int, f[1]) + 1] = parse(Float64, f[3])
    end
    return m
end

function sigma_e_map(cube, vel, spec)
    kind, val = split(spec, ":"; limit=2)
    kind == "sigma" && return parse(Float64, val), Int[]
    kind == "linefree" || throw(ArgumentError("noise must be linefree:... or sigma:..., not $spec"))
    chans = Int[]
    for w in split(val, ",")
        a, b = parse.(Float64, split(w, ":"))
        # Windows quote channel centres to 0.1 km/s, so a centre within 0.05 km/s of an edge belongs to the window.
        append!(chans, [k for k in eachindex(vel) if min(a, b) - 0.05 <= vel[k] <= max(a, b) + 0.05])
    end
    chans = sort(unique(chans))
    length(chans) >= 2 || throw(ArgumentError("fewer than two line-free channels in $spec"))
    return sqrt.(smooth_map(line_free_noise(cube, chans) .^ 2, NOISE_SMOOTH_PX)), chans
end

json_val(v::AbstractString) = "\"" * replace(v, "\\" => "\\\\", "\"" => "\\\"") * "\""
json_val(v::Bool) = v ? "true" : "false"
json_val(v::Integer) = string(v)
json_val(v::Real) = isfinite(v) ? repr(Float64(v)) : "null"
json_val(v::Nothing) = "null"
json_val(v::AbstractVector) = "[" * join(json_val.(v), ", ") * "]"
json_val(d::AbstractDict) = "{" * join(["$(json_val(string(k))): $(json_val(v))" for (k, v) in d], ", ") * "}"

function spectrum_pixels(column, mask)
    nx, ny = size(column)
    edge = min(16, nx ÷ 8, ny ÷ 8)          # 16 px from the edge (as the MW reference-tile record), less on small maps
    ok = [(x, y) for x in 1 + edge:nx - edge, y in 1 + edge:ny - edge if mask[x, y]]
    isempty(ok) && return Tuple{Int,Int}[]
    vals = [column[x, y] for (x, y) in ok]
    return [ok[argmin(abs.(vals .- quantile(vals, q)))] for q in (0.05, 0.25, 0.5, 0.75, 0.95)]
end

function diagnose(job, figures::Bool)
    name, cubepath, dat, nstr, out, noise, tsysstr, rms = job
    isfile(joinpath(out, "diag.json")) && return println("skip $name (done)")
    n = parse(Int, nstr); tsys = parse(Float64, tsysstr)
    mkpath(out)
    hdr = read_fits_header(cubepath)
    cube = Float64.(read_fits_image(cubepath))
    nx, ny, nv = size(cube)
    vel, _ = velocity_axis_kms(hdr, nv)
    dv = vel[2] - vel[1]; v0 = vel[1]
    params = read_dat(dat, n, nx, ny)
    model = rohsa_model_cube(params, nv)
    se, lf = sigma_e_map(cube, vel, noise)
    cube[cube .== 0] .= NaN               # exact zeros are blank channels (no data), as in the production scorer
    mask = emission_mask(cube, se)
    sig = signal_channels(cube, mask)
    noise1 = brightness_noise(se, model; tsys)
    c1 = chi2_per_channel(cube, model, noise1, mask)
    c2 = isempty(rms) ? fill(NaN, nv) : chi2_per_channel(cube, model, read_rms_map(rms, nx, ny), mask)
    res = [cube[x, y, k] - model[x, y, k] for x in 1:nx, y in 1:ny, k in 1:nv if mask[x, y] && isfinite(cube[x, y, k])]
    ws = width_spread(params; dv, mask)
    used = findall(>=(USED_SHARE), ws.share)
    maps = gaussian_maps(params; dv, v0)
    D = Dict{String, Any}(
        "name" => name, "n_gauss" => n, "nx" => nx, "ny" => ny, "nv" => nv, "dv_kms" => dv, "v0_kms" => v0,
        "noise" => noise, "tsys_k" => tsys, "sigma_e_median" => median(filter(isfinite, vec(se isa Real ? [se] : se))),
        "emission_pixels" => count(mask), "signal_channels" => [sig[1], sig[end]], "signal_channel_count" => length(sig),
        "chi2_t22_mean" => mean(c1[sig]), "chi2_fit_noise_mean" => mean(c2[sig]),
        "chi2_t22_all_channels_mean" => mean(filter(isfinite, c1)),
        "linefree_channels" => lf .- 1,
        # The chi-square in the line-free channels themselves: 1 for a noise map that describes the residual there;
        # above 1 when the residual holds more than noise (a baseline offset, model wings), which the rule's 1 ignores.
        "chi2_linefree_mean" => isempty(lf) ? NaN : mean(c1[lf]),
        "chi2_t22_mean_over_linefree" => isempty(lf) ? NaN : mean(c1[sig]) / mean(c1[lf]),
        "residual_skewness" => RohsaLMC.skewness(res), "residual_rms_k" => sqrt(mean(res .^ 2)),
        "model_over_data" => sum(model[mask, :]) / sum(filter(isfinite, cube[mask, :])),
        "width_spread" => ws.spread, "gaussian_share" => ws.share, "used_components" => length(used),
        "width_spread_median" => isempty(used) ? NaN : median(ws.spread[used]),
        "gaussian_mean_sigma_kms" => [sum(maps.column[:, :, g] .* maps.sigma[:, :, g]) / max(sum(maps.column[:, :, g]), eps())
                                      for g in 1:n],
        "gaussian_mean_mu_kms" => [sum(maps.column[:, :, g] .* maps.mu[:, :, g]) / max(sum(maps.column[:, :, g]), eps())
                                   for g in 1:n])
    for c in NARROW_CUTS
        D["narrow_share_$(c)"] = narrow_share(params, c; dv, mask)          # keys narrow_share_2.03, narrow_share_3.0
    end
    open(joinpath(out, "diag.json"), "w") do io
        println(io, json_val(D))
    end
    open(joinpath(out, "chi2_per_channel.csv"), "w") do io
        println(io, "channel,velocity_kms,chi2_t22,chi2_fit_noise,signal")
        for k in 1:nv
            @printf(io, "%d,%.4f,%.6g,%.6g,%d\n", k - 1, vel[k], c1[k], c2[k], k in sig)
        end
    end
    figures && make_figures(out, name, cube, model, params, maps, mask, se, vel, c1, c2, sig, ws)
    @printf("%s: N %d, chi2 %.4f (fit noise %.4f), skew %.3f, narrow %.4f, width spread %.3f, used %d\n", name, n,
            D["chi2_t22_mean"], D["chi2_fit_noise_mean"], D["residual_skewness"], D["narrow_share_2.03"],
            D["width_spread_median"], D["used_components"])
end

function make_figures(out, name, cube, model, params, maps, mask, se, vel, c1, c2, sig, ws)
    nx, ny, n = size(maps.column)
    order = sortperm([sum(maps.column[:, :, g] .* maps.mu[:, :, g]) / max(sum(maps.column[:, :, g]), eps()) for g in 1:n])
    # Mosaics: one column per Gaussian (sorted by mean velocity), rows column / centre / width.
    fig = Figure(size=(220 * n + 120, 700))
    for (j, g) in enumerate(order)
        held = maps.column[:, :, g] .> 0
        for (i, (m, lab, cmap)) in enumerate(((maps.column, "column (K km/s)", :magma), (maps.mu, "mu (km/s)", :balance),
                                              (maps.sigma, "sigma (km/s)", :viridis)))
            img = ifelse.(held, m[:, :, g], NaN)
            ax = Axis(fig[i, j]; aspect=DataAspect(), title=i == 1 ? @sprintf("G%d %.0f%% s%.2f", g, 100ws.share[g], ws.spread[g]) : "")
            hidedecorations!(ax)
            vals = filter(isfinite, vec(img))
            lo, hi = isempty(vals) ? (0.0, 1.0) : (quantile(vals, 0.02), quantile(vals, 0.98))
            cr = hi > lo + 1e-6 * max(abs(lo), 1.0) ? (lo, hi) : (lo - 1e-3 * max(abs(lo), 1.0), lo + 1e-3 * max(abs(lo), 1.0))
            heatmap!(ax, img; colormap=cmap, colorrange=cr)
            j == 1 && (ax.ylabel = lab; ax.ylabelvisible = true)
        end
    end
    Label(fig[0, :], "$name: per-Gaussian maps (title: Gaussian, share of column, relative width spread)")
    save(joinpath(out, "mosaics.png"), fig)
    # Column-weighted sigma-mu histogram.
    me = range(vel[1], vel[end]; length=min(length(vel), 120) + 1)
    sedges = range(0, maximum(maps.sigma[maps.column .> 0]; init=1.0) * 1.02; length=81)
    h = sigma_mu_histogram(params, collect(me), collect(sedges); dv=vel[2] - vel[1], v0=vel[1], mask)
    fig = Figure(size=(900, 600))
    ax = Axis(fig[1, 1]; xlabel="centre velocity mu (km/s)", ylabel="width sigma (km/s)",
              title="$name: column-weighted sigma-mu histogram")
    hm = heatmap!(ax, collect(me), collect(sedges), ifelse.(h .> 0, log10.(h), NaN); colormap=:viridis)
    hlines!(ax, [2.03]; color=:white, linestyle=:dash)
    Colorbar(fig[1, 2], hm; label="log10 column (K km/s)")
    save(joinpath(out, "sigma_mu.png"), fig)
    # Spectra at the 5/25/50/75/95th percentile of the model column, every Gaussian overlaid.
    pix = spectrum_pixels(dropdims(sum(maps.column; dims=3); dims=3), mask)
    fig = Figure(size=(1500, 600))
    for (j, (x, y)) in enumerate(pix)
        gs = gaussian_spectra(params, x, y, length(vel))
        ax = Axis(fig[1, j]; title="pixel ($x, $y)", xlabel="v (km/s)", ylabel=j == 1 ? "T (K)" : "")
        stairs!(ax, vel, cube[x, y, :]; color=:black, step=:center)
        for g in 1:size(gs, 2)
            maximum(gs[:, g]) > 0 || continue
            lines!(ax, vel, gs[:, g]; color=maps.sigma[x, y, g] < 2.03 ? :dodgerblue3 : :darkorange, linewidth=1)
        end
        lines!(ax, vel, vec(sum(gs; dims=2)); color=:red, linewidth=1.5)
        axr = Axis(fig[2, j]; xlabel="v (km/s)", ylabel=j == 1 ? "data - model (K)" : "")
        stairs!(axr, vel, cube[x, y, :] .- vec(sum(gs; dims=2)); color=:gray30, step=:center)
    end
    Label(fig[0, :], "$name: data (black), model (red), Gaussians narrower than 2.03 km/s (blue) and wider (orange)")
    save(joinpath(out, "spectra.png"), fig)
    # Chi-square per channel.
    fig = Figure(size=(900, 450))
    ax = Axis(fig[1, 1]; xlabel="v (km/s)", ylabel="mean chi-square over emission pixels",
              title="$name: chi-square per channel (Taank et al. 2022 Eq. 5)")
    vspan!(ax, [vel[sig[1]]], [vel[sig[end]]]; color=(:gray, 0.15))
    lines!(ax, vel, c1; color=:black, label="brightness noise")
    all(isnan, c2) || lines!(ax, vel, c2; color=:gray50, linestyle=:dash, label="noise the fit used")
    hlines!(ax, [1.0]; color=:red)
    axislegend(ax; position=:rt)
    save(joinpath(out, "chi2.png"), fig)
    # Residual maps: data - model summed over 5-channel windows across the signal range, in noise units.
    wins = [sig[i:min(i + 4, end)] for i in 1:5:length(sig)]
    nw = min(length(wins), 12)
    pick = wins[round.(Int, range(1, length(wins); length=nw))]
    fig = Figure(size=(260 * min(nw, 6), 280 * cld(nw, 6) + 60))
    for (i, w) in enumerate(pick)
        r = dropdims(sum(cube[:, :, w] .- model[:, :, w]; dims=3); dims=3) ./ (se .* sqrt(length(w)))
        ax = Axis(fig[cld(i, 6), mod1(i, 6)]; aspect=DataAspect(), title=@sprintf("%.0f..%.0f km/s", vel[w[1]], vel[w[end]]))
        hidedecorations!(ax)
        heatmap!(ax, r; colormap=:balance, colorrange=(-4, 4))
    end
    Label(fig[0, :], "$name: residual (data - model) summed over 5 channels, in units of its noise; colour -4..4")
    save(joinpath(out, "residual_windows.png"), fig)
end

function main(args=ARGS)
    jobs, figures = parse_opts(args)
    for line in eachline(jobs)
        isempty(strip(line)) && continue
        f = split(line, '\t')
        length(f) == 8 || throw(ArgumentError("jobs line needs 8 tab-separated fields: $line"))
        try
            diagnose(f, figures)
        catch err
            println(stderr, "FAILED $(f[1]): ", sprint(showerror, err))
        end
    end
end

main()
