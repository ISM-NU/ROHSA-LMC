# Diagnostics of a ROHSA decomposition (src/rohsa_diagnostics.jl) on synthetic Gaussians with known answers.
# Standard library only, so it runs in CI without VGT.jl.
using Test

module DiagUnderTest
include(joinpath(@__DIR__, "..", "src", "rohsa_diagnostics.jl"))
end
const DG = DiagUnderTest

# Two Gaussians on a 6 x 4 map, 40 channels: G1 broad (sigma 5 channels) everywhere, G2 narrow (sigma 1.5) only for
# x <= 3, with zero amplitude elsewhere. Centres zero-based channels, as read_rohsa_parameters returns them.
function synthetic(; nx=6, ny=4)
    p = zeros(6, nx, ny)
    for y in 1:ny, x in 1:nx
        p[1:3, x, y] .= (2.0, 18.0, 5.0)
        p[4:6, x, y] .= (x <= 3 ? 3.0 : 0.0, 22.0, 1.5)
    end
    return p
end

@testset "rohsa diagnostics" begin
    p = synthetic()
    dv, v0 = 0.5, -10.0

    @testset "per-Gaussian maps" begin
        m = DG.gaussian_maps(p; dv, v0)
        @test m.column[2, 3, 1] ≈ 2.0 * 5.0 * sqrt(2pi) * dv
        @test m.column[5, 1, 2] == 0
        @test m.mu[1, 1, 2] ≈ v0 + dv * 22
        @test m.sigma[1, 1, 2] ≈ 1.5 * dv
    end

    @testset "column-weighted sigma-mu histogram" begin
        m = DG.gaussian_maps(p; dv, v0)
        h = DG.sigma_mu_histogram(p, collect(-10.0:1.0:10.0), collect(0.0:0.25:5.0); dv, v0)
        @test sum(h) ≈ sum(m.column)                       # every Gaussian lands in a bin
        i1 = searchsortedlast(-10.0:1.0:10.0, v0 + dv * 18); j1 = searchsortedlast(0.0:0.25:5.0, 5.0 * dv)
        @test h[i1, j1] ≈ sum(m.column[:, :, 1])           # the broad Gaussian's whole column in one bin
        mask = falses(6, 4); mask[1, 1] = true
        @test sum(DG.sigma_mu_histogram(p, collect(-10.0:1.0:10.0), collect(0.0:0.25:5.0); dv, v0, mask)) ≈
              sum(m.column[1, 1, :])
    end

    @testset "model spectra and cube" begin
        cube = DG.rohsa_model_cube(p, 40)
        gs = DG.gaussian_spectra(p, 2, 3, 40)
        @test vec(sum(gs; dims=2)) ≈ cube[2, 3, :]
        @test gs[19, 1] ≈ 2.0                              # peak of G1 at zero-based channel 18
        @test sum(gs[:, 2]) ≈ 3.0 * 1.5 * sqrt(2pi) atol = 1e-6
    end

    @testset "chi-square per channel (Taank et al. 2022 Eq. 5)" begin
        model = DG.rohsa_model_cube(p, 40)
        sigma = 0.3
        offs = [0.5 + 0.05k for k in 1:40]                 # residual = offs[k] sigma in every pixel of channel k
        data = model .+ sigma .* reshape(offs, 1, 1, :)
        mask = trues(6, 4)
        @test DG.chi2_per_channel(data, model, sigma, mask) ≈ offs .^ 2
        @test DG.chi2_per_channel(data, model, fill(sigma, 6, 4), mask) ≈ offs .^ 2
        # Brightness noise: sigma (1 + T / tsys) with T the model; tsys 0 means no growth.
        nz = DG.brightness_noise(sigma, model; tsys=10.0)
        @test nz[2, 3, 19] ≈ sigma * (1 + model[2, 3, 19] / 10)
        @test DG.brightness_noise(sigma, model; tsys=0) ≈ fill(sigma, size(model))
        @test all(DG.chi2_per_channel(data, model, nz, mask) .<= offs .^ 2 .+ 1e-12)
    end

    @testset "masks, signal channels and line-free noise" begin
        model = DG.rohsa_model_cube(p, 40)
        data = copy(model)
        for (k, v) in enumerate((0.1, -0.1, 0.2, -0.2)); data[:, :, k] .= v; end
        noise = DG.line_free_noise(data, 1:4)
        @test noise[1, 1] ≈ sqrt(sum(abs2, [0.1, -0.1, 0.2, -0.2] .- 0) / 3) atol = 1e-6
        mask = DG.emission_mask(model, 0.01)
        @test all(mask)
        @test isempty(setdiff(DG.signal_channels(model, mask; frac=0.5), 15:28))
        @test 22 + 1 in DG.signal_channels(model, mask; frac=0.5)
        blank = copy(model); blank[:, :, 1:3] .= NaN        # blank channels carry no data
        @test DG.signal_channels(blank, mask; frac=0.5) == DG.signal_channels(model, mask; frac=0.5)
    end

    @testset "line-free window tolerance" begin
        # Channel centres sit 0.03 km/s inside the 0.1 km/s grid of the quoted windows, as in the Milky Way cube
        # (-45.37 against a window edge at -45.4).
        vel = collect(-54.37:1.0:-40.37)
        in_win(a, b) = vel[DG.window_channels(vel, [(a, b)])]
        @test in_win(-49.4, -45.4) ≈ collect(-49.37:1.0:-45.37)   # both edge centres are taken: 5 channels, not 3
        @test in_win(-45.4, -49.4) == in_win(-49.4, -45.4)        # edge order does not matter
        @test isempty(in_win(-45.30, -45.0))                      # -45.37 is 0.07 km/s outside: not taken
        @test DG.window_channels([0.0, 1.0, 2.0], [(0.96, 1.04)]) == [2]
        @test DG.window_channels([0.0, 1.0, 2.0], [(1.06, 1.5)]) == Int[]   # 0.06 km/s outside the edge: not taken
        @test DG.window_channels([0.0, 1.0, 2.0], [(0.0, 0.5), (1.5, 2.0), (0.0, 0.5)]) == [1, 3]   # sorted, unique
    end

    @testset "noise map smoothing" begin
        m = fill(2.0, 30, 20); m[5, 5] = NaN
        @test DG.smooth_map(m, 3.0) ≈ fill(2.0, 30, 20)        # a flat map stays flat, the gap is filled
        s = DG.smooth_map([i == 15 && j == 10 ? 1.0 : 0.0 for i in 1:30, j in 1:20], 2.0)
        @test isapprox(sum(s), 1; atol=1e-3) && argmax(s) == CartesianIndex(15, 10) && s[15, 10] < 0.1  # a spike spreads, flux kept
    end

    @testset "width spread and narrow share" begin
        ws = DG.width_spread(p; dv)
        @test ws.spread ≈ [0.0, 0.0] atol = 1e-12           # each Gaussian keeps one width
        q = copy(p); q[3, 4:6, :] .= 7.0                     # G1 width 5 on half the map, 7 on the other half
        ws2 = DG.width_spread(q; dv)
        c5, c7 = 5.0, 7.0                                    # column weights proportional to width at equal amplitude
        mu = (c5 * 5 + c7 * 7) / (c5 + c7); sd = sqrt((c5 * 25 + c7 * 49) / (c5 + c7) - mu^2)
        @test ws2.spread[1] ≈ sd / mu
        @test sum(ws.share) ≈ 1
        m = DG.gaussian_maps(p; dv)
        @test DG.narrow_share(p, 1.0; dv) ≈ sum(m.column[:, :, 2]) / sum(m.column)   # 0.75 km/s < 1 < 2.5 km/s
        @test DG.narrow_share(p, 0.5; dv) == 0
    end

    @testset "skewness" begin
        @test DG.skewness([1.0, 2.0, 3.0]) ≈ 0 atol = 1e-12
        @test DG.skewness([0.0, 0.0, 0.0, 10.0]) > 0
        @test isnan(DG.skewness([1.0, 1.0]))
    end
end
