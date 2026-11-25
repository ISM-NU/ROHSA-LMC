using Test

module RohsaMemoryTest
    include(joinpath(@__DIR__, "..", "rohsa", "memory.jl"))
end

@testset "rohsa_memory_estimate: channels enter through the data and residual cubes" begin
    m = RohsaMemoryTest

    small = m.rohsa_memory_estimate(16, 16, 100, 4, 10)
    large_nv = m.rohsa_memory_estimate(16, 16, 100_000, 4, 10)

    # The cost routines (f_g_cube_fast, f_g_cube_fast_norm) allocate one nv x padded-pixels residual cube per
    # call, besides the original and padded data cubes. Nothing else may scale with nv (the old f_g_cube
    # 3N x nv x ny x nx tensor would make the launch guard wildly overestimate large cubes).
    per_channel(e) = e.data_original + e.data_padded + e.residual_cube
    @test large_nv.lower_bound - small.lower_bound == per_channel(large_nv) - per_channel(small)
    @test small.residual_cube == 8 * 100 * 16 * 16

    # params and deriv of the cost routines, 3N x ny x nx float64 each.
    @test small.cost_params_deriv == 2 * 8 * 3 * 4 * 16 * 16

    baseline = m.rohsa_memory_estimate(64, 64, 100, 6, 10)
    more_gauss = m.rohsa_memory_estimate(64, 64, 100, 12, 10)
    @test more_gauss.grid_params == 2 * baseline.grid_params
    @test more_gauss.cost_params_deriv == 2 * baseline.cost_params_deriv
    @test more_gauss.peak > baseline.peak

    # Padding: 20 x 13 pixels are fitted on a 32 x 32 grid.
    e = m.rohsa_memory_estimate(20, 13, 60, 2, 10)
    @test e.padded_side == 32
    @test e.residual_cube == 8 * 60 * 32^2

    # Upper bound: the biggest arrays that are alive together at the last level are the original and padded
    # data, the residual cube, params and deriv (see mod_rohsa.f90 and mod_optimize.f90).
    alive = e.data_original + e.data_padded + e.residual_cube + e.cost_params_deriv
    @test e.peak >= alive
end
