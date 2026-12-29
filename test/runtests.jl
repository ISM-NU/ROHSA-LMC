# ROHSA_LMC_NO_VGT=1 runs only the tests that do not load VGT or RohsaLMC and skips
# the rest with a warning. CI uses it because VGT.jl is private (see README.md).
# Without the variable every test runs and a missing ../VGT.jl is an error.
const NO_VGT = get(ENV, "ROHSA_LMC_NO_VGT", "") == "1"

if !NO_VGT
    using VGT
    using RohsaLMC
end
using Test

# (file, needs VGT). Every file that loads RohsaLMC, VGT or a script that does
# (rohsa/inputs.jl, rohsa/configs.jl, rohsa/cli/*.jl, hpc/irgetas/rohsa_preflight.jl)
# must be marked true.
const TEST_FILES = [
    ("rohsa_auto_config.jl", true),
    ("rohsa_config_guard.jl", true),
    ("rohsa_products.jl", true),
    ("rohsa_memory.jl", false),
    ("rohsa_threads.jl", false),
    ("rohsa_checkpoint.jl", true),
    ("rohsa_trace.jl", false),
    ("rohsa_upsample.jl", false),
    ("rohsa_init.jl", false),
    ("rohsa_build_pin.jl", false),
    ("rohsa_live_range.jl", true),
    ("rohsa_noise.jl", true),
    ("rohsa_layers.jl", true),
    ("derotate.jl", true),
    ("rohsa_hpc.jl", true),
    ("rohsa_patches.jl", false),
    ("script_smoke.jl", true),
    ("docs_index.jl", false),
    ("rohsa_diagnostics.jl", false),
]

@testset "ROHSA-LMC" begin
    for (file, needs_vgt) in TEST_FILES
        if needs_vgt && NO_VGT
            @warn "Skipped $file: it needs the private VGT.jl (ROHSA_LMC_NO_VGT=1)"
        else
            include(file)
        end
    end
end
