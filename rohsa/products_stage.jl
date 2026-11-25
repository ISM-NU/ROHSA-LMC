function derive_rohsa_products_stage(region_dir, region_label::AbstractString, header, data_cube,
                                     rohsa_out::AbstractString, n_gauss::Int; run_label::AbstractString="",
                                     fits_extension::AbstractString=".fits", write_cubes::Bool=false)
    # `rohsa_out` is what the run wrote (.fits); fall back to the old .dat when only that exists.
    isfile(rohsa_out) ||
        (rohsa_out = RohsaLMC.rohsa_output_path(region_dir, n_gauss; run_label=isempty(run_label) ? "rohsa_n$(n_gauss)" : run_label))
    params = RohsaLMC.read_rohsa_parameters(rohsa_out, n_gauss, size(data_cube, 1), size(data_cube, 2))
    components = RohsaLMC.reconstruct_rohsa_components(params, size(data_cube, 3))
    products = RohsaLMC.write_rohsa_decomposition_products(
        region_dir,
        region_label,
        header,
        params,
        components,
        data_cube;
        n_gauss=n_gauss,
        run_label=run_label,
        fits_extension=fits_extension,
        write_cubes=write_cubes,
    )
    product_label = isempty(run_label) ? "rohsa_n$(n_gauss)" : run_label
    trace_path = joinpath(region_dir, "$(product_label)_products_trace.toml")
    open(trace_path, "w") do io
        TOML.print(io, Dict(
            "stage" => "rohsa_product_derivation",
            "region" => region_label,
            "n_gauss" => n_gauss,
            "run_label" => run_label,
            "rohsa_output" => rohsa_out,
            "product_root" => products.root,
            "model_path" => products.model_path,
            "map_paths" => products.map_paths,
            "cube_paths" => products.cube_paths,
            "fit_metrics" => products.fit_row,
        ); sorted=true)
    end
    return (; products..., params, trace_path)
end
