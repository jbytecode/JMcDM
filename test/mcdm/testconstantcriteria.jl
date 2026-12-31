@testset "Weighting methods with constant criteria and zero values" begin
    weightsof(result) = hasproperty(result, :w) ? result.w : result.weights

    varying = [21.0 5 0.3; 14 9 0.8; 17 2 0.5; 30 4 0.6]
    fns = [maximum, minimum, maximum]

    methods = [
        "critic" => critic,
        "criticm" => criticm,
        "gmdcritic" => gmdcritic,
        "iqrbow" => iqrbow,
        "criticm without correlations" => (mat, fns) -> criticm(mat, fns, correlation = false),
        "dcritic" => dcritic,
        "ccsd" => ccsd,
        "sd" => sd,
        "lopcow" => lopcow,
        "merec" => merec,
        "entropy" => (mat, fns) -> entropy(mat),
        "gini" => (mat, fns) -> gini(mat),
    ]

    for (name, method) in methods
        @testset "$name" begin
            expected = weightsof(method(varying, fns))

            # A constant criterion has no weight. The mean of the values 0.1 is different from 0.1 
            # because of the rounding errors.
            for value in [0.1, 1.0, 7.0], direction in [maximum, minimum]
                mat = hcat(varying[:, 1:1], fill(value, 4), varying[:, 2:3])
                w = weightsof(method(mat, [fns[1], direction, fns[2], fns[3]]))
                @test w[2] == 0
                @test sum(w) ≈ 1
                # The scores of MEREC depend on the number of criteria
                name == "merec" || @test w[[1, 3, 4]] ≈ expected
            end

            # Only one of the criteria varies
            single = hcat(fill(0.1, 4), varying[:, 1], fill(3.0, 4))
            @test weightsof(method(single, fill(maximum, 3))) ≈ [0, 1, 0]

            # None of the criteria varies
            @test weightsof(method(fill(0.1, 3, 4), fill(maximum, 4))) == fill(0.25, 4)
        end
    end

    @testset "zero values" begin
        # The entropies are log(2) / log(4) = 0.5 and 1.5 * log(2) / log(4) = 0.75
        mat = [1.0 2; 1 1; 0 1; 0 0]
        @test entropy(mat).w ≈ [0.5, 0.25] ./ 0.75
        @test entropy([1 2; 1 1; 0 1; 0 0]).w ≈ entropy(mat).w

        # The limit of the small values
        @test isapprox(entropy([1.0 2; 1 1; 1e-12 1; 1e-12 1e-12]).w, entropy(mat).w, atol = 1e-6)

        # A criterion with only zero values
        @test entropy([0.0 1; 0 2; 0 4]).w == [0.0, 1.0]
        @test gini([0.0 1; 0 2; 0 4]).w == [0.0, 1.0]

        # IDOCRIW uses the entropy weights
        @test !any(isnan, idocriw([1.0 0 3; 2 5 4; 4 2 9], fill(maximum, 3)).weights)
    end
end
