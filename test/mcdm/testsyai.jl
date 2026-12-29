@testset "SYAI tests" begin

    # Wan Abdul Rahman et al. (2025), Section 3.1
    decmat = [200.0 8 4 30; 250 7 5 60; 300 9 6 85]

    w = [0.25, 0.25, 0.25, 0.25]

    fns = [minimum, maximum, minimum, x -> 60.0]

    @testset "Paper example" begin
        result = syai(decmat, w, fns)

        @test result isa SYAIResult
        @test isapprox(result.normalizedDecisionMatrix,
            [1.0 0.505 1.0 0.46; 0.505 0.01 0.505 1.0; 0.01 1.0 0.01 0.55], atol = 1e-10)
        @test isapprox(result.idealDistances, [0.25875, 0.495, 0.6075], atol = 1e-10)
        @test isapprox(result.antiIdealDistances, [0.61875, 0.3825, 0.27], atol = 1e-10)
        @test isapprox(result.scores, [0.705128, 0.435897, 0.307692], atol = 1e-6)
        @test result.ranking == [1, 2, 3]
        @test result.bestIndex == 1
    end

    @testset "Sensitivity to beta" begin
        # Section 3.2
        @test isapprox(syai(decmat, w, fns, beta = 0.1).scores, [0.9556, 0.8743, 0.8], atol = 1e-4)
        @test isapprox(syai(decmat, w, fns, beta = 0.9).scores, [0.2099, 0.0791, 0.0471], atol = 1e-4)

        @test_throws ErrorException syai(decmat, w, fns, beta = 0.0)
        @test_throws ErrorException syai(decmat, w, fns, beta = 1.0)

        @test mcdm(decmat, w, fns, SYAIMethod(0.1)).scores == syai(decmat, w, fns, beta = 0.1).scores
        @test syai(MCDMSetting(decmat, w, fns), beta = 0.1).scores == syai(decmat, w, fns, beta = 0.1).scores
    end

    @testset "Constant columns and integer input" begin
        result = syai([1 5; 2 5; 3 5], [0.5, 0.5], [maximum, minimum])

        @test result.normalizedDecisionMatrix[:, 2] == [1.0, 1.0, 1.0]
        @test result.scores == [0.0, 0.5, 1.0]
        @test syai([1 2; 1 2], [0.5, 0.5], [maximum, maximum]).scores == [0.0, 0.0]
    end

    @testset "Custom normalization" begin
        fns = [minimum, maximum, minimum, maximum]
        custom = Normalizations.dividebycolumnmaxminnormalization
        result = syai(decmat, w, fns, normalization = custom)

        @test result.normalizedDecisionMatrix == custom(decmat, fns)
        @test mcdm(decmat, w, fns, SYAIMethod(0.5, custom)).scores == result.scores
    end
end
