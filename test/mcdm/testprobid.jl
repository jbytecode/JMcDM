@testset "PROBID tests" begin

    # Wang & Rangaiah, "Multi-Criteria Decision-Making: Reference-Type Methods", 
    # arXiv:2508.16087, Section 7.10
    decmat = [
        0.185 2.33 454
        0.317 1.08 298
        0.555 6.45 174
        0.731 8.88 849
        0.948 7.39 517
    ]

    w = [0.25, 0.4, 0.35]

    fns = [maximum, minimum, maximum]

    @testset "Book example" begin
        result = probid(decmat, w, fns)

        @test result isa PROBIDResult
        @test all(isapprox.(result.idealSolutions,
            [0.1730 0.0321 0.2593
             0.1334 0.0691 0.1579
             0.1013 0.1914 0.1387
             0.0579 0.2193 0.0910
             0.0338 0.2635 0.0531], atol = 1e-4))
        @test isapprox(result.averageSolution, [0.0999, 0.1551, 0.1400], atol = 1e-4)
        @test isapprox(result.averageDistances, [0.1084, 0.1389, 0.0942, 0.1647, 0.0990], atol = 1e-4)
        @test isapprox(result.positiveIdealDistances, [0.2853, 0.3150, 0.3809, 0.3925, 0.3171], atol = 1e-4)
        @test isapprox(result.negativeIdealDistances, [0.3386, 0.3867, 0.1593, 0.3719, 0.2728], atol = 1e-4)
        @test isapprox(result.scores, [0.6933, 0.7401, 0.2431, 0.6377, 0.5244], atol = 1e-4)
        @test result.ranking == [2, 1, 4, 5, 3]
        @test result.bestIndex == 2

        @test mcdm(decmat, w, fns, PROBIDMethod()).scores == result.scores
        @test probid(MCDMSetting(decmat, w, fns)).scores == result.scores
    end

    @testset "Even number of alternatives" begin
        result = probid([1 1; 2 2], [0.5, 0.5], [maximum, maximum])
        d = sqrt(0.1)

        @test result.positiveIdealDistances ≈ [d, 0.0]
        @test result.negativeIdealDistances ≈ [0.0, d]
        @test result.scores ≈ [d / 2, 1 + d / 2]
    end

    @testset "Identical alternatives and invalid directions" begin
        @test probid([1 2; 1 2], [0.5, 0.5], [maximum, minimum]).scores ≈ [0.5, 0.5]
        @test_throws ErrorException probid(decmat, w, [maximum, x -> 1.0, maximum])
    end

    @testset "Custom normalization" begin
        custom = Normalizations.dividebycolumnsumnormalization
        result = probid(decmat, w, fns, normalization = custom)

        @test result.normalizedDecisionMatrix == custom(decmat, fns)
        @test mcdm(decmat, w, fns, PROBIDMethod(custom)).scores == result.scores
    end
end
