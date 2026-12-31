@testset "MARA tests" begin

    # Gligorić et al. (2022), Section 4
    decmat = [500 300 1.85 70; 700 750 1.95 120; 800 200 1.75 80; 900 600 2.0 60]

    w = [0.1885, 0.5763, 0.0152, 0.22]

    fns = [minimum, maximum, maximum, minimum]

    @testset "Paper example" begin
        result = mara(decmat, w, fns)

        @test result isa MARAResult
        @test isapprox(result.optimalAlternative, w, atol = 1e-10)
        @test isapprox(result.optimalArea, 0.5, atol = 1e-10)
        @test isapprox(result.areas, [0.3108, 0.4179, 0.2249, 0.4005], atol = 1e-4)
        @test isapprox(result.scores, [0.1892, 0.0821, 0.2751, 0.0995], atol = 1e-4)
        @test result.ranking == [2, 4, 1, 3]
        @test result.bestIndex == 2
    end

    @testset "Ranking is the same as SAW" begin
        @test mara(decmat, w, fns).ranking == saw(decmat, w, fns).ranking
    end

    @testset "Dispatch and normalization" begin
        custom = Normalizations.maxminrangenormalization
        result = mara(decmat, w, fns, normalization = custom)

        @test result.normalizedDecisionMatrix == custom(decmat, fns)
        @test mcdm(decmat, w, fns, MARAMethod(custom)).scores == result.scores
        @test mara(MCDMSetting(decmat, w, fns), normalization = custom).scores == result.scores
        @test copeland(decmat, w, fns, [MARAMethod()])["Mara"] == [3, 1, 4, 2]
    end

    @testset "Criteria in a single direction" begin
        @test mara([1 2; 2 4], [0.5, 0.5], [maximum, maximum]).scores == [0.25, 0.0]
        @test mara([1 2; 2 4], [0.5, 0.5], [minimum, minimum]).scores == [0.0, 0.25]
    end
end
