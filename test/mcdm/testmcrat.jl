@testset "MCRAT tests" verbose = true begin

    #=
    Tables 9-18 of
    Urošević, Katarina, et al. "Novel methods in multiple criteria decision-making process
    (MCRAT and RAPS)—application in the mining industry." Mathematics 9.16 (2021): 1980.
    =#
    @testset "Blasting pattern example" begin
        decmat = [
            0.40 0.00235 347 101.5 1500
            0.41 0.00121 348 105.0 1500
            0.29 0.00235 364 97.5 1500
            0.30 0.00121 385 100.0 1500
            0.43 0.00235 335 125.0 1600
            0.28 0.00235 365 130.0 1600
            0.45 0.00121 310 140.0 1700
            0.29 0.00235 320 135.0 1600
            0.40 0.00062 315 175.0 1700
            0.42 0.00062 325 180.0 1700
            0.28 0.00121 280 165.0 1700
            0.29 0.00121 220 170.0 1700
        ]
        w = [0.1197, 0.6482, 0.0597, 0.1627, 0.0098]
        fns = [minimum, maximum, minimum, minimum, minimum]

        result = mcrat(decmat, w, fns)

        # The second column of the published input data is rounded, hence the tolerance
        published = [0.45847, 0.25280, 0.46299, 0.25725, 0.45271, 0.45707,
                     0.24568, 0.45605, 0.13803, 0.13704, 0.24956, 0.24947]

        @test result isa MCRATResult
        @test all(isapprox.(result.scores, published, atol = 0.001))
        @test invperm(result.ranking) == [2, 7, 1, 6, 5, 3, 10, 4, 11, 12, 8, 9]
        @test result.bestIndex == 3

        @test mcdm(decmat, w, fns, MCRATMethod()).scores == result.scores
        @test mcdm(MCDMSetting(decmat, w, fns), MCRATMethod()).scores == result.scores
        @test mcrat(MCDMSetting(decmat, w, fns)).scores == result.scores
    end

    @testset "Custom normalization" begin
        decmat = [1.0 5 1 3; 5 1 4 4; 4 2 4 3; 5 1 1 5; 3 2 1 2]
        w = [0.25, 0.25, 0.25, 0.25]
        fns = [maximum, maximum, minimum, minimum]
        normalization = JMcDM.Normalizations.maxminrangenormalization

        result = mcrat(decmat, w, fns, normalization = normalization)

        @test result.normalizedDecisionMatrix == normalization(decmat, fns)
        @test mcdm(decmat, w, fns, MCRATMethod(normalization)).scores == result.scores
    end
end
