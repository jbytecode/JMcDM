@testset "sPROBID tests" verbose = true begin
    # The walkthrough data of PROBID (arXiv:2508.16087)
    decmat = [
        1.2 7.0 1.6
        1.5 15.0 1.8
        2.0 24.0 2.8
        2.6 25.0 4.0
        3.0 32.0 5.0
    ]
    w = [0.25, 0.4, 0.35]
    fns = [maximum, minimum, maximum]

    @testset "Less than 8 alternatives" begin
        data = [
            250.0 16 12 5
            200 16 8 3
            300 32 16 4
            275 32 8 4
            225 16 16 2
        ]
        weights = [0.35, 0.25, 0.25, 0.15]
        directions = [minimum, maximum, maximum, maximum]

        result = sprobid(data, weights, directions)
        reference = topsis(data, weights, directions)

        @test result isa SPROBIDResult
        @test result.positiveIdealDistances == result.idealDistances[:, 1]
        @test result.negativeIdealDistances == result.idealDistances[:, end]
        @test result.ranking == sortperm(reference.scores, rev = true)
    end

    # Reference values are obtained using SimplifiedPROBID of the scikit-criteria library
    @testset "8 alternatives" begin
        data = [
            250 16 12 5
            200 16 8 3
            300 32 16 4
            275 32 8 4
            225 16 16 2
            350 64 16 5
            180 8 8 3
            320 32 12 4
        ]
        result = sprobid(data, [0.35, 0.25, 0.25, 0.15], [minimum, maximum, maximum, maximum])

        @test all(isapprox.(result.positiveIdealDistances,
            [0.169732, 0.187044, 0.130117, 0.149247, 0.172743, 0.13493, 0.214893, 0.146527], atol = 1e-6))
        @test all(isapprox.(result.negativeIdealDistances,
            [0.096984, 0.101643, 0.131804, 0.105872, 0.120274, 0.245851, 0.113743, 0.106345], atol = 1e-6))
        @test all(isapprox.(result.scores,
            [0.571394, 0.543419, 1.012967, 0.709372, 0.696257, 1.822072, 0.529301, 0.725774], atol = 1e-6))
        @test result.ranking == [6, 3, 8, 4, 5, 1, 2, 7]
        @test result.bestIndex == 6
    end

    @testset "Method interface" begin
        result = sprobid(decmat, w, fns)

        @test mcdm(decmat, w, fns, SPROBIDMethod()).scores == result.scores
        @test sprobid(MCDMSetting(decmat, w, fns)).scores == result.scores

        custom = JMcDM.Normalizations.dividebycolumnmaxnormalization
        @test mcdm(decmat, w, fns, SPROBIDMethod(custom)).scores ==
              sprobid(decmat, w, fns, normalization = custom).scores
    end

    @testset "Dominating and identical alternatives" begin
        dominating = sprobid([2.0 1; 1 2], [0.5, 0.5], [maximum, minimum])
        @test dominating.scores == [Inf, 0.0]
        @test dominating.bestIndex == 1

        identical = sprobid([1.0 2; 1 2], [0.5, 0.5], [maximum, minimum])
        @test identical.scores == [1.0, 1.0]
    end
end
