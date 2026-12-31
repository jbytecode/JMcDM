@testset "MAUT tests" begin

    @testset "Normalized utilities" begin
        # Tunca et al. (2016), Süleyman Demirel Üniversitesi Vizyoner Dergisi 7.14, Tables 4 and 6, the first two criteria.
        # The scores in the paper are not used, since its utilities for the fourth criterion are greater than 1.
        decmat = [
            65644 44458; 68191 67829; 25700 14103; 98807 61923; 89765 89402; 115015 108482
            40723 40163; 95118 89314; 136840 62519; 377013 321723; 379490 126307; 89175 85861
        ]
        result = maut(decmat, [0.058, 0.048], [maximum, maximum])
        @test result isa MAUTResult
        @test isapprox(result.normalizedDecisionMatrix, [
            0.113 0.099; 0.120 0.175; 0.000 0.000; 0.207 0.155; 0.181 0.245; 0.252 0.307
            0.042 0.085; 0.196 0.244; 0.314 0.157; 0.993 1.000; 1.000 0.365; 0.179 0.233
        ], atol = 0.002)
        @test result.bestIndex == 10
    end

    decmat = [10.0 200; 15 300; 20 400]
    w = [0.6, 0.4]
    fns = [maximum, minimum]

    @testset "Utility functions" begin
        for u in [mautLinear, mautExp, mautLog, mautLn, mautStep(4)]
            @test isapprox(u(0.0), 0, atol = 1e-12)
            @test u(1.0) ≈ 1
            @test issorted(u.(0:0.05:1))
        end
        @test mautExp(0.5) ≈ (exp(0.25) - 1) / (exp(1) - 1)
        @test mautLog(0.5) ≈ log10(5.5)
        @test mautLn(0.5) ≈ log((exp(1) + 1) / 2)
        @test mautQuadratic.([0, 0.25, 0.5, 1]) == [1, 0.25, 0, 1]
        @test mautStep(4).([0, 0.1, 0.25, 0.3, 0.75, 1]) == [0, 0.25, 0.25, 0.5, 0.75, 1]
        @test mautStep(10)(0.1 + 0.2) == 0.3
        @test_throws ArgumentError mautStep(0)

        result = maut(decmat, w, fns, utilities = [mautExp, mautLog])
        @test result.normalizedDecisionMatrix == [0 1; 0.5 0.5; 1 0]
        @test result.utilityMatrix[2, :] ≈ [mautExp(0.5), mautLog(0.5)]
        @test result.scores ≈ [0.4, 0.6 * mautExp(0.5) + 0.4 * mautLog(0.5), 0.6]
        @test result.ranking == [3, 1, 2]

        # Any function can be used
        @test maut(decmat, w, fns, utilities = [x -> x^2, sqrt]).scores ≈ [0.4, 0.15 + 0.4 * sqrt(0.5), 0.6]
    end

    @testset "Default utilities" begin
        minmaxsaw = saw(decmat, w, fns, normalization = Normalizations.maxminrangenormalization)
        @test maut(decmat, w, fns).scores ≈ minmaxsaw.scores
        @test maut([1 5; 2 5; 3 5], [0.5, 0.5], [maximum, minimum]).scores == [0, 0.25, 0.5]
    end

    @testset "Dispatch and errors" begin
        utilities = [mautExp, mautStep(2)]
        expected = maut(decmat, w, fns, utilities = utilities).scores
        @test mcdm(decmat, w, fns, MAUTMethod(utilities)).scores == expected
        @test maut(MCDMSetting(decmat, w, fns), utilities = utilities).scores == expected
        @test mcdm(decmat, w, fns, MAUTMethod()).scores == maut(decmat, w, fns).scores
        @test_throws ArgumentError maut(decmat, w, fns, utilities = [mautExp])
        @test_throws ArgumentError maut(decmat, w, [maximum, x -> 2.0])
    end
end
