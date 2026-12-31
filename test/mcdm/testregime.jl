@testset "REGIME tests" begin

    # The example of Hinloopen and Nijkamp (1986), "Regime-methode voor ordinale multicriteria-analyses",
    # Kwantitatieve Methoden 22, Section 4. The weights are ordinal in the paper, w1 > w2 > w3 > w4.
    decmat = [3 2 1 1; 2 1 2 3; 1 3 3 2]

    w = [0.4, 0.3, 0.2, 0.1]

    fns = [maximum, maximum, maximum, maximum]

    @testset "Example with cardinal weights" begin
        result = regime(decmat, w, fns)

        @test result isa REGIMEResult
        # The regimes in the paper
        @test result.regimes[1, 2, :] == [1, 1, -1, -1]
        @test result.regimes[1, 3, :] == [1, -1, -1, -1]
        @test result.regimes[2, 3, :] == [1, -1, -1, 1]

        @test isapprox(result.guideIndices, [0 0.4 -0.2; -0.4 0 0; 0.2 0 0], atol = 1e-10)
        # The guide index of the second and the third alternatives is zero
        @test result.dominanceMatrix == [0 1 0; 0 0 0.5; 1 0.5 0]
        @test result.scores == [0.5, 0.25, 0.75]
        # The paper has the same ranking with the scores 7/12, 1/4, and 2/3
        @test result.ranking == [3, 1, 2]
        @test result.bestIndex == 3
    end

    @testset "Ties" begin
        # Section 5.1
        tied = [2 2 1 1; 2 1 2 3; 1 3 3 2]
        @test regime(tied, w, fns).regimes[1, 2, :] == [0, 1, -1, -1]

        # The equal criterion has no effect in both directions
        for direction in [maximum, minimum]
            result = regime([1 5; 1 4], [0.6, 0.4], [direction, maximum])
            @test result.scores == [1.0, 0.0]
        end

        @test regime([1 2; 1 2; 1 2], [0.5, 0.5], [maximum, minimum]).scores == [0.5, 0.5, 0.5]
    end

    @testset "Directions and order of the values" begin
        directions = [minimum, maximum, minimum, maximum]
        expected = regime([-3 2 -1 1; -2 1 -2 3; -1 3 -3 2], w, fns).scores

        @test regime(decmat, w, directions).scores == expected
        @test regime(exp.(decmat), w, directions).scores == expected
    end

    @testset "Dispatch and errors" begin
        @test mcdm(decmat, w, fns, REGIMEMethod()).scores == regime(decmat, w, fns).scores
        @test regime(MCDMSetting(decmat, w, fns)).scores == regime(decmat, w, fns).scores
        @test_throws ArgumentError regime([1 2], [0.5, 0.5], [maximum, maximum])
        @test_throws ArgumentError regime(decmat, w, [maximum, maximum, maximum, x -> 2])
    end
end
