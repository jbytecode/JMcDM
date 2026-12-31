@testset "EATWOS and EATWIOS" begin

    @testset "Without satisficing levels" begin
        # Kundakçı (2019), https://doi.org/10.17093/alphanumeric.477322
        decmat = [
            0.1958 98.8 95
            0.1881 99.2 93
            0.2204 100 100
            0.2081 97.9 100
            0.2118 97.7 97
            0.2096 98.8 96
        ]
        w = [1, 0.5, 0.5]
        fns = [minimum, maximum, maximum]

        result = eatwios(decmat, w, fns)
        @test result isa EATWIOSResult
        @test all(isapprox.(result.distances[:, 1], [1.0153, 1, 1.0640, 1.0397, 1.0470, 1.0426], atol = 2e-4))
        # The normalized value of the second criterion for the last alternative is not correct in the paper, 
        # it must be the same as the value of the first alternative
        @test all(isapprox.(result.scores[1:5], [0.9721, 0.9836, 0.9398, 0.9577, 0.9445], atol = 2e-4))
        @test result.ranking == [2, 1, 4, 6, 5, 3]
        @test result.bestIndex == 2

        # The weights that sum up to 1 together
        @test eatwios(decmat, [0.5, 0.25, 0.25], fns).scores ≈ result.scores
        @test eatwios(decmat, [0.2, 0.4, 0.4], fns).ranking == result.ranking
    end

    # Laptop data of the study on EATWIOS with entropy weights, https://doi.org/10.30783/nevsosbilen.885161
    decmat = [
        2149 4.3 16 512 11 16
        2199.99 4.5 16 512 8 15.6
        868.83 4.74 8 512 8.5 15.6
        1149.99 2.2 16 512 18.5 14
        1199 1.7 8 256 10.5 12.3
        949.99 2.5 8 512 10 13.3
        999.77 4.54 8 1000 6 15.6
        488 3.75 8 128 5 15.6
        899.99 2.75 8 128 8 13.3
    ]
    w = [0.643, 0.357, 0.204, 0.545, 0.237, 0.014]
    fns = [minimum, minimum, maximum, maximum, maximum, maximum]

    @testset "Laptops without satisficing levels" begin
        result = eatwios(decmat, w, fns)
        expected = [0.569, 0.546, 0.605, 0.737, 0.563, 0.648, 0.727, 0.507, 0.512]
        @test all(isapprox.(result.scores, expected, atol = 1.5e-3))
        @test result.ranking == [4, 7, 6, 3, 1, 5, 2, 9, 8]
        @test eatwios(decmat, w, fns, satisficing = fill(nothing, 6)).scores == result.scores
    end

    @testset "Satisficing level of an output (EATWOS)" begin
        levels = [nothing, nothing, nothing, nothing, 10, nothing]
        result = eatwios(decmat, w, fns, satisficing = levels)
        @test result.normalizedDecisionMatrix[:, 5] ≈ [1, 0.8, 0.85, 1, 1, 1, 0.6, 0.5, 0.8]
        expected = [0.612, 0.571, 0.641, 0.737, 0.619, 0.708, 0.729, 0.494, 0.543]
        @test all(isapprox.(result.scores, expected, atol = 1.5e-3))
        @test result.ranking == [4, 7, 6, 3, 5, 1, 2, 9, 8]

        @test eatwios(MCDMSetting(decmat, w, fns), satisficing = levels).scores == result.scores
        @test mcdm(decmat, w, fns, EATWIOSMethod(levels)).scores == result.scores
    end

    @testset "Satisficing level of an input" begin
        result = eatwios(decmat, w, fns, satisficing = [1000, nothing, nothing, nothing, nothing, nothing])
        normalized = [0.518, 0.530, 0.241, 0.277, 0.289, 0.241, 0.241, 0.241, 0.241]
        distances = [1.277, 1.289, 1.000, 1.036, 1.048, 1.000, 1.000, 1.000, 1.000]
        @test all(isapprox.(result.normalizedDecisionMatrix[:, 1], normalized, atol = 1e-3))
        @test all(isapprox.(result.distances[:, 1], distances, atol = 1e-3))
        @test result.normalizedDecisionMatrix[:, 2:6] == eatwios(decmat, w, fns).normalizedDecisionMatrix[:, 2:6]
    end

    @testset "Special cases" begin
        # Zero outputs
        @test eatwios([1.0 0; 2 0], [0.5, 0.5], [minimum, maximum]).scores[1] ≈ 1
        # All of the alternatives reach the levels
        @test eatwios([1.0 5; 2 6], [0.5, 0.5], [minimum, maximum], satisficing = [3, 4]).scores ≈ [1, 1]

        @test_throws ArgumentError eatwios(decmat, w, fill(maximum, 6))
        @test_throws ArgumentError eatwios(decmat, w, fill(minimum, 6))
        @test_throws ArgumentError eatwios(decmat, w, fill(sum, 6))
        @test_throws ArgumentError eatwios(-decmat, w, fns)
        @test_throws ArgumentError eatwios(decmat, w[1:5], fns)
        @test_throws ArgumentError eatwios(decmat, w, fns[1:5])
        @test_throws ArgumentError eatwios(decmat, w, fns, satisficing = [1000])
        @test_throws ArgumentError eatwios(decmat, w, fns, satisficing = [0, nothing, nothing, nothing, nothing, nothing])
    end
end
