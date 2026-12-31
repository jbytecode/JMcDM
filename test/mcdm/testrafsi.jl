@testset "RAFSI tests" begin

    # Žižović et al. (2020), Section 3
    decmat = [
        180 10.5 15.5 160 3.7
        165 9.2 16.5 131 5.0
        160 8.8 14.0 125 4.5
        170 9.5 16.0 135 3.4
        185 10.0 14.5 143 4.3
        167 8.9 15.1 140 4.1
    ]

    w = [0.35, 0.25, 0.15, 0.15, 0.1]

    fns = [maximum, maximum, minimum, minimum, maximum]

    ideal = [200, 12, 10, 100, 8]

    antiideal = [120, 6, 20, 200, 2]

    @testset "Paper example" begin
        result = rafsi(decmat, w, fns, ideal = ideal, antiideal = antiideal)

        @test result isa RAFSIResult
        @test isapprox(result.standardizedDecisionMatrix, [
            4.75 4.75 3.75 4.00 2.42
            3.81 3.67 4.25 2.55 3.50
            3.50 3.33 3.00 2.25 3.08
            4.13 3.92 4.00 2.75 2.17
            5.06 4.33 3.25 3.15 2.92
            3.94 3.42 3.55 3.00 2.75
        ], atol = 0.03)
        @test isapprox(result.normalizedDecisionMatrix[1, :], [0.68, 0.68, 0.23, 0.21, 0.35], atol = 0.02)
        @test isapprox(result.scores, [0.5081, 0.4522, 0.4381, 0.4560, 0.5299, 0.4373], atol = 1e-4)
        @test result.ranking == [5, 1, 4, 2, 3, 6]
        @test result.bestIndex == 5
    end

    @testset "Rank reversal" begin
        # The scores do not depend on the other alternatives
        full = rafsi(decmat, w, fns, ideal = ideal, antiideal = antiideal)
        reduced = rafsi(decmat[1:5, :], w, fns, ideal = ideal, antiideal = antiideal)
        @test reduced.scores ≈ full.scores[1:5]
    end

    @testset "Bounds of the common interval" begin
        result = rafsi([200 100; 120 200], [0.5, 0.5], [maximum, minimum],
            ideal = [200, 100], antiideal = [120, 200])
        @test result.standardizedDecisionMatrix == [6 1; 1 6]
        @test result.normalizedDecisionMatrix ≈ [6/7 6/7; 1/7 1/7]

        # The values better than the ideal are taken as the ideal
        clipped = rafsi([250 50; 120 200], [0.5, 0.5], [maximum, minimum],
            ideal = [200, 100], antiideal = [120, 200])
        @test clipped.scores ≈ result.scores
    end

    @testset "Default ideal and anti-ideal values" begin
        result = rafsi([1 1; 2 2; 3 3], [0.5, 0.5], [maximum, minimum])
        @test result.ideal == [6.0, 0.5]
        @test result.antiIdeal == [0.5, 6.0]

        # Lower values are better in the minimized criteria
        @test rafsi([1 1; 2 1; 3 1], [0.5, 0.5], [maximum, maximum]).ranking == [3, 2, 1]
        @test rafsi([1 1; 2 1; 3 1], [0.5, 0.5], [minimum, maximum]).ranking == [1, 2, 3]
    end

    @testset "Dispatch and errors" begin
        method = RAFSIMethod(ideal = ideal, antiideal = antiideal, nk = 9)
        expected = rafsi(decmat, w, fns, ideal = ideal, antiideal = antiideal, nk = 9).scores
        @test mcdm(decmat, w, fns, method).scores == expected
        @test rafsi(MCDMSetting(decmat, w, fns), ideal = ideal, antiideal = antiideal, nk = 9).scores == expected
        @test mcdm(decmat, w, fns, RAFSIMethod()).scores == rafsi(decmat, w, fns).scores

        @test_throws ArgumentError rafsi(decmat, w, fns, ideal = antiideal, antiideal = ideal)
        @test_throws ArgumentError rafsi(decmat, w, fns, ideal = [1], antiideal = [0])
        @test_throws ArgumentError rafsi(decmat, w, fns, n1 = 6, nk = 1)
        @test_throws ArgumentError rafsi([0.0 1; 1 2], [0.5, 0.5], [maximum, maximum])
        @test_throws ArgumentError rafsi(decmat, w, [fns[1:4]; x -> 4.0])
    end
end
