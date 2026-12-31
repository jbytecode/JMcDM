@testset "SMART tests" begin

    # Lootsma (1993), IIASA WP-93-039, Section 7. The locations of a nuclear power plant
    decmat = [
        57 6 1.5 2.5 1 2.0
        40 6 1.5 2.5 1 0
        25 6 2 2.5 7 1.5
        48 0.83 3.5 3.5 6 1.9
        44 2.55 4.5 3 12 12.3
        23 0.75 4.5 4 1 17.7
        52 0.45 2.5 3.5 0 4.8
        11 4.3 2 4 0 10.9
        18 3.65 1 3 0 11.4
    ]
    w = smartweights([8, 7, 4, 6, 5, 9])
    fns = fill(minimum, 6)
    lower = zeros(6)
    upper = [200, 300, 8, 7, 50, 40]

    @testset "Paper example" begin
        @test all(isapprox.(w, [0.237, 0.167, 0.059, 0.118, 0.084, 0.335], atol = 6e-4))

        # The third and the fourth criteria are measured on qualitative scales. Their grades in the paper are 10 - x, not
        # the grades of the logarithmic formula. The grade of 2^x is 10 - x if the bounds are 0 and 64.
        converted = copy(decmat)
        converted[:, 3:4] = 2 .^ decmat[:, 3:4]
        result = smart(converted, w, fns, lower, [200, 300, 64, 64, 50, 40])

        @test result isa SMARTResult
        @test isapprox(result.grades[1, 1], 5.81, atol = 0.005)

        # The grades are rounded to the nearest multiple of 0.5 in the paper
        rounded = [
            6 9.5 8.5 7.5 9.5 8.5
            6.5 9.5 8.5 7.5 9.5 10
            7 9.5 8 7.5 7 8.5
            6 10 6.5 6.5 7 8.5
            6 10 5.5 7 6 5.5
            7 10 5.5 6 9.5 5
            6 10 7.5 6.5 10 7
            8 10 8 6 10 6
            7.5 10 9 7 10 6
        ]
        @test round.(2 .* result.grades) ./ 2 == rounded
        @test all(isapprox.(rounded * w, [8.04, 8.66, 8.04, 7.68, 6.59, 6.84, 7.49, 7.60, 7.66], atol = 0.01))
        @test all(isapprox.(result.scores, rounded * w, atol = 0.25))
        @test result.bestIndex == 2
    end

    @testset "Grades" begin
        # The price and the reliability levels in Section 2
        prices = 20000 .+ 20000 ./ 64 .* 2.0 .^ (0:6)
        reliabilities = 100 .- 5 / 64 .* 2.0 .^ (0:6)
        result = smart([prices reliabilities], [0.5, 0.5], [minimum, maximum], [20000, 95], [40000, 100])
        @test result.grades ≈ [10:-1:4 10:-1:4]

        # On the target, better than the target, and out of the other bound
        outside = smart([20000 100; 10000 110; 60000 90], [0.5, 0.5], [minimum, maximum], [20000, 95], [40000, 100])
        @test outside.grades ≈ [10 10; 10 10; 3 3]
    end

    @testset "Dispatch and errors" begin
        expected = smart(decmat, w, fns, lower, upper).scores
        @test mcdm(decmat, w, fns, SMARTMethod(lower, upper)).scores == expected
        @test smart(MCDMSetting(decmat, w, fns), lower, upper).scores == expected
        @test smart([1 2; 2 1], [0.5, 0.5], [maximum, maximum], [0, 0], [4, 4]).scores ≈
              smart([1.0 2; 2 1], [0.5, 0.5], [maximum, maximum], [0, 0], [4, 4]).scores

        @test_throws ArgumentError smart(decmat, w, fns, upper, lower)
        @test_throws ArgumentError smart(decmat, w, fns, [0], [1])
        @test_throws ArgumentError smart(decmat, w, [fns[1:5]; x -> 1.0], lower, upper)
        @test_throws ArgumentError smartweights(Int[])
    end
end
