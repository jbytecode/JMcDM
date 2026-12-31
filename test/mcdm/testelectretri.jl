@testset "ELECTRE Tri" begin

    @testset "ELECTRE Tri-B" begin
        # Mousseau et al., ELECTRE TRI 2.0a manual, Sections 2.2.2.6 and 2.2.3.4
        decmat = [75 67 85 82 90; 28 35 70 90 95; 45 60 55 68 60]
        profiles = [70 75 80 75 85; 50 48 55 55 60]
        w = fill(0.2, 5)
        fns = fill(maximum, 5)
        qs, ps, vs = fill(5, 5), fill(10, 5), fill(30, 5)

        result = electretrib(decmat, profiles, w, fns, qs, ps, vs = vs)
        @test result isa ElectreTriBResult
        @test isapprox(result.credibility, [0.88 1; 0 0.6; 0 1], atol = 0.005)
        # The credibility of (b, a1) is 1 in the manual, but the difference for the fourth criterion is 7 > q = 5
        @test isapprox(result.profileCredibility, [0.92 0; 0.6 0; 1 0.6], atol = 0.005)
        @test result.relations == [:I :P; :R :R; :N :P]
        @test result.pessimisticCategories == [1, 3, 2]
        @test result.optimisticCategories == [1, 1, 2]

        setting = MCDMSetting(decmat, w, fns)
        @test electretrib(setting, profiles, qs, ps, vs = vs).relations == result.relations
        # A vector of matrices with a single row is the same as a matrix
        @test electretrib(decmat, [profiles[1:1, :], profiles[2:2, :]], w, fns, qs, ps, vs = vs).relations == result.relations
        # Minimization, and thresholds as functions and matrices
        @test electretrib(-decmat, -profiles, w, fill(minimum, 5), qs, ps, vs = vs).relations == result.relations
        functions = [x -> 5 for _ = 1:5]
        @test electretrib(decmat, profiles, w, fns, functions, fill(10, 2, 5), vs = fill(30, 2, 5)).relations == result.relations

        @test_throws ArgumentError electretrib(decmat, profiles[[2, 1], :], w, fns, qs, ps)
        @test_throws ArgumentError electretrib(decmat, profiles[:, 1:4], w, fns, qs, ps)
        @test_throws ArgumentError electretrib(decmat, profiles, w, fns, qs[1:4], ps)
        @test_throws ArgumentError electretrib(decmat, profiles, w, fns, ps, qs)
        @test_throws ArgumentError electretrib(decmat, profiles, w, fns, qs, ps, lambda = 0.4)
    end

    @testset "ELECTRE Tri-B with thresholds for each profile" begin
        # Tables 5.1 and 5.2 of the manual, all of the criteria are minimized. The cutting level is not given in the manual, but
        # all of the categories are obtained with 0.85. The manual states that the category of a5 (the sixth one) is C2 in the 
        # results and was changed to C1 on purpose. C3 is the best category there.
        decmat = [
            13.02 15.74 18.02 7.24 79.21 42.63 79.32
            13.66 11.01 14.11 70.55 69.01 18.77 42.39
            13.04 7.99 22.44 7.24 31.40 14.83 58.65
            13.48 1.05 18.02 6.45 31.40 18.77 100.00
            9.91 7.99 14.11 7.24 12.92 3.02 58.65
            14.43 11.01 18.02 29.25 22.16 31.73 39.44
            13.51 14.02 18.02 29.25 22.16 8.91 39.44
            13.39 11.01 18.02 17.36 22.16 8.91 39.44
            12.14 7.99 18.02 5.46 22.16 3.02 39.44
            11.07 7.99 18.02 5.46 12.92 3.02 39.44
            10.25 7.99 14.11 15.58 12.92 8.91 20.24
            10.65 11.01 10.47 3.69 3.76 8.91 20.24
            8.26 7.99 10.47 3.69 3.76 3.02 20.24
            1.96 6.74 15.58 3.69 3.76 3.02 20.24
            3.86 1.96 3.02 3.69 3.76 3.02 20.24
        ]
        w = [3, 1.5, 1.5, 1.5, 1.5, 1.5, 2]
        profiles = [14.0 29 29 29 29 29 27; 17 43 43 43 43 43 40]
        qs = [0.64 1.56 1.56 1.56 1.56 1.56 2.04; 0.67 1.84 1.84 1.84 1.84 1.84 2.56]
        ps = [1.28 3.17 3.17 3.17 3.17 3.17 4.15; 1.34 3.73 3.73 3.73 3.73 3.73 5.19]
        vs = [1.92 9.51 9.51 9.51 9.51 9.51 16.60; 2.01 11.19 11.19 11.19 11.19 11.19 20.76]
        result = electretrib(decmat, profiles, w, fill(minimum, 7), qs, ps, vs = vs, lambda = 0.85)
        @test 4 .- result.pessimisticCategories == [1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3]
    end

    @testset "ELECTRE Tri-nB" begin
        # Bouyssou et al. (2020), arXiv:2008.09484, Section 2.2. Table 2 has the minimal alternatives that outrank at least one of
        # the profiles. The definition in Section 2.1.3 also requires that none of the profiles is preferred to the alternative,
        # e.g. the second profile is preferred to (7, 6, 2). The minimal alternatives with this condition were calculated separately.
        table2 = [
            7 6 2; 7 4 4; 5 6 4; 7 5.5 3.5; 6.5 6 3.5; 6.5 5.5 4
            4 5 5; 4 3 7; 2 5 7; 4 4.5 6.5; 3.5 5 6.5; 3.5 4.5 7
        ]
        minimal = [
            2 5 8.5; 2 8.5 7; 3.5 4.5 8.5; 3.5 9 6.5; 4 3 8.5; 5 6 5; 5 9.5 4; 6.5 5.5 5; 6.5 8 3.5; 7 4 7; 7 4.5 6.5; 7 5 5
            7 7.5 2; 8.5 4 4; 8.5 5.5 3.5; 8.5 6 2; 9.5 3 7
        ]
        profiles = [[8 7 5; 5 6 8]]
        w = fill(1 / 3, 3)
        fns = fill(maximum, 3)
        qs, ps, vs = fill(1, 3), fill(2, 3), fill(4, 3)

        grid = 0:0.5:10
        decmat = reduce(vcat, [[a b c] for a in grid for b in grid for c in grid])
        result = electretrib(decmat, profiles, w, fns, qs, ps, vs = vs, lambda = 0.6)
        dominating(minima) = [any(m -> all(x .>= m), eachrow(minima)) for x in eachrow(decmat)]
        @test (vec(result.credibility) .>= 0.6) == dominating(table2)
        @test (result.pessimisticCategories .== 1) == dominating(minimal)
        @test all(result.optimisticCategories .<= 2)

        # The second profile is preferred to the first one
        @test_throws ArgumentError electretrib(decmat, [[2 2 2; 9 9 9]], w, fns, qs, ps, vs = vs, lambda = 0.6)
        @test_throws ArgumentError electretrib(decmat, [[2 2 2], [9 9 9]], w, fns, qs, ps, vs = vs, lambda = 0.6)
    end

    @testset "ELECTRE Tri-C" begin
        # Almeida-Dias et al. (2010), Example 1. The best category is C5 in the paper
        decmat = [
            16 15 40 12 15 5 3; 45 92 85 16 16 5 5; 21 62 24 16 12 5 3; 21 25 50 10 12 3 5; 4 12 15 4 2 2 1
            5 30 60 10 15 1 2; 6 25 25 4 16 4 5; 40 80 60 16 12 4 5; 10 20 30 8 8 2 1; 21 19 80 18 16 4 2
            10 4 47 11 15 4 2; 45 85 85 15 15 5 5; 15 16 72 15 18 4 2; 18 20 47 12 14 4 4; 35 70 60 10 10 3 3
        ]
        profiles = [45 90 80 15 15 5 5; 35 70 60 10 10 4 4; 25 50 60 10 10 3 3; 15 30 40 10 10 2 2; 5 10 20 5 5 1 1]
        w = [0.2, 0.15, 0.1, 0.1, 0.1, 0.15, 0.2]
        fns = fill(maximum, 7)
        qs, ps = [4, 10, 10, 2, 2, 0, 0], [8, 15, 15, 4, 4, 1, 1]

        result = electretric(decmat, profiles, w, fns, qs, ps, lambda = 0.6)
        @test result isa ElectreTriCResult
        @test all(isapprox.(result.credibility[1, :], [0.30, 0.35, 0.55, 0.85, 1.00], atol = 0.0051))
        @test all(isapprox.(result.credibility[13, :], [0.30, 0.45, 0.45, 0.88, 1.00], atol = 0.0051))
        @test all(isapprox.(result.profileCredibility[3, :], [1.00, 0.75, 0.69, 0.30, 0.10], atol = 0.0051))

        # Table 5. Lowest and highest categories
        ranges(r) = 6 .- [max.(r.descendingCategories, r.ascendingCategories) min.(r.descendingCategories, r.ascendingCategories)]
        @test ranges(result) == [2 3; 5 5; 3 3; 3 3; 1 1; 2 2; 2 3; 4 5; 1 2; 3 3; 2 2; 5 5; 2 2; 4 4; 3 4]
        result = electretric(decmat, profiles, w, fns, qs, ps, lambda = 0.7)
        @test ranges(result) == [2 3; 5 5; 3 3; 3 3; 1 1; 2 2; 2 3; 4 5; 1 2; 3 3; 2 2; 5 5; 2 3; 3 4; 3 4]

        # Each profile is in its own category
        own = electretric(profiles, profiles, w, fns, qs, ps, lambda = 0.7)
        @test own.descendingCategories == own.ascendingCategories == 1:5

        setting = MCDMSetting(decmat, w, fns)
        @test electretric(setting, profiles, qs, ps, lambda = 0.7).descendingCategories == result.descendingCategories
        @test_throws ArgumentError electretric(decmat, profiles[5:-1:1, :], w, fns, qs, ps)
        @test_throws ArgumentError electretric(decmat, profiles[1:1, :], w, fns, qs, ps)
        # The profiles are the same with respect to the thresholds
        @test_throws ArgumentError electretric(decmat, [profiles[1:1, :]; profiles[1:1, :]], w, fns, qs, ps)
    end

    @testset "ELECTRE Tri-nC" begin
        # Almeida-Dias et al. (2012), Section 5. The best category is C5 in the paper
        decmat = [
            10 10 10 10 10 10 10; 10 20 20 10 20 20 10; 15 5 10 15 10 5 15; 15 15 15 15 15 15 15; 20 20 50 50 50 20 20
            30 30 45 45 45 30 30; 5 50 50 50 50 50 90; 35 35 35 35 35 35 35; 25 25 25 50 50 50 50; 30 30 30 40 40 40 40
            30 45 45 45 45 45 30; 35 35 35 45 45 45 45; 35 35 35 70 70 70 70; 45 45 30 30 30 45 45; 65 25 25 25 25 25 65
            85 85 50 50 50 15 15; 65 65 85 85 85 65 65; 70 70 70 70 70 70 70; 70 70 70 95 95 95 95; 75 75 75 80 80 80 80
            80 80 80 80 80 80 80; 85 50 85 85 85 50 85; 75 75 75 95 95 95 95; 90 90 80 80 80 90 90
        ]
        profiles = [
            fill(95, 1, 7), [70 70 70 85 85 85 85; 85 85 85 85 70 70 70; 75 75 75 75 75 75 75],
            [40 40 40 40 40 40 40; 65 65 65 65 65 65 65], [20 20 20 20 20 20 20; 30 30 30 30 30 30 30], fill(5, 1, 7),
        ]
        w = [0.2, 0.15, 0.1, 0.1, 0.1, 0.15, 0.2]
        fns = fill(maximum, 7)
        qs, ps, vs = fill(5, 7), fill(10, 7), [35, 35, Inf, Inf, Inf, 35, 35]

        result = electretric(decmat, profiles, w, fns, qs, ps, vs = vs, lambda = 0.65)
        @test all(isapprox.(result.credibility[19, :], [0.43, 1, 1, 1, 1], atol = 0.0051))
        @test all(isapprox.(result.credibility[5, :], [0, 0, 0.16, 1, 1], atol = 0.0051))
        @test all(isapprox.(result.profileCredibility[22, :], [1, 0.70, 0.22, 0, 0], atol = 0.0051))

        # Table 5
        lowest = 6 .- max.(result.descendingCategories, result.ascendingCategories)
        highest = 6 .- min.(result.descendingCategories, result.ascendingCategories)
        @test lowest == [1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5]
        @test highest == [1, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 4, 4, 4, 4, 4, 4, 5, 5]

        @test_throws ArgumentError electretric(decmat, profiles[[2, 1, 3, 4, 5]], w, fns, qs, ps)
    end
end
