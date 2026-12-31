@testset "ELECTRE I, II, and III" begin

    # Example 4.1 of Wang (2007), a location problem for a wastewater treatment plant
    plant = [1 2 1 5 2 2 4; 3 5 3 5 3 3 3; 3 5 3 5 3 2 2; 1 2 2 5 1 1 1; 1 1 3 5 4 1 5]
    plantw = [0.078, 0.118, 0.157, 0.314, 0.235, 0.039, 0.059]
    plantfns = fill(maximum, 7)

    @testset "ELECTRE I" begin
        @testset "Example of Roy (1968)" begin
            m, p, n, b, t = 0, 5, 10, 15, 20
            M, P, N, B, T = 4, 7, 10, 13, 16
            # The value of the last alternative for the second criterion is printed as b, but it is n in the graph G2
            decmat = [n t p N T; m p p T N; m n m T P; t p n N N; t n b N B; t n t B B]
            w = [3.0, 2, 3, 1, 1]
            fns = fill(maximum, 5)
            run(c, d) = electre1(decmat, w, fns, c = c, d = d, scales = fill(20, 5))
            arcs(r) = Set(Tuple.(findall(r.outranking)))

            result = run(1, 0)
            @test result isa Electre1Result

            # The element (i, j) in the paper is for the statement "j is at least as good as i"
            C = [
                1 0.4 0.1 0.7 0.7 0.7
                0.9 1 0.6 0.9 0.9 0.9
                0.9 0.8 1 0.7 0.9 0.9
                0.4 0.4 0.3 1 1 1
                0.4 0.1 0.3 0.4 1 1
                0.3 0.1 0.3 0.3 0.6 1
            ]
            # The six elements that are 1 are printed as 0.10 in the paper, but the differences are between m = 0 and t = 20
            D = [
                0 0.75 0.5 0.75 0.5 0.5
                0.3 0 0.25 0.3 0.3 0.15
                0.3 0.25 0 0.3 0.3 0.15
                0.5 1 1 0 0 0
                0.5 1 1 0.25 0 0
                0.75 1 1 0.5 0.25 0
            ]
            @test result.concordance ≈ C'
            @test result.discordance ≈ D'

            @test arcs(result) == Set([(6, 5), (6, 4), (5, 4)])
            @test arcs(run(0.9, 0.15)) == Set([(6, 5), (6, 4), (5, 4), (6, 2), (6, 3)])
            @test run(0.9, 0.15).kernel == [1, 6]
            @test run(0.7, 0.5).kernel == [6]
            @test run(0.7, 0.5).bestIndex == (6,)
        end

        @testset "Circuits" begin
            # Condorcet cycle: 1 -> 2 -> 3 -> 1, and each of them outranks 4
            decmat = [3 1 2; 2 3 1; 1 2 3; 0 0 0]
            w = fill(1 / 3, 3)
            fns = fill(maximum, 3)
            result = electre1(decmat, w, fns, c = 0.6, d = 0.7)
            @test result.circuits == [[1, 2, 3]]
            @test result.kernel == [1, 2, 3]
        end

        @testset "Kernel" begin
            # 2 and 3 outrank each other
            result = electre1(plant, plantw, plantfns, scales = fill(4, 7))
            @test result.kernel == [2, 3, 5]
            @test result.circuits == [[2, 3]]

            kernel(arcs, n) = begin
                graph = falses(n, n)
                foreach(a -> graph[a...] = true, arcs)
                JMcDM.ELECTRE1.findkernel(graph, JMcDM.Outranking.circuitgroups(graph))
            end
            # 3 is outranked only by an eliminated alternative
            @test kernel([(1, 2), (2, 3)], 3) == [1, 3]
            @test kernel([(1, 2), (2, 1), (2, 3), (3, 4)], 4) == [1, 2, 4]
            @test kernel([], 3) == [1, 2, 3]
        end
    end

    @testset "ELECTRE II" begin
        result = electre2(plant, plantw, plantfns, scales = fill(4, 7))
        @test result isa Electre2Result
        @test isapprox(result.concordance, [
            1 0.373 0.412 0.843 0.549
            0.941 1 1 1 0.706
            0.941 0.902 1 1 0.706
            0.667 0.314 0.314 1 0.549
            0.843 0.765 0.765 0.882 1
        ], atol = 1e-8)
        @test result.discordance ≈ [
            0 0.75 0.75 0.25 0.5
            0.25 0 0 0 0.5
            0.5 0.25 0 0 0.75
            0.75 0.75 0.75 0 1
            0.25 1 1 0.25 0
        ]
        @test Set(Tuple.(findall(result.strong))) ==
              Set([(1, 4), (2, 1), (2, 3), (2, 4), (3, 1), (3, 4), (5, 1), (5, 4)])
        # 2 = 5 > 3 > 1 > 4 and 2 > 5 = 3 > 1 > 4
        @test result.descending == [4, 1, 3, 5, 1]
        @test result.ascending == [4, 1, 2, 5, 2]
        @test result.ranking == [2, 5, 3, 1, 4]
        @test result.bestIndex == 2
        @test result.relations[2, 5] == :P
        @test result.relations[5, 2] == :N
        @test !(:R in result.relations)

        # The third alternative is replaced by a worse one. 2 = 5 > 3 = 1 > 4 in both of the rankings
        worse = copy(plant)
        worse[3, :] .-= 1
        result = electre2(worse, plantw, plantfns, scales = fill(4, 7))
        @test result.weak[3, 4] && !result.strong[3, 4]
        @test result.descending == result.ascending == [3, 1, 3, 5, 1]
        @test result.relations[1, 3] == :I

        # The alternatives on a circuit are in the same class
        cycle = electre2([3 1 2; 2 3 1; 1 2 3; 0 0 0], fill(1 / 3, 3), fill(maximum, 3), c = (0.6, 0.6, 0.6), d = (0.7, 0.7))
        @test cycle.descending == cycle.ascending == [1, 1, 1, 4]

        @test_throws ArgumentError electre2(plant, plantw, plantfns, c = (0.9, 0.8, 0.7))
        @test_throws ArgumentError electre2(plant, plantw, plantfns, d = (0.5, 0.2))
    end

    @testset "ELECTRE III" begin
        @testset "Distillation example of Roy (1978)" begin
            credibility = zeros(8, 8)
            for (a, b, x) in [
                (1, 2, 1), (1, 3, 0.5), (1, 4, 0.75), (1, 5, 0.5), (1, 7, 0.5), (1, 8, 1), (2, 1, 0.5), (2, 3, 1),
                (2, 4, 0.5), (2, 5, 1), (2, 7, 1), (2, 8, 0.75), (3, 5, 0.75), (3, 7, 0.5), (4, 3, 0.75), (4, 5, 1),
                (4, 6, 0.75), (4, 7, 0.75), (5, 3, 0.75), (5, 7, 0.5), (6, 2, 0.75), (6, 7, 1), (8, 7, 1),
            ]
                credibility[a, b] = x
            end
            descending, ascending = JMcDM.ELECTRE3.distillationranks(credibility, x -> 0.15)
            @test descending == [1, 2, 6, 3, 6, 4, 8, 4]
            @test ascending == [1, 4, 5, 2, 7, 3, 8, 5]
            relations = JMcDM.Outranking.intersection(descending, ascending)
            @test relations[2, 4] == relations[4, 2] == relations[2, 6] == :R
            @test relations[2, 8] == :P
        end

        # Example 4.2 of Wang (2007), waste incineration strategies in Switzerland
        decmat = [
            125 866 9.81 218 1.41 542 483 23 1.5 1 1
            11980 900 11.45 189 1.45 452 303 12 1.5 6 6
            31054 883 9.86 172 1.82 341 311 0 0 3 3
            28219 840 10.38 171 1.95 339 318 0 0 3 3
            31579 903 10.74 165 1.7 312 281 0 0 5 5
            39364 922 13.87 167 1.65 287 269 0 0 8 7
            125 769 9.33 182 1.64 458 180 0 1.5 1 1
            8075 896 9.82 172 1.7 408 121 0 1.5 6 6
            3089 770 9.39 177 1.9 430 228 0 1 2 2
            6449 766 7.22 172 1.65 401 157 0 1 4 4
            12074 897 10.61 169 1.65 378 162 0 1 7 6
        ]
        w = [0.16, 0.033, 0.033, 0.097, 0.097, 0.16, 0.097, 0.16, 0.033, 0.033, 0.097]
        fns = [j in (2, 6, 7) ? maximum : minimum for j = 1:11]
        q10, p20 = x -> 0.1x, x -> 0.2x
        qs = [1000, q10, q10, 5, q10, q10, q10, 2, 0.2, 0, 0]
        ps = [2000, p20, p20, 10, p20, p20, p20, 4, 0.4, 1, 1]

        @testset "Example without veto" begin
            result = electre3(decmat, w, fns, qs, ps)
            @test result isa Electre3Result
            @test all(isapprox.(
                result.credibility[1, :], [1, 0.74, 0.71, 0.71, 0.71, 0.71, 0.74, 0.74, 0.71, 0.68, 0.71], atol = 0.0051))
            @test all(isapprox.(
                result.credibility[10, :], [0.40, 0.81, 0.72, 0.74, 0.81, 0.84, 0.60, 0.98, 0.61, 1, 0.98], atol = 0.0051))
            @test result.credibility == result.concordance
            # 9 > 4 > 7 > 10 > 3 = 5 = 8 = 11 > 1 > 2 > 6 and 1 = 7 > 9 > 4 > 10 > 2 = 5 > 3 = 11 > 8 > 6
            @test result.descending == [9, 10, 5, 2, 5, 11, 3, 5, 1, 4, 5]
            @test result.ascending == [1, 6, 8, 4, 6, 11, 1, 10, 3, 5, 8]
            @test result.relations[7, 9] == :R
            @test result.relations[3, 11] == :I
            @test result.relations[9, 4] == :P

            # The first alternative is replaced by a worse one
            worse = copy(decmat)
            worse[1, [1, 6]] = [2125, 452]
            result = electre3(worse, w, fns, qs, ps)
            # The first alternative is better than the second one in the descending ranking of the thesis, which tests 
            # (1 - s)S(a, b) > S(b, a). They are in the same class with the rule of Roy (1978), S(a, b) > S(b, a) + s
            @test result.descending == [9, 9, 5, 3, 5, 11, 1, 5, 2, 4, 5]
            @test result.ascending == [2, 6, 8, 4, 6, 11, 1, 10, 2, 5, 8]
            @test result.bestIndex == 7
        end

        @testset "Veto" begin
            # The advantage of the second alternative on the second criterion is 6
            decmat2 = [10 0; 0 6]
            run(v) = electre3(decmat2, [0.6, 0.4], [maximum, maximum], [1, 1], [2, 2], vs = [Inf, v])
            @test run(Inf).credibility[1, 2] ≈ 0.6
            @test run(6).credibility[1, 2] == 0
            # The discordance is (6 - 2) / (7 - 2) = 0.8
            @test run(7).credibility[1, 2] ≈ 0.6 * 0.2 / 0.4
            # The discordance is 0.4, which is less than the concordance
            @test run(12).credibility[1, 2] ≈ 0.6
            @test run(6).concordance[1, 2] ≈ 0.6
        end

        @test_throws ArgumentError electre3(decmat, w, fns, qs[1:3], ps)
        @test_throws ArgumentError electre3(decmat, w, fns, ps, qs)
        @test_throws ArgumentError electre3(decmat, w, fns, qs, ps, s = x -> -1.0)
        @test all(==(1), electre3(ones(3, 2), [0.5, 0.5], [maximum, minimum], [0, 0], [0, 0]).descending)
    end

    @testset "Dispatch, directions, and errors" begin
        setting = MCDMSetting(plant, plantw, plantfns)
        scales = fill(4.0, 7)
        qs, ps = fill(0, 7), fill(1, 7)

        m1 = Electre1Method(c = 0.8, d = 0.3, scales = scales)
        m2 = Electre2Method(scales = scales)
        m3 = Electre3Method(qs, ps, vs = fill(3, 7))
        @test mcdm(setting, m1).kernel == electre1(setting, c = 0.8, d = 0.3, scales = scales).kernel
        @test mcdm(setting, m2).scores == electre2(setting, scales = scales).scores
        @test mcdm(setting, m3).scores == electre3(setting, qs, ps, vs = fill(3, 7)).scores

        # Maximizing a criterion is the same as minimizing its negative
        fns = [minimum; plantfns[2:7]]
        negative = plant .* [-1 1 1 1 1 1 1]
        @test electre1(negative, plantw, fns).outranking == electre1(plant, plantw, plantfns).outranking
        @test electre2(negative, plantw, fns).scores == electre2(plant, plantw, plantfns).scores
        @test electre3(negative, plantw, fns, qs, ps).credibility == electre3(plant, plantw, plantfns, qs, ps).credibility

        ranks = copeland(plant, plantw, plantfns, [m2, m3])
        @test ranks["Electre2"][2] == 1
        @test_throws ArgumentError copeland(plant, plantw, plantfns, [m1])
        @test_throws ArgumentError electre1(plant, plantw, plantfns, c = 1.2)
        @test_throws ArgumentError electre1(plant, plantw, plantfns, scales = [1.0])
        @test_throws ArgumentError electre1(plant, plantw, plantfns, scales = zeros(7))
        @test_throws ArgumentError electre1(plant, plantw, [fns[1:6]; x -> 1.0])
    end
end
