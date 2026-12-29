@testset "WEDBA tests" verbose = true begin
    # Example 3 of Rao & Singh (2012)
    decmat = [
        102 3000 200 94 0.1364
        84 1800 140 82 0.6667
        123 2200 230 56 0.5
        224 2500 180 98 0.3333
    ]
    fns = [minimum, maximum, maximum, maximum, maximum]
    w = [0.1159, 0.2065, 0.2429, 0.3395, 0.0952]

    @testset "Paper example 3" begin
        result = wedba(decmat, w, fns)

        @test result isa WEDBAResult
        @test all(isapprox.(result.scores, [0.7512, 0.4189, 0.4319, 0.6344], atol = 2e-4))
        @test result.ranking == [1, 4, 3, 2]
        @test result.bestIndex == 1

        objective = wedba(decmat, [0.2961, 0.0664, 0.0605, 0.082, 0.495], fns)
        @test all(isapprox.(objective.scores, [0.3230, 0.8579, 0.6149, 0.3209], atol = 2e-4))

        integrated = wedba(decmat, [0.2491, 0.0995, 0.1068, 0.2022, 0.3423], fns)
        @test all(isapprox.(integrated.scores, [0.4432, 0.7271, 0.5232, 0.4167], atol = 2e-4))
    end

    @testset "Paper example 1" begin
        # Table 2 of the paper prints 208.37 for the second alternative, however, the 
        # standardized data and the results of the paper are obtained using 207.37
        example1 = [
            185.95 8 8.28 0.0119 0.026 0.069
            207.37 9 3.75 0.0595 0.026 0.0575
            206.38 8 7.85 0.0714 0.0519 0.0345
            189.66 8 8.28 0.0714 0.0779 0.046
            211.46 8 7.71 0.0714 0.039 0.046
            264.07 5 2.07 0.0357 0.0519 0.069
            228.0 8 14.0 0.0476 0.039 0.023
            185.59 9 6.25 0.0476 0.013 0.0575
            185.85 9 7.85 0.0357 0.026 0.0575
            236.15 8 7.85 0.0595 0.0779 0.069
            183.18 8 2.0 0.0952 0.1169 0.092
            204.18 8 13.3 0.0357 0.039 0.0575
            225.26 8 8.14 0.0714 0.039 0.0345
            202.82 8 8.0 0.0357 0.0779 0.0575
            170.14 9 8.28 0.0952 0.1169 0.092
            216.38 9 7.71 0.0476 0.0519 0.069
            179.8 8 10.3 0.0476 0.0779 0.0345
            185.75 10 10.16 0.0595 0.0519 0.0345
        ]
        result = wedba(
            example1,
            [0.2, 0.2, 0.15, 0.1, 0.2, 0.15],
            [minimum, maximum, minimum, maximum, maximum, maximum],
        )

        @test all(isapprox.(result.scores,
            [0.4845, 0.5330, 0.4621, 0.5539, 0.4474, 0.3281, 0.3712, 0.5326, 0.5385,
             0.4842, 0.7643, 0.4482, 0.4074, 0.5188, 0.7472, 0.5350, 0.5426, 0.5949], atol = 2e-4))
        @test result.ranking == [11, 15, 18, 4, 17, 9, 16, 2, 8, 14, 1, 10, 3, 12, 5, 13, 7, 6]
    end

    @testset "Method interface" begin
        result = wedba(decmat, w, fns)

        @test mcdm(decmat, w, fns, WEDBAMethod()).scores == result.scores
        @test wedba(MCDMSetting(decmat, w, fns)).scores == result.scores

        custom = JMcDM.Normalizations.maxminrangenormalization
        @test mcdm(decmat, w, fns, WEDBAMethod(custom)).scores ==
              wedba(decmat, w, fns, normalization = custom).scores
    end

    @testset "Constant column and identical alternatives" begin
        constant = wedba([1.0 7; 2 7; 3 7], [0.5, 0.5], [maximum, maximum])
        @test constant.scores ≈ [0.0, 0.5, 1.0]

        identical = wedba([1.0 2; 1 2], [0.5, 0.5], [maximum, minimum])
        @test identical.scores == [0.5, 0.5]
    end
end
