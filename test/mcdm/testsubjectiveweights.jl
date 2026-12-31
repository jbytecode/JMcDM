@testset "Subjective weighting methods" begin

    @testset "FUCOM" begin
        # Examples 1 and 2 of Pamučar et al. (2018), https://doi.org/10.3390/sym10090393
        result = fucom(cumprod([1, 1.08, 1.25, 1.45]))
        @test result isa FUCOMResult
        @test all(isapprox.(result.w, [0.315, 0.291, 0.233, 0.161], atol = 1e-3))

        result = fucom([2.1, 1, 3, 3, 7])
        @test all(isapprox.(result.w, [0.208, 0.437, 0.146, 0.146, 0.063], atol = 1e-3))
        @test sum(result.w) ≈ 1

        # The conditions of the method are satisfied with zero deviation
        w = fucom([1, 2, 3, 6]).w
        @test w[1:3] ./ w[2:4] ≈ [2, 3 / 2, 2]
        @test w[1:2] ./ w[3:4] ≈ [3, 3]

        @test fucom([1, 1, 1]).w == fill(1 / 3, 3)
        @test_throws ArgumentError fucom([2, 3, 4])
        @test_throws ArgumentError fucom([1, 0.5, 4])
        @test_throws ArgumentError fucom(Float64[])
    end

    @testset "LBWA" begin
        # Examples of Žižović and Pamučar (2019), https://doi.org/10.31181/dmame1902102z,
        # as given in the tests of the Python package crispyn
        result = lbwa([1, 1, 1, 2, 1, 1, 1, 2], [4, 0, 5, 2, 2, 4, 3, 1])
        @test result isa LBWAResult
        @test result.elasticity == 7
        @test all(isapprox.(result.w, [0.121, 0.191, 0.111, 0.084, 0.148, 0.121, 0.134, 0.089], atol = 6e-4))
        @test sum(result.w) ≈ 1

        result = lbwa([1, 7, 2, 2, 1, 4, 7, 1, 1], [4, 1, 1, 2, 0, 2, 3, 1, 2])
        @test result.elasticity == 5
        @test all(isapprox.(result.w, [0.124, 0.031, 0.102, 0.093, 0.224, 0.051, 0.029, 0.186, 0.160], atol = 6e-4))

        # Çakır and Akel (2022), https://doi.org/10.17093/alphanumeric.1028864
        levels, values = [1, 1, 1, 3], [2, 1, 0, 3]
        @test all(isapprox.(lbwa(levels, values).w, [0.244, 0.293, 0.366, 0.097], atol = 1e-3))
        @test lbwa(levels, values, elasticity = 4).w == lbwa(levels, values).w

        # The criteria of the same level are closer for the larger elasticity coefficients
        @test lbwa(levels, values, elasticity = 1e9).w ≈ [3, 3, 3, 1] ./ 10

        @test_throws ArgumentError lbwa([1, 1], [0, 1, 2])
        @test_throws ArgumentError lbwa([0, 1], [0, 0])
        @test_throws ArgumentError lbwa([1, 1], [0, -1])
        @test_throws ArgumentError lbwa([1, 2], [1, 0])
        @test_throws ArgumentError lbwa([1, 1], [0, 3])
        @test_throws ArgumentError lbwa(levels, values, elasticity = 3)
        @test_throws ArgumentError lbwa(Int[], Int[])
    end

    @testset "SWARA" begin
        # Example of Karabasevic et al. (2015), Acta Montanistica Slovaca 20.2, as given in the tests of crispyn
        s = [0, 0, 0.35, 0.2, 0.3, 0, 0.4]
        result = swara(s)
        @test result isa SWARAResult
        @test all(isapprox.(result.w, [0.215, 0.215, 0.159, 0.133, 0.102, 0.102, 0.073], atol = 6e-4))
        @test sum(result.w) ≈ 1

        # Table 1 of Stanujkic et al. (2021)
        @test all(isapprox.(swara([0, 0, 0.5, 0.5]).w, [0.32, 0.32, 0.21, 0.14], atol = 6e-3))

        # The third criterion is the most important one and the first one is the least important
        sorted = swara([0, 0.1, 0.2])
        unsorted = swara([0, 0.1, 0.2], order = [3, 2, 1])
        @test unsorted.w == reverse(sorted.w)
        order = [2, 3, 1]
        @test swara([0, 0.1, 0.2], order = order).w[order] == sorted.w

        @test_throws ArgumentError swara([0.1, 0.2])
        @test_throws ArgumentError swara([0, -0.2])
        @test_throws ArgumentError swara([0, 0.2], order = [1, 1])
        @test_throws ArgumentError swara([0, 0.2], order = [1, 2, 3])
        @test_throws ArgumentError swara(Float64[])
    end

    @testset "PIPRECIA-S" begin
        # Tables 3, 4, and 11 of Stanujkic et al. (2021), Romanian Journal of Economic Forecasting 24.4
        result = piprecias([1, 1, 0.5, 0.25])
        @test result isa PIPRECIASResult
        @test all(isapprox.(result.w, [0.31, 0.31, 0.21, 0.18], atol = 6e-3))
        @test sum(result.w) ≈ 1
        @test all(isapprox.(piprecias([1, 0.9, 0.8, 0.65, 0.6]).w, [0.24, 0.22, 0.20, 0.18, 0.17], atol = 6e-3))
        @test all(isapprox.(piprecias([1, 1.2, 1.3, 0.8, 0.5]).w, [0.19, 0.24, 0.28, 0.16, 0.13], atol = 6e-3))

        @test piprecias([1, 1, 1]).w == fill(1 / 3, 3)
        @test_throws ArgumentError piprecias([0.9, 1])
        @test_throws ArgumentError piprecias([1, 2])
        @test_throws ArgumentError piprecias([1, 0])
        @test_throws ArgumentError piprecias(Float64[])
    end

    @testset "SIWEC" begin
        # Tables 2, 3, and 4 of Puška et al. (2024), https://doi.org/10.1016/j.mex.2024.102930
        ratings = [
            8 10 7 9 9 5 7 9 7 4 4
            9 9 7 8 9 6 7 9 6 4 4
            9 8 7 9 9 5 7 10 5 4 4
            10 8 7 8 9 6 7 8 5 3 4
            9 9 9 8 9 7 7 8 5 5 4
            9 10 8 8 8 7 6 8 4 5 5
            9 10 7 8 9 7 8 8 5 5 3
        ]
        result = siwec(ratings)
        @test result isa SIWECResult
        @test all(isapprox.(result.deviations, [0.209, 0.192, 0.219, 0.214, 0.185, 0.187, 0.209], atol = 6e-4))
        @test all(isapprox.(
            result.w,
            [0.116, 0.117, 0.095, 0.107, 0.114, 0.078, 0.090, 0.110, 0.068, 0.055, 0.051],
            atol = 6e-4,
        ))
        @test sum(result.w) ≈ 1
        @test siwec(ratings ./ 2).w ≈ result.w

        # A decision maker with equal ratings has no effect
        @test siwec([ratings; fill(7, 1, 11)]).w ≈ result.w
        @test siwec([7 7 7; 9 9 9]).w == fill(1 / 3, 3)

        # One decision maker
        @test siwec([1 2 5]).w ≈ [1, 2, 5] ./ 8

        @test_throws ArgumentError siwec([1 -2 5])
        @test_throws ArgumentError siwec([0 0 0])
        @test_throws ArgumentError siwec(zeros(0, 3))
    end

    @testset "RANCOM" begin
        # Example of the documentation of the Python package pymcdm
        result = rancom([1, 2, 4, 3])
        @test result isa RANCOMResult
        @test result.w == [0.4375, 0.3125, 0.0625, 0.1875]

        # Example of Więckowski et al. (2023), https://doi.org/10.1016/j.engappai.2023.106114,
        # as given in the tests of pymcdm
        comparisons = [
            0.5 0.5 1 1 1 1 1
            0.5 0.5 1 1 1 1 1
            0 0 0.5 1 1 1 0
            0 0 0 0.5 0 0 0
            0 0 0 1 0.5 0 0
            0 0 0 1 1 0.5 0
            0 0 1 1 1 1 0.5
        ]
        result = rancom(comparisons)
        @test all(isapprox.(result.w, [0.2449, 0.2449, 0.1429, 0.0204, 0.0612, 0.1020, 0.1837], atol = 1e-4))
        @test sum(result.w) ≈ 1

        # The same comparisons with the ranks
        @test rancom([1, 1, 4, 7, 6, 5, 3]).comparisonMatrix == comparisons
        @test rancom([1, 1, 4, 7, 6, 5, 3]).w == result.w

        @test rancom([1, 1, 1]).w == fill(1 / 3, 3)
        @test_throws ArgumentError rancom([0.5 1 1; 0 0.5 1])
        @test_throws ArgumentError rancom([0.5 0.7; 0.3 0.5])
        @test_throws ArgumentError rancom([0.5 1; 1 0.5])
        @test_throws ArgumentError rancom(Int[])
    end

    @testset "ROC, RRW, and RSW" begin
        # The formulas for four criteria, calculated by hand
        expected = [
            (roc, ROCResult, [25 / 48, 13 / 48, 7 / 48, 3 / 48]),
            (rrw, RRWResult, [12, 6, 4, 3] ./ 25),
            (rsw, RSWResult, [4, 3, 2, 1] ./ 10),
        ]
        for (method, resulttype, w) in expected
            result = method([1, 2, 3, 4])
            @test result isa resulttype
            @test result.w ≈ w

            # The weights are in the order of the criteria
            @test method([2, 1, 4, 3]).w ≈ w[[2, 1, 4, 3]]
            @test method([3, 1, 2, 4]).w ≈ w[[3, 1, 2, 4]]

            # The criteria with the same rank share the weights of their positions
            tied = [w[1], (w[2] + w[3]) / 2, (w[2] + w[3]) / 2, w[4]]
            @test method([1, 2, 2, 4]).w ≈ tied
            @test method([1, 2, 2, 3]).w ≈ tied
            @test method([1, 2.5, 2.5, 4]).w ≈ tied
            @test method([5, 5, 5]).w ≈ fill(1 / 3, 3)

            for m in 1:10
                @test sum(method(collect(1:m)).w) ≈ 1
            end
            @test_throws ArgumentError method(Int[])
            @test_throws ArgumentError method([1, NaN])
        end
    end

    @testset "SBWM" begin
        # Examples 1 and 2 of Amiri et al. (2021), https://doi.org/10.3390/su13084487
        result = sbwm([1, 4, 5, 9], [9, 3, 2, 1])
        @test result isa SBWMResult
        @test all(isapprox.(result.weightsToBest, [0.641, 0.160, 0.128, 0.071], atol = 1e-3))
        @test all(isapprox.(result.weightsToWorst, [0.600, 0.200, 0.133, 0.0667], atol = 1e-3))
        @test all(isapprox.(result.w, [0.620, 0.180, 0.131, 0.068], atol = 1e-3))
        @test isapprox(result.consistency, 0.090, atol = 1e-3)
        @test sum(result.w) ≈ 1

        result = sbwm([3, 8, 4, 1, 5], [3, 1, 2, 8, 2])
        @test all(isapprox.(result.w, [0.181, 0.064, 0.128, 0.512, 0.115], atol = 1e-3))
        @test isapprox(result.consistency, 0.066, atol = 2e-3)

        # Fully consistent judgments
        result = sbwm([1, 2, 4, 8], [8, 4, 2, 1])
        @test isapprox(result.consistency, 0, atol = 1e-12)
        @test result.w ≈ [8, 4, 2, 1] ./ 15

        @test sbwm([1, 4, 5, 9], [9, 3, 2, 1], alpha = 1).w ≈ [1, 1 / 4, 1 / 5, 1 / 9] ./ (1 + 1 / 4 + 1 / 5 + 1 / 9)
        @test sbwm([1, 4, 5, 9], [9, 3, 2, 1], alpha = 0).w ≈ [9, 3, 2, 1] ./ 15

        @test_throws ArgumentError sbwm([1, 2], [2, 1, 3])
        @test_throws ArgumentError sbwm([2, 3], [3, 1])
        @test_throws ArgumentError sbwm([1, 3], [3, 2])
        @test_throws ArgumentError sbwm([1, 3], [3, 1], alpha = 1.5)
        @test_throws ArgumentError sbwm(Int[], Int[])
    end

    @testset "Weights in a ranking method" begin
        df = [21.0 5 3; 14 9 8; 17 2 5]
        fns = [maximum, minimum, maximum]
        for result in [
            fucom([1, 2, 3]), lbwa([1, 1, 2], [0, 1, 1]), swara([0, 0.2, 0.3]),
            piprecias([1, 0.9, 1.2]), siwec([5 7 9; 4 8 8]), rancom([2, 1, 3]),
            roc([2, 1, 3]), rrw([2, 1, 3]), rsw([2, 1, 3]), sbwm([2, 1, 4], [2, 4, 1]),
        ]
            @test topsis(df, result.w, fns).bestIndex in 1:3
        end
    end
end
