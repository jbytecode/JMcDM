@testset "ROCOSD" begin
    # Examples of Pala (2023), https://doi.org/10.1016/j.ins.2023.04.009
    normalizations = JMcDM.Normalizations

    @testset "Case 1" begin
        decmat = [
            47177 16.61 8.89 31.05 15.77
            43323 9.08 3.65 29.8 8.44
            59023 13.84 6.06 26.55 12.87
            46821 10.59 3.51 22.46 7.41
            41646 13.24 4.64 24.33 9.33
            26446 10.16 2.38 26.8 9.85
            38381 11.97 4.79 26.45 10.64
            57808 10.29 4.54 23 9.23
            28869 7.68 2.12 31.08 9.05
            38812 8.92 3.38 25.68 8.73
            30721 10.87 4.15 30.36 11.44
            24848 10.77 2.42 30.71 11.37
            26925 9.34 3.06 30.11 10.84
            23269 8.25 2.58 32.57 8.62
            28267 8.13 3.17 29.25 9.17
            21583 7.41 4.66 35.35 11.27
        ]
        fns = [maximum, maximum, maximum, minimum, maximum]
        result = rocosd(decmat, fns)
        @test result isa ROCOSDResult
        @test result.isoptimal
        @test sum(result.w) ≈ 1
        @test all(isapprox.(result.w, [0.2192, 0.1867, 0.1477, 0.2400, 0.2063], atol = 1e-4))
        @test isapprox(result.mmsv, 0.0310, atol = 1e-4)
        @test isapprox(result.mdsdr, 0.0358, atol = 1e-4)
        @test isapprox(result.mdccr, 0.0492, atol = 1e-4)

        # The smallest change that changes the ranking
        Z = normalizations.maxminrangenormalization(decmat, fns)
        changes = Float64[]
        for i = 1:16, k = (i+1):16, j = 1:5
            Z[i, j] == Z[k, j] && continue
            change = sum((Z[i, :] .- Z[k, :]) .* result.w) / (Z[i, j] - Z[k, j])
            (change <= 0 || change < result.w[j] - 1e-6) && push!(changes, abs(change))
        end
        @test isapprox(minimum(changes), result.mmsv, atol = 1e-5)

        sds = [JMcDM.Utilities.std(Z[:, j]) for j = 1:5]
        @test isapprox(maximum(abs.(result.w .- sds ./ sum(sds))), result.mdsdr, atol = 1e-5)

        # Subjective constraints of the paper
        constrained = rocosd(decmat, fns, constraints = [2 => 1, 1 => 3, 3 => 4, 4 => 5])
        @test all(isapprox.(constrained.w, [0.1656, 0.1656, 0.1728, 0.2476, 0.2485], atol = 1e-4))
        @test isapprox(constrained.mmsv, 0.0265, atol = 1e-4)
        @test isapprox(constrained.mdsdr, 0.0692, atol = 1e-4)
        @test isapprox(constrained.mdccr, 0.0416, atol = 1e-4)
    end

    # Case 2 is not used, because the decision matrix in the paper does not give the published weights. The value of P4 
    # for DF6 seems to be 1770 instead of 177 (the published CRITIC weights are obtained with it), but the published 
    # weights of ROCOSD are still not the optimal solution of the model

    @testset "Case 3" begin
        decmat = [30 30 38 29; 19 54 86 29; 19 15 85 28.9; 68 70 60 29]
        fns = fill(maximum, 4)
        sumnormalization = normalizations.dividebycolumnsumnormalization
        result = rocosd(decmat, fns, normalization = sumnormalization)
        @test all(isapprox.(result.w, [0.4263, 0.3606, 0.1876, 0.0255], atol = 1e-4))
        @test isapprox(result.mmsv, 0.1930, atol = 1e-4)
        @test isapprox(result.mdsdr, 0.0245, atol = 1e-4)
        @test isapprox(result.mdccr, 0.2037, atol = 1e-4)

        setting = MCDMSetting(decmat, fill(0.25, 4), fns)
        @test rocosd(setting, normalization = sumnormalization).w ≈ result.w
    end

    @testset "Case 4" begin
        decmat = [5000 3 3 4 3 2; 680 5 3 2 2 1; 2000 3 2 3 4 3; 600 4 3 1 2 2; 800 2 4 3 3 4]
        fns = [minimum, maximum, maximum, maximum, maximum, maximum]
        result = rocosd(decmat, fns, normalization = normalizations.dividebycolumnmaxminnormalization)
        @test all(isapprox.(result.w, [0.2041, 0.2090, 0.1763, 0.1424, 0.1355, 0.1327], atol = 1e-4))
        @test isapprox(result.mmsv, 0.0809, atol = 1e-4)
        @test isapprox(result.mdsdr, 0.0633, atol = 1e-4)
        @test isapprox(result.mdccr, 0.0285, atol = 1e-4)
    end

    @testset "Constant criteria" begin
        varying = [21.0 5 3; 14 9 8; 17 2 5; 30 4 6]
        fns = [maximum, minimum, maximum]
        expected = rocosd(varying, fns).w
        w = rocosd(hcat(fill(0.1, 4), varying), [maximum; fns]).w
        @test w[1] == 0
        @test isapprox(w[2:4], expected, atol = 1e-5)

        @test rocosd([1.0 2; 1 3; 1 5], [maximum, maximum]).w ≈ [0, 1]
        @test rocosd(fill(0.1, 3, 4), fill(maximum, 4)).w == fill(0.25, 4)
        # The same criteria
        @test isapprox(rocosd([1.0 1; 2 2; 4 4], [maximum, maximum]).w, [0.5, 0.5], atol = 1e-5)
    end

    @test_throws ArgumentError rocosd([1.0 2; 2 1], [maximum, maximum], constraints = [1 => 3])
end
