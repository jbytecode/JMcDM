@testset "GMD-CRITIC" begin
    # Example of Krishnan et al. (2026), https://doi.org/10.17576/jqma.2204.2026.02
    # The last alternative is an outlier
    decmat = [
        75 69 73 61 44 68 18 62 14.5 8.2
        74 67 72 60 42 70 17 64 14 7.9
        72 65 70 58 40 71 18 65 13.8 7.8
        77 70 75 63 46 73 16 67 13.5 7.5
        79 72 76 65 48 74 16 68 13.2 7.2
        80 74 78 66 50 76 15 70 13 7
        82 76 80 68 52 78 15 72 12.8 6.8
        84 78 82 70 55 80 14 74 12.5 6.5
        85 80 83 72 57 82 14 75 12.2 6.2
        87 82 85 74 60 84 13 77 12 6
        88 84 87 76 63 86 13 79 11.8 5.8
        90 86 88 78 66 88 12 81 11.5 5.5
        91 88 90 80 69 90 12 83 11.2 5.2
        93 90 92 82 72 92 11 85 11 5
        99 130 98 120 150 140 5 140 25 1
    ]
    # The paper defines C7 as a benefit criterion and normalizes it so, but the published correlations, and so the 
    # weights, are obtained only if it is a cost criterion.
    fns = [fill(maximum, 6); minimum; maximum; fill(minimum, 2)]

    # The published mean differences are divided by n^2 instead of n(n - 1), which is the definition in the paper. 
    # This does not change the weights.
    published(gmd, n) = gmd .* (n - 1) ./ n

    @testset "Without the outlier" begin
        result = gmdcritic(decmat[1:14, :], fns)
        @test result isa GMDCRITICResult
        @test all(isapprox.(published(result.gmd, 14), [0.3542, 0.3580, 0.3548, 0.3576, 0.3552, 0.3597, 0.3528, 0.3540, 0.3429, 0.3591], atol = 1e-4))
        @test all(isapprox.(result.conflicts, [0.1004, 0.1028, 0.0910, 0.0849, 0.1061, 0.0959, 0.1494, 0.0975, 0.1573, 0.0934], atol = 1e-4))
        @test all(isapprox.(result.w, [0.0931, 0.0964, 0.0846, 0.0795, 0.0987, 0.0903, 0.1380, 0.0904, 0.1412, 0.0878], atol = 1e-4))
    end

    @testset "With the outlier" begin
        result = gmdcritic(decmat, fns)
        @test all(isapprox.(published(result.gmd, 15), [0.3156, 0.2209, 0.3194, 0.2220, 0.1980, 0.2092, 0.2570, 0.1978, 0.1845, 0.2359], atol = 5e-4))
        @test all(isapprox.(result.conflicts, [2.1303, 1.9587, 2.1242, 1.9528, 2.2462, 2.0936, 1.8275, 2.2326, 14.2579, 1.8601], atol = 1e-4))
        @test all(isapprox.(published(result.scores, 15), [0.6723, 0.4327, 0.6785, 0.4335, 0.4447, 0.4379, 0.4696, 0.4416, 2.6311, 0.4388], atol = 5e-4))
        @test all(isapprox.(result.w, [0.0949, 0.0611, 0.0958, 0.0612, 0.0628, 0.0618, 0.0663, 0.0624, 0.3716, 0.0620], atol = 1e-4))
        @test sum(result.w) ≈ 1

        setting = MCDMSetting(decmat, fill(0.1, 10), fns)
        @test gmdcritic(setting).w == result.w

        # Custom normalization
        custom = JMcDM.Normalizations.dividebycolumnsumnormalization
        @test gmdcritic(setting, normalization = custom).w == gmdcritic(decmat, fns, normalization = custom).w
        @test gmdcritic(decmat, fns, normalization = custom).w != result.w
    end
end
