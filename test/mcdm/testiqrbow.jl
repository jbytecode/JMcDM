@testset "IQRBOW" begin
    @testset "Example of Erbey (2024)" begin
        # Table 3 of "Multi-criteria investment decision making for proof-of-work coins: IQRBOW-based VIKOR approach"
        fns = [maximum, minimum, minimum, maximum]
        published = [0.0529, 0.4005, 0.3060, 0.2406]

        normalized = [
            1.0000 0.2576 0.5559 0.7526
            0.0100 0.0169 0.4168 0.4546
            0.0628 0.0000 0.2808 0.5856
            0.2388 0.2800 0.5791 0.4893
            0.0066 0.2961 0.5964 0.3819
            0.0130 0.5905 0.7570 0.3222
            0.0022 0.4351 0.6443 0.3286
            0.0031 0.1248 0.0000 1.0000
            0.0035 0.6239 0.8133 0.3359
            0.0030 0.0065 0.3411 0.4815
        ]
        result = iqrbow(normalized, fns, normalization = (mat, fns) -> mat)
        @test result isa IQRBOWResult
        @test all(isapprox.(result.w, published, atol = 1.5e-4))
        @test sum(result.w) ≈ 1

        # The values of the decision matrix are rounded to two digits in the paper, so the tolerance is larger
        decmat = [
            4086.15 0.24 1.73 2.17
            40.66 0.32 2.27 1.31
            256.65 0.32 2.80 1.69
            975.86 0.23 1.64 1.41
            26.88 0.23 1.57 1.10
            52.92 0.13 0.95 0.93
            9.13 0.18 1.39 0.95
            12.80 0.28 3.90 2.89
            14.23 0.12 0.73 0.97
            12.35 0.32 2.57 1.39
        ]
        result = iqrbow(decmat, fns)
        @test all(isapprox.(result.w, published, atol = 1e-2))

        setting = MCDMSetting(decmat, fill(0.25, 4), fns)
        @test iqrbow(setting).w == result.w

        # The weights do not depend on the units
        @test iqrbow(decmat .* [0.001 100 10 1], fns).w ≈ result.w

        # Custom normalization
        custom = JMcDM.Normalizations.maxminrangenormalization
        @test iqrbow(setting, normalization = custom).w == iqrbow(decmat, fns, normalization = custom).w
        @test iqrbow(decmat, fns, normalization = custom).w != result.w
    end

    @testset "Quartiles" begin
        # Quartiles of 1, 2, 3, 4 are 1.75 and 3.25 with the linear interpolation
        @test iqrbow([4.0 1; 1 2; 3 3; 2 4], [maximum, maximum]).iqr ≈ [1.5, 1.5] ./ 4
        @test iqrbow([1.0 2.0], [maximum, maximum]).w == [0.5, 0.5]
    end

    @testset "Zero interquartile ranges" begin
        # The second criterion is not constant but the middle half of its values are the same
        @test iqrbow([1.0 5; 2 5; 3 5; 4 5; 5 9], [maximum, maximum]).w == [1, 0]
        @test iqrbow([5.0 9; 5 5; 5 5; 5 5; 9 5], [maximum, minimum]).w == [0.5, 0.5]
    end

    @test_throws ArgumentError iqrbow([-1.0 2; 0 3; -4 5], [maximum, maximum])
end
