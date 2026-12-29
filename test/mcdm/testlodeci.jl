@testset "LODECI" begin
    # Example of Nhan and Hang (2026), https://doi.org/10.1590/1517-7076-RMAT-2025-0970
    # The printed matrix does not give the printed weights. In the fourth row, the first
    # value (printed 4) and the third value (printed 50) are replaced by 6 and 45.
    decmat = [
        6 105 45 0.20 450 306 5.4
        6 106 50 0.14 460 320 5.2
        7 88 52 0.22 470 330 6.8
        6 130 45 0.23 420 300 4.3
        3 98 66 0.25 450 286 6.2
        3 140 52 0.41 490 320 5.8
        4 120 48 0.32 512 346 5.4
    ]
    fns = fill(minimum, 7)
    w = fill(1 / 7, 7)

    result = lodeci(decmat, fns)
    @test result isa LODECIResult
    @test all(
        isapprox.(
            result.w,
            [0.2299, 0.1421, 0.1284, 0.2244, 0.0700, 0.0700, 0.1352],
            atol = 1e-4,
        ),
    )
    @test sum(result.w) ≈ 1

    @test lodeci(MCDMSetting(decmat, w, fns)).w == result.w
    @test mcdm(decmat, w, fns, LODECIMethod()).w == result.w

    # Weights of the same example using the max-min range normalization
    custom = JMcDM.Normalizations.maxminrangenormalization
    customw = [0.1524, 0.1439, 0.1515, 0.1410, 0.1372, 0.1388, 0.1352]
    @test all(isapprox.(lodeci(decmat, fns, normalization = custom).w, customw, atol = 1e-4))
    @test mcdm(decmat, w, fns, LODECIMethod(custom)).w ==
          lodeci(decmat, fns, normalization = custom).w

    # Integer decision matrix
    @test lodeci([1 2; 2 4; 4 3], [maximum, minimum]).w ==
          lodeci([1.0 2; 2 4; 4 3], [maximum, minimum]).w

    # A constant criterion has no weight, the weights are equal if all of them are constant
    @test lodeci([0.1 1; 0.1 2; 0.1 3], [maximum, maximum]).w == [0.0, 1.0]
    @test lodeci([1.0 2; 1 2], [maximum, minimum]).w == [0.5, 0.5]
end
