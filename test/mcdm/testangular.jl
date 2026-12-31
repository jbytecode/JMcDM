@testset "Angular" begin
    # Example of Shuai et al. (2012), https://doi.org/10.1109/CCDC.2012.6244621, 
    # as given in the tests of the Python packages crispyn and pymcdm
    decmat = [30 30 38 29; 19 54 86 29; 19 15 85 28.9; 68 70 60 29]
    fns = fill(maximum, 4)
    w = fill(0.25, 4)

    result = angular(decmat, fns)
    @test result isa AngularResult
    @test all(isapprox.(result.w, [0.4150, 0.3612, 0.2227, 0.0012], atol = 1e-4))
    @test sum(result.w) ≈ 1

    @test angular(MCDMSetting(decmat, w, fns)).w == result.w

    # Definition of the method: the angles between the criteria and the reference vector
    reference = fill(1 / 4, 4)
    angles = map(1:4) do j
        x = decmat[:, j] ./ sum(decmat[:, j])
        acos(sum(x .* reference) / sqrt(sum(x .^ 2) * sum(reference .^ 2)))
    end
    @test result.w ≈ angles ./ sum(angles)

    # The weights do not depend on the units and the directions of the criteria
    @test angular(decmat .* [1 10 100 1000], fill(minimum, 4)).w ≈ result.w

    # Custom normalization
    custom = JMcDM.Normalizations.maxminrangenormalization
    @test angular(MCDMSetting(decmat, w, fns), normalization = custom).w ==
          angular(decmat, fns, normalization = custom).w
    @test angular(decmat, fns, normalization = custom).w != result.w

    # A constant criterion has no weight, the weights are equal if all of them are constant
    constant = [0.1 1.5 3 0; 0.1 2 5 0; 0.1 4 4 0]
    @test angular(constant, fill(maximum, 4)).w[[1, 4]] == [0, 0]
    @test sum(angular(constant, fill(maximum, 4)).w) ≈ 1
    @test angular(fill(0.1, 3, 3), [maximum, minimum, maximum]).w == fill(1 / 3, 3)
end
