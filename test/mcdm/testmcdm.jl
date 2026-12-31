@testset "mcdm() with default method" begin
    tol = 0.00001

    mat = hcat(
        Float64[9, 8, 7],
        Float64[7, 7, 8],
        Float64[6, 9, 6],
        Float64[7, 6, 6])

    w = Float64[4, 2, 6, 8]

    fns = [maximum, maximum, maximum, maximum]


    result = topsis(mat, w, fns)

    setting = MCDMSetting(mat, w, fns)
    result2 = mcdm(setting)

    @test isa(result2, TopsisResult)
    @test result2.bestIndex == result.bestIndex
    @test result2.scores == result.scores
end

@testset "mcdm() uses the normalization of the method" begin
    mat = [9.0 7 6 7; 8 7 9 6; 7 8 6 6; 6 9 7 9]
    w = [0.2, 0.1, 0.3, 0.4]
    fns = [maximum, minimum, maximum, maximum]
    setting = MCDMSetting(mat, w, fns)

    result_values(result) = [getfield(result, name) for name in fieldnames(typeof(result))]

    custom(data, fns) = Normalizations.dividebycolumnmaxnormalization(data, fns) .^ 2 .+ 0.1

    methods = [
        (topsis, TopsisMethod(), TopsisMethod(custom), ()),
        (moosra, MoosraMethod(), MoosraMethod(custom), ()),
        (electre, ElectreMethod(), ElectreMethod(custom), ()),
        (aras, ArasMethod(), ArasMethod(custom), ()),
        (cocoso, CocosoMethod(), CocosoMethod(0.4, custom), (lambda = 0.4,)),
        (codas, CodasMethod(), CodasMethod(0.03, custom), (tau = 0.03,)),
        (copras, CoprasMethod(), CoprasMethod(custom), ()),
        (rov, ROVMethod(), ROVMethod(custom), ()),
        (grey, GreyMethod(), GreyMethod(0.4, custom), (zeta = 0.4,)),
        (mabac, MabacMethod(), MabacMethod(custom), ()),
        (mairca, MaircaMethod(), MaircaMethod(custom), ()),
        (saw, SawMethod(), SawMethod(custom), ()),
        (vikor, VikorMethod(), VikorMethod(0.4, custom), (v = 0.4,)),
        (waspas, WaspasMethod(), WaspasMethod(0.4, custom), (lambda = 0.4,)),
        (wpm, WPMMethod(), WPMMethod(custom), ()),
        (lmaw, LMAWMethod(), LMAWMethod(custom), ()),
        (piv, PIVMethod(), PIVMethod(custom), ()),
    ]

    for (f, default, method, options) in methods
        @testset "$f" begin
            expected = result_values(f(mat, w, fns; normalization = custom, options...))
            @test isequal(result_values(mcdm(mat, w, fns, method)), expected)
            @test isequal(result_values(mcdm(setting, method)), expected)
            @test !isequal(result_values(f(mat, w, fns; options...)), expected)
            @test isequal(result_values(mcdm(mat, w, fns, default)), result_values(f(mat, w, fns)))
        end
    end

    @testset "psi" begin
        expected = psi(mat, fns, normalization = custom).scores
        @test mcdm(mat, w, fns, PSIMethod(custom)).scores == expected
        @test psi(mat, fns).scores != expected
        @test mcdm(mat, w, fns, PSIMethod()).scores == psi(mat, fns).scores
    end
end

@testset "mcdm() does not accept the weighting methods" begin
    mat = [9.0 7 6; 8 7 9; 7 8 6]
    setting = MCDMSetting(mat, fill(1 / 3, 3), fill(maximum, 3))

    for method in [CriticMethod(), MERECMethod(), LOPCOWMethod(), MPSIMethod(), LODECIMethod()]
        @test_throws ArgumentError mcdm(setting, method)
    end
end
