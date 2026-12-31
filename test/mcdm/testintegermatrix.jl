@testset "Integer decision matrices" begin
    mat = [250 16 12 5; 200 16 8 3; 300 32 16 4; 275 8 8 4; 225 16 16 2]
    w = [0.25, 0.25, 0.25, 0.25]
    fns = [minimum, maximum, maximum, maximum]

    @testset "ranking methods" begin
        methods = [aras, cocoso, codas, copras, cradis, edas, grey, lmaw, mabac,
            mairca, marcos, moosra, ocra, piv, ram, rov, saw, topsis, vikor, waspas, wpm,
            mara, rafsi, regime, macbeth, maut]

        for method in methods
            @test method(mat, w, fns).scores ≈ method(float(mat), w, fns).scores
        end

        @test electre(mat, w, fns).C ≈ electre(float(mat), w, fns).C
        @test electre(mat, w, fns).D ≈ electre(float(mat), w, fns).D

        refs = [250.0, 16.0, 12.0, 4.0]
        @test ervd(mat, w, fns, refs).scores ≈ ervd(float(mat), w, fns, refs).scores
    end

    @testset "weighting methods" begin
        for method in [cilos, critic, idocriw, lopcow, merec, psi, sd, ccsd, dcritic, itara, wenslo, spc,
            maxc, logsta, crisus, centroidous, sciv, angular, criticm, gmdcritic, iqrbow]
            intresult = method(mat, fns)
            floatresult = method(float(mat), fns)
            field = first(intersect((:w, :weights, :scores), propertynames(intresult)))
            @test getproperty(intresult, field) ≈ getproperty(floatresult, field)
        end
    end

    @testset "normalizations" begin
        N = JMcDM.Normalizations
        for normalization in [N.dividebycolumnmaxminnormalization, N.dividebycolumnsumnormalization,
            N.groupeddividebymaxminnormalization, N.inversedividebycolumnmaxminnormalization,
            N.inversemaxminrangenormalization, N.marcosnormalization,
            N.maxminrangenormalization, N.vectornormnormalization,
            N.complementvectornormnormalization, N.logarithmicnormalization]
            @test normalization(mat, fns) ≈ normalization(float(mat), fns)
        end
    end
end
