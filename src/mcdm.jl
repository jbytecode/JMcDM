"""
        mcdm(df, w, fns, method)

    Perform selected method for a given decision matrix, weight vector, and function list.

# Arguments:
 - `df::Matrix`: n × m matrix of decision matrix in type of Matrix. 
 - `weights::Array{Float64, 1}`: m-vector of weights for criteria.
 - `fs::Array{Function, 1}`: m-vector of functions that are either maximize or minimize for each single criterion.
 - `method::MCDMMethod`: Preferred MCDMMethod.
 
# Description 
The method is one of the subtypes of MCDMMethod type. See examples.

# Output 
- `::MCDMResult`: An object derived from subtypes of MCDMResult type.

# Examples

```julia-repl

julia> subtypes(MCDMMethod)
50-element Vector{Any}:
 ArasMethod
 CCSDMethod
 CENTROIDOUSMethod
 COBRAMethod
 CocosoMethod
 CodasMethod
 CoprasMethod
 CRISUSMethod
 CriticMethod
 DCRITICMethod
 EdasMethod
 ElectreMethod
 GreyMethod
 ITARAMethod
 LMAWMethod
 LODECIMethod
 LOGSTAMethod
 LOPCOWMethod
 MabacMethod
 MaircaMethod
 MarcosMethod
 MAXCMethod
 MCRATMethod
 MERECMethod
 MooraMethod
 MoosraMethod
 MPSIMethod
 MULTIMOORAMethod
 OCRAMethod
 PIVMethod
 PROBIDMethod
 PrometheeMethod
 PSIMethod
 RAMSMethod
 RAPSMethod
 RATMIMethod
 RAWECMethod
 ROVMethod
 SawMethod
 SCIVMethod
 SPCMethod
 SPROBIDMethod
 SYAIMethod
 TopsisMethod
 VikorMethod
 WaspasMethod
 WEDBAMethod
 WENSLOMethod
 WISPMethod
 WPMMethod


julia> # mcdm() for Topsis:
julia> # mcdm(df, w, fns, TopsisMethod())

julia> # mcdm() for Saw:
julia> # mcdm(df, w, fns, SawMethod())

julia> # mcdm() with optional parameters:
julia> # mcdm(df, w, fns, GreyMethod(0.6))
```

"""
function mcdm(
    df::Matrix,
    w::Array{Float64,1},
    fns::Array{F,1},
    method::T1,
)::MCDMResult where {T1<:MCDMMethod,F<:Function}

    if method isa TopsisMethod
        topsis(df, w, fns)
    elseif method isa FucaMethod
        fuca(df, w, fns)
    elseif method isa ERVDMethod
        ervd(
            df,
            w,
            fns,
            method.referencePoints,
            lambda=method.lambda,
            alpha=method.alpha,
            normalization=method.normalization,
        )
    elseif method isa MoosraMethod
        moosra(df, w, fns)
    elseif method isa ElectreMethod
        electre(df, w, fns)
    elseif method isa ArasMethod
        aras(df, w, fns)
    elseif method isa AROMANMethod
        aroman(df, w, fns, beta=method.beta, lambda=method.lambda)
    elseif method isa CocosoMethod
        cocoso(df, w, fns, lambda=method.lambda)
    elseif method isa CodasMethod
        codas(df, w, fns, tau=method.tau)
    elseif method isa CoprasMethod
        copras(df, w, fns)
    elseif method isa ROVMethod
        rov(df, w, fns)
    elseif method isa EdasMethod
        edas(df, w, fns)
    elseif method isa GreyMethod
        grey(df, w, fns, zeta=method.zeta)
    elseif method isa MabacMethod
        mabac(df, w, fns)
    elseif method isa MaircaMethod
        mairca(df, w, fns)
    elseif method isa MooraMethod
        moora(df, w, fns, method=method.method, normalization=method.normalization)
    elseif method isa PrometheeMethod
        promethee(df, w, fns, method.pref, method.qs, method.ps)
    elseif method isa SawMethod
        saw(df, w, fns)
    elseif method isa VikorMethod
        vikor(df, w, fns, v=method.v)
    elseif method isa WaspasMethod
        waspas(df, w, fns, lambda=method.lambda)
    elseif method isa WPMMethod
        wpm(df, w, fns)
    elseif method isa MarcosMethod
        marcos(df, w, fns)
    elseif method isa PSIMethod
        # psi method does not use weights
        psi(df, fns)
    elseif method isa MERECMethod
        merec(df, fns)
    elseif method isa LOPCOWMethod
        lopcow(df, fns)
    elseif method isa MPSIMethod
        mpsi(df, fns, normalization=method.normalization)
    elseif method isa LODECIMethod
        lodeci(df, fns, normalization=method.normalization)
    elseif method isa CCSDMethod
        ccsd(df, fns, tol=method.tol, maxiter=method.maxiter, normalization=method.normalization)
    elseif method isa DCRITICMethod
        dcritic(df, fns, normalization=method.normalization)
    elseif method isa ITARAMethod
        itara(df, fns, thresholds=method.thresholds, p=method.p)
    elseif method isa WENSLOMethod
        wenslo(df, fns, normalization=method.normalization)
    elseif method isa SPCMethod
        spc(df, fns, normalization=method.normalization)
    elseif method isa MAXCMethod
        maxc(df, fns, normalization=method.normalization)
    elseif method isa LOGSTAMethod
        logsta(df, fns, normalization=method.normalization)
    elseif method isa CRISUSMethod
        crisus(df, fns, normalization=method.normalization)
    elseif method isa CENTROIDOUSMethod
        centroidous(df, fns, normalization=method.normalization)
    elseif method isa SCIVMethod
        sciv(df, fns, normalization=method.normalization)
    elseif method isa MULTIMOORAMethod
        multimoora(df, w, fns, normalization=method.normalization)
    elseif method isa OCRAMethod
        ocra(df, w, fns)
    elseif method isa LMAWMethod
        lmaw(df, w, fns)
    elseif method isa PIVMethod
        piv(df, w, fns)
    elseif method isa WISPMethod
        wisp(df, w, fns, normalization=method.normalization)
    elseif method isa RAPSMethod
        raps(df, w, fns, normalization=method.normalization)
    elseif method isa MCRATMethod
        mcrat(df, w, fns, normalization=method.normalization)
    elseif method isa COBRAMethod
        cobra(df, w, fns, normalization=method.normalization)
    elseif method isa RAWECMethod
        rawec(df, w, fns, normalization=method.normalization, inversenormalization=method.inversenormalization)
    elseif method isa RAMSMethod
        rams(df, w, fns, normalization=method.normalization)
    elseif method isa RATMIMethod
        ratmi(df, w, fns, v=method.v, normalization=method.normalization)
    elseif method isa SYAIMethod
        syai(df, w, fns, beta=method.beta, normalization=method.normalization)
    elseif method isa PROBIDMethod
        probid(df, w, fns, normalization=method.normalization)
    elseif method isa SPROBIDMethod
        sprobid(df, w, fns, normalization=method.normalization)
    elseif method isa WEDBAMethod
        wedba(df, w, fns, normalization=method.normalization)
    elseif method isa SpotisMethod
        spotis(df, w, fns, lowerbounds=method.lowerbounds, upperbounds=method.upperbounds)
    elseif method isa RimMethod
        rim(df, w, method.ranges, method.referenceIdeals)
    else
        error("Method is not defined")
    end
end



"""
    mcdm(setting, method = TopsisMethod())

    Perform selected method for a given decision matrix, weight vector, and function list.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object that holds the decision matrix, weight vector, and functions.
 - `method::MCDMMethod`: Preferred MCDMMethod. The default is TopsisMethod().
 
# Description 
The method is one of the subtypes of MCDMMethod type. See examples.

# Output 
- `::MCDMResult`: An object derived from subtypes of MCDMResult type.

# Examples

```julia-repl
julia> # mcdm() for Topsis:
julia> # mcdm(setting, TopsisMethod())

julia> # mcdm() for Saw:
julia> # mcdm(setting, SawMethod())

julia> # mcdm() with optional parameters:
julia> # mcdm(setting, GreyMethod(0.6))
```

"""
function mcdm(setting::MCDMSetting, method::T1=TopsisMethod())::MCDMResult where {T1<:MCDMMethod}

    mcdm(setting.df, setting.weights, setting.fns, method)
end
