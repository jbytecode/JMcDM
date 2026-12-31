module WISP

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm
import ..Normalizations

using ..Utilities

export wisp, WISPResult, WISPMethod


struct WISPMethod <: MCDMMethod
    normalization::G where {G<:Function}
end

WISPMethod() = WISPMethod(Normalizations.dividebycolumnmaxnormalization)

struct WISPResult <: MCDMResult
    decisionMatrix::Matrix
    normalizedDecisionMatrix::Matrix
    weights::Array{Float64,1}
    wsmax::Vector
    wsmin::Vector
    wpmax::Vector
    wpmin::Vector
    usd::Vector
    upd::Vector
    usr::Vector
    upr::Vector
    scores::Vector
    ranking::Array{Int64,1}
    bestIndex::Int64
end


"""
        wisp(decisionMat, weights, fns; normalization)

Apply WISP (Simple Weighted Sum Product) method for a given matrix and weights.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions to be applied on the columns. 
 - `normalization{<:Function}`: Optional normalization function. The default is dividing each column by its maximum.

# Description 
wisp() applies the WISP method to rank n strategies subject to m criteria which are supposed to be 
either maximized or minimized. Four utility measures (differences and ratios of the weighted sums and 
weighted products (products of weighted normalized ratings) of the beneficial and non-beneficial criteria) are scaled and averaged to 
get the overall utility. The alternative with the highest utility is the best.

# Output 
- `::WISPResult`: WISPResult object that holds multiple outputs including scores, ranking, and best index.

# Examples
```julia-repl
julia> decmat = [1.0 5 1 3; 5 1 4 4; 4 2 4 3; 5 1 1 5; 3 2 1 2];

julia> weights = [0.25, 0.25, 0.25, 0.25];

julia> fns = [maximum, maximum, minimum, minimum];

julia> result = wisp(decmat, weights, fns);

julia> result.scores
5-element Vector{Float64}:
 0.9079...
 0.6902...
 0.7352...
 0.7990...
 1.0

julia> result.bestIndex
5
```

# References
Stanujkic, Dragisa, et al. "An integrated simple weighted sum product method—WISP." 
IEEE Transactions on Engineering Management 70.5 (2023): 1933-1944.

Stanujkic, Dragisa, et al. "Comparative analysis of the simple WISP and some prominent 
MCDM methods: A python approach." Axioms 10.4 (2021): 347.
"""
function wisp(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1};
    normalization::G = Normalizations.dividebycolumnmaxnormalization,
)::WISPResult where {F<:Function,G<:Function}

    w = unitize(weights)
    nalternatives, _ = size(decisionMat)

    normalizedDecisionMat = normalization(decisionMat, fns)

    beneficial = findall(f -> f == maximum, fns)
    nonbeneficial = findall(f -> f == minimum, fns)

    if isempty(beneficial) && isempty(nonbeneficial)
        error("fns must contain at least one maximum or minimum")
    end

    wsmax = [sum(normalizedDecisionMat[i, j] * w[j] for j in beneficial; init = 0.0) for i = 1:nalternatives]
    wsmin = [sum(normalizedDecisionMat[i, j] * w[j] for j in nonbeneficial; init = 0.0) for i = 1:nalternatives]
    wpmax = [prod(normalizedDecisionMat[i, j] * w[j] for j in beneficial; init = 1.0) for i = 1:nalternatives]
    wpmin = [prod(normalizedDecisionMat[i, j] * w[j] for j in nonbeneficial; init = 1.0) for i = 1:nalternatives]

    usd = wsmax .- wsmin
    upd = wpmax .- wpmin

    if isempty(nonbeneficial)
        usr, upr = wsmax, wpmax
    elseif isempty(beneficial)
        usr, upr = 1.0 ./ wsmin, 1.0 ./ wpmin
    else
        usr, upr = wsmax ./ wsmin, wpmax ./ wpmin
    end

    rescale(u) = (1.0 .+ u) ./ (1.0 + maximum(u))

    scores = (rescale(usd) .+ rescale(upd) .+ rescale(usr) .+ rescale(upr)) ./ 4.0

    rankings = scores |> sortperm |> reverse

    bestIndex = rankings |> first

    return WISPResult(
        decisionMat,
        normalizedDecisionMat,
        w,
        wsmax,
        wsmin,
        wpmax,
        wpmin,
        usd,
        upd,
        usr,
        upr,
        scores,
        rankings,
        bestIndex,
    )
end


"""
        wisp(setting)

Apply WISP (Simple Weighted Sum Product) method for a given matrix and weights.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 

# Output 
- `::WISPResult`: WISPResult object that holds multiple outputs including scores, ranking, and best index.
"""
function wisp(setting::MCDMSetting)::WISPResult
    wisp(setting.df, setting.weights, setting.fns)
end


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::WISPMethod) where {F<:Function} =
    wisp(df, w, fns, normalization = method.normalization)

end # end of module WISP
