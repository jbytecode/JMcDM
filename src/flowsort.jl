module FLOWSORT

export flowsort, FlowSortResult

import ..MCDMResult, ..MCDMSetting
import ..PROMETHEE
import ..Utilities


struct FlowSortResult <: MCDMResult
    decisionMatrix::Matrix
    profiles::Matrix
    weights::Array{Float64,1}
    positiveFlows::Vector{Float64}
    negativeFlows::Vector{Float64}
    scores::Vector{Float64}
    profilePositiveFlows::Matrix{Float64}
    profileNegativeFlows::Matrix{Float64}
    positiveCategories::Vector{Int64}
    negativeCategories::Vector{Int64}
    categories::Vector{Int64}
end


"""
        flowsort(decisionMatrix, profiles, weights, fns, prefs, qs, ps; profiletype = :limiting)

Apply FlowSort method, which assigns the alternatives to ordered categories using the flows of PROMETHEE.

# Arguments:
 - `decisionMatrix::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `profiles::Matrix`: Matrix of the reference profiles with m columns. The profiles are in the rows and ordered from the best to
   the worst. k categories require k + 1 limiting or k central profiles.
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `prefs::Array{Function, 1}`: m-vector of preference functions that are prometLinear, prometVShape, prometUShape, prometQuasi, or prometLevel.
 - `qs::Array`: m-vector of q parameters that is used in corresponding preference function.
 - `ps::Array`: m-vector of p parameters that is used in corresponding preference function.
 - `profiletype::Symbol`: `:limiting` (default) if the profiles are the bounds of the categories, or `:central` if they are the
   typical elements of the categories. 

# Description 
Each alternative is compared only with the reference profiles, so its category does not depend on the other alternatives. 
The first category is the best. 

For the limiting profiles, an alternative is assigned to the category h if its net flow is not greater than the net flow of the 
profile h and greater than the net flow of the profile h + 1. The alternatives that are better than the first or worse than the 
last profile are assigned to the first or the last category. For the central profiles, the bounds of the categories are the means 
of the flows of the consecutive profiles, so an alternative is assigned to the category with the closest flow.

The categories by the net flows are given in `categories`. The categories by the positive and the negative flows are given in 
`positiveCategories` and `negativeCategories`. If they are different, the assignment of the alternative is uncertain.

# Output 
- `::FlowSortResult`: FlowSortResult object that holds multiple outputs including categories and flows. The net flows are given 
  in `scores`. They are calculated separately for each alternative and should not be used to rank the alternatives.

# Examples
```julia-repl
julia> decmat = [16000 12.0 185 3.1; 15750 13.5 163 3.8; 16300 10.6 183 3.7];

julia> profiles = [15000 10.5 190 3.0; 16000 11.5 180 3.4; 17000 12.5 170 3.8; 18000 15.0 160 4.2];

julia> weights = [0.25, 0.25, 0.25, 0.25];

julia> fns = [minimum, minimum, maximum, minimum];

julia> prefs = fill(prometUShape, 4);

julia> result = flowsort(decmat, profiles, weights, fns, prefs, zeros(4), zeros(4));

julia> result.categories
3-element Vector{Int64}:
 1
 3
 2
```

# References
Nemery, Philippe, and Claude Lamboray. "FlowSort: a flow-based sorting method with limiting or central profiles." 
TOP 16.1 (2008): 90-113. https://doi.org/10.1007/s11750-007-0036-x
"""
function flowsort(
    decisionMatrix::Matrix,
    profiles::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1},
    prefs::Array{P,1},
    qs::Array,
    ps::Array;
    profiletype::Symbol = :limiting,
)::FlowSortResult where {F<:Function,P<:Function}

    profiletype in (:limiting, :central) || throw(ArgumentError("profiletype must be :limiting or :central"))

    n, m = size(decisionMatrix)
    k = size(profiles, 1)

    size(profiles, 2) == m || throw(ArgumentError("The profiles must have a value for each criterion"))
    k > 1 || throw(ArgumentError("At least two profiles are required"))

    directions = [f([-1, 1]) for f in fns]
    for h = 1:k-1
        differences = directions .* (profiles[h, :] .- profiles[h+1, :])
        all(>=(0), differences) && any(>(0), differences) ||
            throw(ArgumentError("The profiles must be ordered from the best to the worst in all of the criteria"))
    end

    w = Utilities.unitize(weights)

    positive = zeros(Float64, n)
    negative = zeros(Float64, n)
    profilepositive = zeros(Float64, n, k)
    profilenegative = zeros(Float64, n, k)

    for i = 1:n
        # The last element is the alternative
        mat = vcat(profiles, decisionMatrix[i:i, :])
        pos, neg = PROMETHEE.flows(PROMETHEE.preferencedegrees(mat, w, fns, prefs, qs, ps))
        positive[i], negative[i] = pos[end], neg[end]
        profilepositive[i, :] = pos[1:k]
        profilenegative[i, :] = neg[1:k]
    end

    scores = positive - negative
    profilescores = profilepositive - profilenegative

    # The flows of the bounds between the categories
    bounds(flows) = profiletype == :limiting ? flows[2:end-1] : (flows[1:end-1] .+ flows[2:end]) ./ 2

    # A flow equal to a bound is in the category below the bound for the positive and the net flows, and above it for the
    # negative flows. The tolerance is for the rounding errors.
    tolerance = 1e-10
    category(flow, flows) = 1 + count(bound -> bound >= flow - tolerance, bounds(flows))
    negativecategory(flow, flows) = 1 + count(bound -> bound < flow - tolerance, bounds(flows))

    return FlowSortResult(
        decisionMatrix,
        profiles,
        w,
        positive,
        negative,
        scores,
        profilepositive,
        profilenegative,
        [category(positive[i], profilepositive[i, :]) for i = 1:n],
        [negativecategory(negative[i], profilenegative[i, :]) for i = 1:n],
        [category(scores[i], profilescores[i, :]) for i = 1:n],
    )
end


"""
        flowsort(setting, profiles, prefs, qs, ps; profiletype = :limiting)

Apply FlowSort method, which assigns the alternatives to ordered categories using the flows of PROMETHEE.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `profiles::Matrix`: Matrix of the reference profiles, ordered from the best to the worst.
 - `prefs::Array{Function, 1}`: m-vector of preference functions.
 - `qs::Array`: m-vector of q parameters that is used in corresponding preference function.
 - `ps::Array`: m-vector of p parameters that is used in corresponding preference function.
 - `profiletype::Symbol`: `:limiting` (default) or `:central`.

# Output 
- `::FlowSortResult`: FlowSortResult object that holds multiple outputs including categories and flows.
"""
function flowsort(
    setting::MCDMSetting,
    profiles::Matrix,
    prefs::Array{P,1},
    qs::Array,
    ps::Array;
    profiletype::Symbol = :limiting,
)::FlowSortResult where {P<:Function}
    flowsort(setting.df, profiles, setting.weights, setting.fns, prefs, qs, ps, profiletype = profiletype)
end

end # end of module FLOWSORT
