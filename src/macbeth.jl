module MACBETH

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm
import ..Utilities

export macbeth, MACBETHResult, MACBETHMethod


struct MACBETHMethod <: MCDMMethod
    good::Union{Nothing,Vector{Float64}}
    neutral::Union{Nothing,Vector{Float64}}
end

MACBETHMethod(; good = nothing, neutral = nothing) = MACBETHMethod(good, neutral)

struct MACBETHResult <: MCDMResult
    decisionMatrix::Matrix
    weights::Array{Float64,1}
    good::Vector
    neutral::Vector
    scaledDecisionMatrix::Matrix
    scores::Vector
    ranking::Array{Int64,1}
    bestIndex::Int64
end


"""
        macbeth(decisionMat, weights, fns; good, neutral)

Apply MACBETH (Measuring Attractiveness by a Categorical Based Evaluation TecHnique) method for a given matrix 
and weights.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `good::Vector`: Optional m-vector of the upper reference levels. The default is the best value of each criterion.
 - `neutral::Vector`: Optional m-vector of the lower reference levels. The default is the worst value of each criterion.

# Description 
The values of each criterion are transformed linearly into the MACBETH scale, in which the scores of the neutral and 
the good levels are 0 and 100. The values that are worse than the neutral level have negative scores and the values 
that are better than the good level have scores above 100. The score of an alternative is the weighted sum of these 
scores. The alternative with the highest score is the best.

If the reference levels are not given, the scores are 100 times the scores of `saw` with the normalization 
`Normalizations.maxminrangenormalization`, so the rankings are the same.

This function is for quantitative data. In the original method, the scales and the weights can also be derived from 
the categorical judgments of the decision maker on the differences of attractiveness. That part is not implemented.

# Output 
- `::MACBETHResult`: MACBETHResult object that holds multiple outputs including scores, ranking, and best index.

# Examples
```julia-repl
julia> decmat = [102 3000 200 94 1; 84 1800 140 82 4; 123 2200 230 56 3; 224 2500 180 98 2];

julia> weights = [0.1159, 0.2065, 0.2429, 0.3395, 0.0952];

julia> fns = [minimum, maximum, maximum, maximum, maximum];

julia> result = macbeth(decmat, weights, fns, good = [84, 3000, 230, 98, 6], neutral = [246.4, 1620, 126, 50.4, 0]);

julia> result.ranking
4-element Vector{Int64}:
 1
 4
 3
 2
```

# References
Bana e Costa, Carlos A., and Jean-Claude Vansnick. "MACBETH — An interactive path towards the construction of 
cardinal value functions." International Transactions in Operational Research 1.4 (1994): 489-500. 
https://doi.org/10.1016/0969-6016(94)90010-8

Karande, Prasad, and Shankar Chakraborty. "A Facility Layout Selection Model using MACBETH Method." Proceedings of 
the 2014 International Conference on Industrial Engineering and Operations Management, Bali, Indonesia (2014).
"""
function macbeth(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1};
    good::Union{Nothing,AbstractVector{<:Real}} = nothing,
    neutral::Union{Nothing,AbstractVector{<:Real}} = nothing,
)::MACBETHResult where {F<:Function}

    all(f -> f == maximum || f == minimum, fns) ||
        throw(ArgumentError("The elements of fns must be either maximum or minimum"))

    data = Utilities.floatifinteger(decisionMat)

    m = size(data, 2)

    w = Utilities.unitize(weights)

    ismax = fns .== maximum

    colmax = vec(maximum(data, dims = 1))
    colmin = vec(minimum(data, dims = 1))

    upper = isnothing(good) ? ifelse.(ismax, colmax, colmin) : good
    lower = isnothing(neutral) ? ifelse.(ismax, colmin, colmax) : neutral

    length(upper) == length(lower) == m ||
        throw(ArgumentError("good and neutral must have an element for each criterion"))

    # The default levels are equal if the criterion is constant
    isdefault = isnothing(good) && isnothing(neutral)

    isdefault || all(j -> ismax[j] ? upper[j] > lower[j] : upper[j] < lower[j], 1:m) ||
        throw(ArgumentError("The good levels must be better than the neutral levels"))

    scaled = zero(data)
    for j = 1:m
        # A constant criterion has no effect on the ranking
        upper[j] == lower[j] && continue
        scaled[:, j] = 100 .* (data[:, j] .- lower[j]) ./ (upper[j] - lower[j])
    end

    scores = scaled * w

    ranking = sortperm(scores, rev = true)

    bestIndex = ranking |> first

    return MACBETHResult(decisionMat, w, upper, lower, scaled, scores, ranking, bestIndex)
end


"""
        macbeth(setting; good, neutral)

Apply MACBETH (Measuring Attractiveness by a Categorical Based Evaluation TecHnique) method for a given matrix 
and weights.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `good::Vector`: Optional m-vector of the upper reference levels.
 - `neutral::Vector`: Optional m-vector of the lower reference levels.

# Output 
- `::MACBETHResult`: MACBETHResult object that holds multiple outputs including scores, ranking, and best index.
"""
function macbeth(
    setting::MCDMSetting;
    good::Union{Nothing,AbstractVector{<:Real}} = nothing,
    neutral::Union{Nothing,AbstractVector{<:Real}} = nothing,
)::MACBETHResult
    macbeth(setting.df, setting.weights, setting.fns, good = good, neutral = neutral)
end


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::MACBETHMethod) where {F<:Function} =
    macbeth(df, w, fns, good = method.good, neutral = method.neutral)

end # end of module MACBETH
