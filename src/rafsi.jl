module RAFSI

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm
import ..Utilities

export rafsi, RAFSIResult, RAFSIMethod


struct RAFSIMethod <: MCDMMethod
    ideal::Union{Nothing,Vector{Float64}}
    antiIdeal::Union{Nothing,Vector{Float64}}
    n1::Float64
    nk::Float64
end

RAFSIMethod(; ideal = nothing, antiideal = nothing, n1::Real = 1, nk::Real = 6) =
    RAFSIMethod(ideal, antiideal, n1, nk)

struct RAFSIResult <: MCDMResult
    decisionMatrix::Matrix
    weights::Array{Float64,1}
    ideal::Vector
    antiIdeal::Vector
    standardizedDecisionMatrix::Matrix
    normalizedDecisionMatrix::Matrix
    scores::Vector
    ranking::Array{Int64,1}
    bestIndex::Int64
end


"""
        rafsi(decisionMat, weights, fns; ideal, antiideal, n1, nk)

Apply RAFSI (Ranking of Alternatives through Functional mapping of criterion sub-intervals into a Single 
Interval) method for a given matrix and weights.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `ideal::Vector`: Optional m-vector of the ideal values. The default is twice the maximum for the maximized 
   and half of the minimum for the minimized criteria.
 - `antiideal::Vector`: Optional m-vector of the anti-ideal values. The default is half of the minimum for the
   maximized and twice the maximum for the minimized criteria.
 - `n1::Real`: Optional lower bound of the common interval. The default is 1.
 - `nk::Real`: Optional upper bound of the common interval. The default is 6.

# Description 
The values of each criterion are mapped linearly into the interval [n1, nk]. The anti-ideal values of the maximized 
and the ideal values of the minimized criteria are mapped to n1. The values are then normalized using the 
arithmetic mean of n1 and nk for the maximized, and the harmonic mean for the minimized criteria. The values that 
are better than the ideal are taken as the ideal. The alternative with the highest score is the best.

In the original method the ideal and anti-ideal values are determined by the decision maker, and the method is 
resistant to rank reversal since they do not depend on the alternatives. The default values depend on the 
alternatives, so this property is lost if they are used. The default values require positive data.

# Output 
- `::RAFSIResult`: RAFSIResult object that holds multiple outputs including scores, ranking, and best index.

# Examples
```julia-repl
julia> decmat = [
           180 10.5 15.5 160 3.7
           165  9.2 16.5 131 5.0
           160  8.8 14.0 125 4.5
           170  9.5 16.0 135 3.4
           185 10.0 14.5 143 4.3
           167  8.9 15.1 140 4.1
       ];

julia> weights = [0.35, 0.25, 0.15, 0.15, 0.1];

julia> fns = [maximum, maximum, minimum, minimum, maximum];

julia> result = rafsi(decmat, weights, fns, ideal = [200, 12, 10, 100, 8], antiideal = [120, 6, 20, 200, 2]);

julia> round.(result.scores, digits = 4)
6-element Vector{Float64}:
 0.5081
 0.4522
 0.4381
 0.456
 0.5299
 0.4373

julia> result.bestIndex
5
```

# References
Žižović, Mališa, et al. "Eliminating Rank Reversal Problem Using a New Multi-Attribute Model—The RAFSI 
Method." Mathematics 8.6 (2020): 1015. https://doi.org/10.3390/math8061015
"""
function rafsi(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1};
    ideal::Union{Nothing,AbstractVector{<:Real}} = nothing,
    antiideal::Union{Nothing,AbstractVector{<:Real}} = nothing,
    n1::Real = 1,
    nk::Real = 6,
)::RAFSIResult where {F<:Function}

    all(f -> f == maximum || f == minimum, fns) ||
        throw(ArgumentError("The elements of fns must be either maximum or minimum"))

    0 < n1 < nk || throw(ArgumentError("n1 must be positive and smaller than nk"))

    data = Utilities.floatifinteger(decisionMat)

    if (isnothing(ideal) || isnothing(antiideal)) && any(x -> x <= 0, data)
        throw(ArgumentError("ideal and antiideal are required if the decision matrix has nonpositive values"))
    end

    n, m = size(data)

    w = Utilities.unitize(weights)

    colmax = vec(maximum(data, dims = 1))
    colmin = vec(minimum(data, dims = 1))

    ismax = fns .== maximum

    best = isnothing(ideal) ? ifelse.(ismax, 2 .* colmax, colmin ./ 2) : ideal
    worst = isnothing(antiideal) ? ifelse.(ismax, colmin ./ 2, 2 .* colmax) : antiideal

    length(best) == length(worst) == m ||
        throw(ArgumentError("ideal and antiideal must have an element for each criterion"))

    all(j -> ismax[j] ? best[j] > worst[j] : best[j] < worst[j], 1:m) ||
        throw(ArgumentError("The ideal values must be better than the anti-ideal values"))

    arithmeticmean = (n1 + nk) / 2
    harmonicmean = 2 / (1 / n1 + 1 / nk)

    standardized = similar(data)
    normalized = similar(data)

    for j = 1:m
        lower, upper = minmax(best[j], worst[j])
        for i = 1:n
            x = ismax[j] ? min(data[i, j], best[j]) : max(data[i, j], best[j])
            s = n1 + (nk - n1) * (x - lower) / (upper - lower)
            standardized[i, j] = s
            normalized[i, j] = ismax[j] ? s / (2 * arithmeticmean) : harmonicmean / (2 * s)
        end
    end

    scores = normalized * w

    ranking = sortperm(scores, rev = true)

    bestIndex = ranking |> first

    return RAFSIResult(
        decisionMat,
        w,
        best,
        worst,
        standardized,
        normalized,
        scores,
        ranking,
        bestIndex,
    )
end


"""
        rafsi(setting; ideal, antiideal, n1, nk)

Apply RAFSI (Ranking of Alternatives through Functional mapping of criterion sub-intervals into a Single 
Interval) method for a given matrix and weights.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `ideal::Vector`: Optional m-vector of the ideal values.
 - `antiideal::Vector`: Optional m-vector of the anti-ideal values.
 - `n1::Real`: Optional lower bound of the common interval. The default is 1.
 - `nk::Real`: Optional upper bound of the common interval. The default is 6.

# Output 
- `::RAFSIResult`: RAFSIResult object that holds multiple outputs including scores, ranking, and best index.
"""
function rafsi(
    setting::MCDMSetting;
    ideal::Union{Nothing,AbstractVector{<:Real}} = nothing,
    antiideal::Union{Nothing,AbstractVector{<:Real}} = nothing,
    n1::Real = 1,
    nk::Real = 6,
)::RAFSIResult
    rafsi(setting.df, setting.weights, setting.fns, ideal = ideal, antiideal = antiideal, n1 = n1, nk = nk)
end


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::RAFSIMethod) where {F<:Function} =
    rafsi(df, w, fns, ideal = method.ideal, antiideal = method.antiIdeal, n1 = method.n1, nk = method.nk)

end # end of module RAFSI
