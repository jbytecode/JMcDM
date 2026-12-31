module WEDBA

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm
import ..Normalizations
import ..Utilities

export wedba, WEDBAResult, WEDBAMethod


struct WEDBAMethod <: MCDMMethod
    normalization::G where {G<:Function}
end

WEDBAMethod() = WEDBAMethod(Normalizations.dividebycolumnmaxminnormalization)

struct WEDBAResult <: MCDMResult
    decisionMatrix::Matrix
    normalizedDecisionMatrix::Matrix
    standardizedDecisionMatrix::Matrix
    weights::Array{Float64,1}
    idealPoint::Vector
    antiIdealPoint::Vector
    idealDistances::Vector
    antiIdealDistances::Vector
    scores::Vector
    ranking::Array{Int64,1}
    bestIndex::Int64
end


"""
        wedba(decisionMat, weights, fns; normalization)

Apply WEDBA (Weighted Euclidean Distance Based Approach) method for a given matrix and weights.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions, either maximum or minimum for the default normalization.
 - `normalization{<:Function}`: Optional normalization function. It should convert all of the criteria into 
   beneficial ones, as the ideal point consists of the maximum values. The default is 
   `Normalizations.dividebycolumnmaxminnormalization`.

# Description 
The normalized values are standardized by subtracting the column means and dividing by the column 
(population) standard deviations. The score of an alternative is its relative closeness to the ideal point
using the weighted Euclidean distances to the ideal and anti-ideal points. The alternative with the highest 
score is the best.

# Output 
- `::WEDBAResult`: WEDBAResult object that holds multiple outputs including scores, ranking, and best index.

# Examples
```julia-repl
julia> decmat = [1.0 5 1 3; 5 1 4 4; 4 2 4 3; 5 1 1 5; 3 2 1 2];

julia> weights = [0.25, 0.25, 0.25, 0.25];

julia> fns = [maximum, maximum, minimum, minimum];

julia> result = wedba(decmat, weights, fns);

julia> result.bestIndex
5
```

# References
Rao, R. Venkata, and Dinesh Singh. "Weighted Euclidean distance based approach as a multiple 
attribute decision making method for plant or facility layout design selection." International 
Journal of Industrial Engineering Computations 3.3 (2012): 365-382.
"""
function wedba(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1};
    normalization::G = Normalizations.dividebycolumnmaxminnormalization,
)::WEDBAResult where {F<:Function,G<:Function}

    w = Utilities.unitize(weights)

    data = eltype(decisionMat) <: Integer ? float(decisionMat) : decisionMat

    normalizedMat = normalization(data, fns)

    standardizedMat = similar(normalizedMat, float(eltype(normalizedMat)))

    for (j, column) in enumerate(eachcol(normalizedMat))
        # A constant column does not discriminate between the alternatives
        if all(==(first(column)), column)
            standardizedMat[:, j] .= 0
        else
            mu = sum(column) / length(column)
            sigma = sqrt(sum(abs2, column .- mu) / length(column))
            standardizedMat[:, j] .= (column .- mu) ./ sigma
        end
    end

    idealPoint = vec(maximum(standardizedMat, dims = 1))

    antiIdealPoint = vec(minimum(standardizedMat, dims = 1))

    distance(row, point) = sqrt(sum(abs2, w .* (row .- point)))

    idealDistances = [distance(row, idealPoint) for row in eachrow(standardizedMat)]

    antiIdealDistances = [distance(row, antiIdealPoint) for row in eachrow(standardizedMat)]

    # Both distances are zero only if all of the alternatives are the same
    scores = map(idealDistances, antiIdealDistances) do ideal, anti
        total = ideal + anti
        iszero(total) ? one(total) / 2 : anti / total
    end

    ranking = sortperm(scores, rev = true)

    bestIndex = ranking |> first

    return WEDBAResult(
        decisionMat,
        normalizedMat,
        standardizedMat,
        w,
        idealPoint,
        antiIdealPoint,
        idealDistances,
        antiIdealDistances,
        scores,
        ranking,
        bestIndex,
    )
end


"""
        wedba(setting; normalization)

Apply WEDBA (Weighted Euclidean Distance Based Approach) method for a given matrix and weights.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::WEDBAResult`: WEDBAResult object that holds multiple outputs including scores, ranking, and best index.
"""
function wedba(
    setting::MCDMSetting;
    normalization::G = Normalizations.dividebycolumnmaxminnormalization,
)::WEDBAResult where {G<:Function}
    wedba(setting.df, setting.weights, setting.fns, normalization = normalization)
end


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::WEDBAMethod) where {F<:Function} =
    wedba(df, w, fns, normalization = method.normalization)

end # end of module WEDBA
