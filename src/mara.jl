module MARA

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm, ..lowerisbetter
import ..Normalizations
import ..Utilities

export mara, MARAResult, MARAMethod


struct MARAMethod <: MCDMMethod
    normalization::G where {G<:Function}
end

MARAMethod() = MARAMethod(Normalizations.dividebycolumnmaxminnormalization)

struct MARAResult <: MCDMResult
    decisionMatrix::Matrix
    normalizedDecisionMatrix::Matrix
    weightedNormalizedDecisionMatrix::Matrix
    weights::Array{Float64,1}
    optimalAlternative::Vector
    optimalArea::Real
    areas::Vector
    scores::Vector
    ranking::Array{Int64,1}
    bestIndex::Int64
end


"""
        mara(decisionMat, weights, fns; normalization)

Apply MARA (Magnitude of the Area for the Ranking of Alternatives) method for a given matrix and weights.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `normalization{<:Function}`: Optional normalization function. It should transform all of the criteria into
   beneficial ones. The default is `Normalizations.dividebycolumnmaxminnormalization`.

# Description 
The optimal alternative has the largest weighted normalized value of each criterion. Each alternative is 
represented by a line between its total values of the maximized and the minimized criteria. The score is the
difference between the areas under the lines of the optimal alternative and the alternative on [0, 1]. 
The alternative with the lowest score is the best.

The area under a line is half of the sum of the weighted normalized values, so the ranking is the same as the
ranking of `saw` if the same normalization is used.

# Output 
- `::MARAResult`: MARAResult object that holds multiple outputs including scores, ranking, and best index.

# Examples
```julia-repl
julia> decmat = [500 300 1.85 70; 700 750 1.95 120; 800 200 1.75 80; 900 600 2.0 60];

julia> weights = [0.1885, 0.5763, 0.0152, 0.22];

julia> fns = [minimum, maximum, maximum, minimum];

julia> result = mara(decmat, weights, fns);

julia> round.(result.scores, digits = 4)
4-element Vector{Float64}:
 0.1892
 0.0821
 0.2751
 0.0995

julia> result.bestIndex
2
```

# References
Gligorić, Miloš, et al. "Novel Hybrid MPSI–MARA Decision-Making Model for Support System Selection 
in an Underground Mine." Systems 10.6 (2022): 248. https://doi.org/10.3390/systems10060248
"""
function mara(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1};
    normalization::G = Normalizations.dividebycolumnmaxminnormalization,
)::MARAResult where {F<:Function,G<:Function}

    w = Utilities.unitize(weights)

    normalizedMat = normalization(decisionMat, fns)

    weightednormalizedMat = normalizedMat .* w'

    optimal = vec(maximum(weightednormalizedMat, dims = 1))

    maximized = findall(==(maximum), fns)
    others = setdiff(1:length(fns), maximized)

    # The area under the line from (0, Sk) to (1, Sl), where Sk and Sl are the totals of the 
    # maximized and the minimized criteria
    function area(values)
        sk = sum(values[maximized])
        sl = sum(values[others])
        return (sl - sk) / 2 + sk
    end

    optimalarea = area(optimal)

    areas = map(i -> area(weightednormalizedMat[i, :]), 1:size(decisionMat, 1))

    scores = optimalarea .- areas

    ranking = sortperm(scores)

    bestIndex = ranking |> first

    return MARAResult(
        decisionMat,
        normalizedMat,
        weightednormalizedMat,
        w,
        optimal,
        optimalarea,
        areas,
        scores,
        ranking,
        bestIndex,
    )
end


"""
        mara(setting; normalization)

Apply MARA (Magnitude of the Area for the Ranking of Alternatives) method for a given matrix and weights.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::MARAResult`: MARAResult object that holds multiple outputs including scores, ranking, and best index.
"""
function mara(
    setting::MCDMSetting;
    normalization::G = Normalizations.dividebycolumnmaxminnormalization,
)::MARAResult where {G<:Function}
    mara(setting.df, setting.weights, setting.fns, normalization = normalization)
end


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::MARAMethod) where {F<:Function} =
    mara(df, w, fns, normalization = method.normalization)

lowerisbetter(::MARAMethod) = true

end # end of module MARA
