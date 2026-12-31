module RAMS

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm
import ..Normalizations
import ..RAPS: raps

export rams, RAMSResult, RAMSMethod


struct RAMSMethod <: MCDMMethod
    normalization::G where {G<:Function}
end

RAMSMethod() = RAMSMethod(Normalizations.dividebycolumnmaxminnormalization)

struct RAMSResult <: MCDMResult
    decisionMatrix::Matrix
    normalizedDecisionMatrix::Matrix
    weightedNormalizedDecisionMatrix::Matrix
    weights::Array{Float64,1}
    optimalAlternative::Vector
    optimalMaxComponent::Real
    optimalMinComponent::Real
    maxComponents::Vector
    minComponents::Vector
    optimalMedian::Real
    medians::Vector
    scores::Vector
    ranking::Array{Int64,1}
    bestIndex::Int64
end


"""
        rams(decisionMat, weights, fns; normalization)

Apply RAMS (Ranking Alternatives by Median Similarity) method for a given matrix and weights.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `normalization{<:Function}`: Optional normalization function. It should transform all of the criteria into
   beneficial ones. The default is `Normalizations.dividebycolumnmaxminnormalization`.

# Description 
RAMS is an extension of RAPS. The beneficial and non-beneficial components of the optimal alternative and 
each alternative are the perpendicular sides of right triangles. The score of an alternative is the ratio of
the length of its median, which is drawn to the hypotenuse, to that of the optimal alternative. 
The alternative with the highest score is the best.

# Output 
- `::RAMSResult`: RAMSResult object that holds multiple outputs including scores, ranking, and best index.

# Examples
```julia-repl
julia> decmat = [1.0 5 1 3; 5 1 4 4; 4 2 4 3; 5 1 1 5; 3 2 1 2];

julia> weights = [0.25, 0.25, 0.25, 0.25];

julia> fns = [maximum, maximum, minimum, minimum];

julia> result = rams(decmat, weights, fns);

julia> result.bestIndex
5
```

# References
Abdulaal, Reda M. S., and Omer A. Bafail. "Two new approaches (RAMS-RATMI) in multi-criteria 
decision-making tactics." Journal of Mathematics 2022 (2022): 6725318.
"""
function rams(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1};
    normalization::G = Normalizations.dividebycolumnmaxminnormalization,
)::RAMSResult where {F<:Function,G<:Function}

    # RAMS and RAPS share every step up to the components of the alternatives
    r = raps(decisionMat, weights, fns, normalization = normalization)

    medianlength(a, b) = sqrt(a^2 + b^2) / 2

    optimalMedian = medianlength(r.optimalMaxComponent, r.optimalMinComponent)

    medians = medianlength.(r.maxComponents, r.minComponents)

    scores = medians ./ optimalMedian

    ranking = sortperm(scores, rev = true)

    bestIndex = ranking |> first

    return RAMSResult(
        decisionMat,
        r.normalizedDecisionMatrix,
        r.weightedNormalizedDecisionMatrix,
        r.weights,
        r.optimalAlternative,
        r.optimalMaxComponent,
        r.optimalMinComponent,
        r.maxComponents,
        r.minComponents,
        optimalMedian,
        medians,
        scores,
        ranking,
        bestIndex,
    )
end


"""
        rams(setting; normalization)

Apply RAMS (Ranking Alternatives by Median Similarity) method for a given matrix and weights.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::RAMSResult`: RAMSResult object that holds multiple outputs including scores, ranking, and best index.
"""
function rams(
    setting::MCDMSetting;
    normalization::G = Normalizations.dividebycolumnmaxminnormalization,
)::RAMSResult where {G<:Function}
    rams(setting.df, setting.weights, setting.fns, normalization = normalization)
end


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::RAMSMethod) where {F<:Function} =
    rams(df, w, fns, normalization = method.normalization)

end # end of module RAMS
