module MCRAT

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm
import ..Normalizations
import ..RAPS: raps

export mcrat, MCRATResult, MCRATMethod


struct MCRATMethod <: MCDMMethod
    normalization::G where {G<:Function}
end

MCRATMethod() = MCRATMethod(Normalizations.dividebycolumnmaxminnormalization)

struct MCRATResult <: MCDMResult
    decisionMatrix::Matrix
    normalizedDecisionMatrix::Matrix
    weightedNormalizedDecisionMatrix::Matrix
    weights::Array{Float64,1}
    optimalAlternative::Vector
    optimalMaxComponent::Real
    optimalMinComponent::Real
    maxComponents::Vector
    minComponents::Vector
    scores::Vector
    ranking::Array{Int64,1}
    bestIndex::Int64
end


"""
        mcrat(decisionMat, weights, fns; normalization)

Apply MCRAT (Multiple Criteria Ranking by Alternative Trace) method for a given matrix and weights.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `normalization{<:Function}`: Optional normalization function. It should transform all of the criteria into
   beneficial ones. The default is `Normalizations.dividebycolumnmaxminnormalization`.

# Description 
The optimal alternative consists of the column maximums of the weighted normalized decision matrix. 
The optimal alternative and each alternative are decomposed into their beneficial and non-beneficial parts,
and the Euclidean norms of these parts are placed on the diagonals of 2 × 2 matrices. The score of an 
alternative is the trace of the product of the optimal matrix and the matrix of the alternative.
The alternative with the highest score is the best.

# Output 
- `::MCRATResult`: MCRATResult object that holds multiple outputs including scores, ranking, and best index.

# Examples
```julia-repl
julia> decmat = [1.0 5 1 3; 5 1 4 4; 4 2 4 3; 5 1 1 5; 3 2 1 2];

julia> weights = [0.25, 0.25, 0.25, 0.25];

julia> fns = [maximum, maximum, minimum, minimum];

julia> result = mcrat(decmat, weights, fns);

julia> result.bestIndex
1
```

# References
Urošević, Katarina, et al. "Novel methods in multiple criteria decision-making process 
(MCRAT and RAPS)—application in the mining industry." Mathematics 9.16 (2021): 1980.
"""
function mcrat(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1};
    normalization::G = Normalizations.dividebycolumnmaxminnormalization,
)::MCRATResult where {F<:Function,G<:Function}

    # MCRAT and RAPS share every step up to the components of the alternatives
    r = raps(decisionMat, weights, fns, normalization = normalization)

    scores = r.optimalMaxComponent .* r.maxComponents .+ r.optimalMinComponent .* r.minComponents

    ranking = sortperm(scores, rev = true)

    bestIndex = ranking |> first

    return MCRATResult(
        decisionMat,
        r.normalizedDecisionMatrix,
        r.weightedNormalizedDecisionMatrix,
        r.weights,
        r.optimalAlternative,
        r.optimalMaxComponent,
        r.optimalMinComponent,
        r.maxComponents,
        r.minComponents,
        scores,
        ranking,
        bestIndex,
    )
end


"""
        mcrat(setting; normalization)

Apply MCRAT (Multiple Criteria Ranking by Alternative Trace) method for a given matrix and weights.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::MCRATResult`: MCRATResult object that holds multiple outputs including scores, ranking, and best index.
"""
function mcrat(
    setting::MCDMSetting;
    normalization::G = Normalizations.dividebycolumnmaxminnormalization,
)::MCRATResult where {G<:Function}
    mcrat(setting.df, setting.weights, setting.fns, normalization = normalization)
end


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::MCRATMethod) where {F<:Function} =
    mcrat(df, w, fns, normalization = method.normalization)

end # end of module MCRAT
