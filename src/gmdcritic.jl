module GMDCRITIC

export gmdcritic, GMDCRITICResult

import ..MCDMResult, ..MCDMSetting
import ..Normalizations
import ..Utilities


struct GMDCRITICResult <: MCDMResult
    decisionMatrix::Matrix
    normalizedDecisionMatrix::Matrix
    gmd::Vector
    conflicts::Vector
    scores::Vector
    w::Vector
end


"""
    gmdcritic(decisionMat, fns; normalization)

Apply GMD-CRITIC (Gini's Mean Difference-based CRITIC) method for a given matrix and criteria types.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n alternatives and m criteria 
 - `fns::Array{<:Function, 1}`: m-vector of functions to be applied on the columns.
 - `normalization{<:Function}`: Optional normalization function. The default is `Normalizations.maxminrangenormalization`.

# Description 
gmdcritic() applies the GMD-CRITIC method to calculate objective weights using a decision matrix with  
n alternatives subject to m criteria which are supposed to be either maximized or minimized. 
The method is the same as CRITIC except that the variability of a criterion is measured by Gini's mean difference, which is the mean of 
the absolute differences between all pairs of alternatives, instead of the standard deviation. The weights are 
less sensitive to the outliers.

A constant criterion has no weight and does not affect the others. The weights are equal if none of the criteria varies.

# Output 
- `::GMDCRITICResult`: GMDCRITICResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> decisionMat = [75 69 14.5; 74 67 14; 72 65 13.8; 99 130 25];

julia> fns = [maximum, maximum, minimum];

julia> result = gmdcritic(decisionMat, fns);

julia> round.(result.w, digits = 2)
3-element Vector{Float64}:
 0.25
 0.25
 0.5
```

# References
Krishnan, Anath Rau, Saiful Bahri, Geoffrey Harvey Tanakinjal, and Muhammed Buhary Muhammed Thabith. "GMD-CRITIC: A Robust 
Objective Weighting Method for Enhanced Multi-Criteria Decision-Making." Journal of Quality Measurement and Analysis 22.4 (2026): 27-46. 
https://doi.org/10.17576/jqma.2204.2026.02
"""
function gmdcritic(
    decisionMat::Matrix,
    fns::Array{F,1};
    normalization::G = Normalizations.maxminrangenormalization,
)::GMDCRITICResult where {F<:Function,G<:Function}

    normalizedMat = Utilities.zeroconstantcolumns(normalization(decisionMat, fns))

    n, m = size(normalizedMat)

    gmd = [
        sum(abs(normalizedMat[i, j] - normalizedMat[k, j]) for i = 1:n, k = 1:n) / max(n * (n - 1), 1)
        for j = 1:m
    ]

    varies = [any(!iszero, normalizedMat[:, j]) for j = 1:m]

    # The correlations of the constant criteria are not defined, so they are excluded from the sums
    conflicts = zeros(Float64, m)
    for j = 1:m, k = 1:m
        if j != k && varies[j] && varies[k]
            conflicts[j] += 1 - Utilities.cor(normalizedMat[:, j], normalizedMat[:, k])
        end
    end

    scores = gmd .* conflicts

    w = Utilities.scorestoweights(scores, gmd)

    return GMDCRITICResult(decisionMat, normalizedMat, gmd, conflicts, scores, w)
end


"""
    gmdcritic(setting; normalization)

Apply GMD-CRITIC (Gini's Mean Difference-based CRITIC) method for a given matrix and criteria types.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function. The default is `Normalizations.maxminrangenormalization`.

# Output 
- `::GMDCRITICResult`: GMDCRITICResult object that holds multiple outputs including weights.
"""
function gmdcritic(
    setting::MCDMSetting;
    normalization::G = Normalizations.maxminrangenormalization,
)::GMDCRITICResult where {G<:Function}
    gmdcritic(setting.df, setting.fns, normalization = normalization)
end

end # end of module GMDCRITIC
