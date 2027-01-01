module LOGSTA

export logsta, LOGSTAResult

import ..MCDMResult, ..MCDMSetting
import ..Normalizations
import ..Utilities


struct LOGSTAResult <: MCDMResult
    decisionMatrix::Matrix
    w::Vector
end


"""
    logsta(decisionMat, fns; normalization)

Apply LOGSTA (LOGarithmic normalization and STAndard deviation) method for a given matrix and criteria types.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n alternatives and m criteria 
 - `fns::Array{<:Function, 1}`: m-vector of functions, either maximum or minimum for the default normalization.
 - `normalization{<:Function}`: Optional normalization function. The default is 
   `Normalizations.logarithmicnormalization`.

# Description 
logsta() applies the LOGSTA method to calculate objective weights using a decision matrix with  
n alternatives subject to m criteria which are supposed to be either maximized or minimized.
The weight of a criterion is proportional to the ratio of the standard deviation of its normalized values to the 
absolute sum of their logarithms. The normalized values must be positive, so a maximized criterion must not have a value 
that is equal to one for the default normalization. An `ArgumentError` is thrown if the logarithms of the normalized values 
are not defined or their sum is zero. A constant criterion has no weight. The weights are equal if none of the criteria 
varies.

# Output 
- `::LOGSTAResult`: LOGSTAResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> decisionMat = [
           368 262 495 198 618
           988 336 780  31 860
            38 680 716 745 806
           886 137 904 501 577
           914 722 891 480 183
           797 107 335 905 240
            99 654 699 610 887
       ];

julia> fns = fill(maximum, 5);

julia> result = logsta(decisionMat, fns);

julia> round.(result.w, digits = 4)
5-element Vector{Float64}:
 0.3064
 0.1909
 0.0781
 0.2799
 0.1447
```

# References
Stević, Željko, et al. "A new objective method for determining criteria weights in MCDM models - LOGSTA." 
International Journal of Simulation Modelling 24.4 (2025): 589-600. https://doi.org/10.2507/IJSIMM24-4-738
"""
function logsta(
    decisionMat::Matrix,
    fns::Array{F,1};
    normalization::G = Normalizations.logarithmicnormalization,
)::LOGSTAResult where {F<:Function,G<:Function}

    normalizedMat = normalization(decisionMat, fns)

    all(>(0), normalizedMat) || throw(ArgumentError("the normalized values of the criteria must be positive"))

    # The standard deviations of the constant criteria are exactly zero
    deviations = Utilities.zeroconstantcolumns(normalizedMat)

    scores = map(1:size(normalizedMat, 2)) do j
        logs = log.(normalizedMat[:, j])
        total = abs(sum(logs))
        total <= 1e-12 * max(1, sum(abs, logs)) &&
            throw(ArgumentError("the sum of the logarithms of the normalized values of the criterion $j must not be zero"))
        Utilities.std(deviations[:, j]) / total
    end

    w = Utilities.scorestoweights(scores)

    return LOGSTAResult(decisionMat, w)
end


"""
    logsta(setting; normalization)

Apply LOGSTA (LOGarithmic normalization and STAndard deviation) method for a given matrix and criteria types.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::LOGSTAResult`: LOGSTAResult object that holds multiple outputs including weights.
"""
function logsta(
    setting::MCDMSetting;
    normalization::G = Normalizations.logarithmicnormalization,
)::LOGSTAResult where {G<:Function}
    logsta(setting.df, setting.fns, normalization = normalization)
end

end # end of module LOGSTA
