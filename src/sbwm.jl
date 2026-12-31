module SBWM

export sbwm, SBWMResult

import ..MCDMResult
import ..Utilities


struct SBWMResult <: MCDMResult
    weightsToBest::Vector{Float64}
    weightsToWorst::Vector{Float64}
    alpha::Float64
    consistency::Float64
    w::Vector{Float64}
end


"""
    sbwm(pref_to_best, pref_to_worst; alpha = 0.5)

Apply SBWM (Simplified Best-Worst Method) for determining the weights of the criteria using the judgments of a decision maker.

# Arguments:
 - `pref_to_best::Vector`: m-vector of the preferences of the best criterion over the criteria, usually between 1 and 9. The value 
   for the best criterion is 1.
 - `pref_to_worst::Vector`: m-vector of the preferences of the criteria over the worst criterion, usually between 1 and 9. The value 
   for the worst criterion is 1.
 - `alpha::Real`: Optional importance of the weights obtained from `pref_to_best`, between 0 and 1. The default is 0.5.


# Description 
sbwm() calculates two weight vectors. The weights are proportional to `1 ./ pref_to_best` in the first one and to `pref_to_worst` 
in the second one. The final weights are `alpha` times the first plus `1 - alpha` times the second vector. The method does not solve
an optimization problem, so JuMP and Ipopt are not required, unlike `bestworst`.

The consistency is the sum of the absolute differences between the two weight vectors. It is zero if the judgments are fully 
consistent and the lower values are better. The criterion with the largest difference is the source of the inconsistency.


# Output 
- `::SBWMResult`: SBWMResult object that holds multiple outputs including weights and consistency.

# Examples
```julia-repl
julia> result = sbwm([1, 4, 5, 9], [9, 3, 2, 1]);

julia> round.(result.w, digits = 3)
4-element Vector{Float64}:
 0.62
 0.18
 0.131
 0.069

julia> round(result.consistency, digits = 3)
0.09
```

# References
Amiri, Maghsoud, et al. "Evaluating Life Cycle of Buildings Using an Integrated Approach Based on Quantitative-Qualitative and 
Simplified Best-Worst Methods (QQM-SBWM)." Sustainability 13.8 (2021): 4487. https://doi.org/10.3390/su13084487
"""
function sbwm(pref_to_best::Vector{<:Real}, pref_to_worst::Vector{<:Real}; alpha::Real = 0.5)::SBWMResult

    length(pref_to_best) == length(pref_to_worst) ||
        throw(ArgumentError("the lengths of the preference vectors are not equal"))
    isempty(pref_to_best) && throw(ArgumentError("the preferences are empty"))
    minimum(pref_to_best) == 1 || throw(ArgumentError("the preference of the best criterion over itself must be 1"))
    minimum(pref_to_worst) == 1 || throw(ArgumentError("the preference of the worst criterion over itself must be 1"))
    0 <= alpha <= 1 || throw(ArgumentError("alpha must be between 0 and 1"))

    weightsToBest = Utilities.scorestoweights(1 ./ pref_to_best)
    weightsToWorst = Utilities.scorestoweights(float(pref_to_worst))

    consistency = sum(abs.(weightsToBest .- weightsToWorst))

    w = alpha .* weightsToBest .+ (1 - alpha) .* weightsToWorst

    return SBWMResult(weightsToBest, weightsToWorst, alpha, consistency, w)
end

end # end of module SBWM
