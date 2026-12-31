module FUCOM

export fucom, FUCOMResult

import ..MCDMResult
import ..Utilities


struct FUCOMResult <: MCDMResult
    priorities::Vector
    w::Vector
end


"""
    fucom(priorities)

Apply FUCOM (Full Consistency Method) method for determining the weights of the criteria using the judgments of a decision maker.

# Arguments:
 - `priorities::Vector`: m-vector of the priorities of the criteria. The priority of the most important criterion is 1 and 
   the priority of a criterion that is x times less important is x, e.g. in the scale of 1-9. The criteria can be in any order.


# Description 
fucom() applies the FUCOM method to calculate subjective weights. The method minimizes the deviation from full consistency 
(DFC) subject to the ratios of the weights of the consecutive criteria and their transitivity. The ratios are derived from 
the priorities, so they are always transitive, DFC is zero, and the weights are proportional to the reciprocals 
of the priorities. An optimization package is not required.

If the comparative priorities of the consecutive criteria are known, e.g. the first criterion is 1.08 times more important than 
the second one, which is 1.25 times more important than the third one, use `fucom(cumprod([1, 1.08, 1.25]))`.


# Output 
- `::FUCOMResult`: FUCOMResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> result = fucom([2.1, 1, 3, 3, 7]);

julia> round.(result.w, digits = 3)
5-element Vector{Float64}:
 0.208
 0.438
 0.146
 0.146
 0.062
```

# References
Pamučar, Dragan, Željko Stević, and Siniša Sremac. "A new model for determining weight coefficients of criteria in MCDM 
models: Full consistency method (FUCOM)." Symmetry 10.9 (2018): 393. https://doi.org/10.3390/sym10090393
"""
function fucom(priorities::Vector{<:Real})::FUCOMResult

    isempty(priorities) && throw(ArgumentError("the priorities are empty"))
    minimum(priorities) == 1 ||
        throw(ArgumentError("the priority of the most important criterion must be 1 and the others must not be smaller"))

    w = Utilities.scorestoweights(1 ./ priorities)

    return FUCOMResult(priorities, w)
end

end # end of module FUCOM
