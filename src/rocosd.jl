module ROCOSD

export rocosd, ROCOSDResult

import ..MCDMResult, ..MCDMSetting
import ..Normalizations
import ..Utilities

using ..JuMP, ..HiGHS


struct ROCOSDResult <: MCDMResult
    decisionMatrix::Matrix
    w::Vector
    mdsdr::Float64
    mdccr::Float64
    mmsv::Float64
    isoptimal::Bool
end


"""
    rocosd(decisionMat, fns; normalization, constraints, timelimit)

Apply ROCOSD (RObustness, COrrelation and Standard Deviation) method for a given matrix and criteria types.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n alternatives and m criteria 
 - `fns::Array{<:Function, 1}`: m-vector of functions to be applied on the columns.
 - `normalization{<:Function}`: Optional normalization function. The default is `Normalizations.maxminrangenormalization`.
 - `constraints::Vector{Pair{Int,Int}}`: Optional subjective constraints. `[2 => 1, 1 => 3]` means that the weight of the criterion 2 is not 
   greater than the weight of the criterion 1, which is not greater than the weight of the criterion 3.
 - `timelimit::Real`: Optional time limit in seconds. The default is `Inf`.

# Description 
rocosd() applies the ROCOSD method to calculate objective weights using a decision matrix with  
n alternatives subject to m criteria. The weights are the solution of a mixed-integer linear programming model that minimizes

`mdsdr + mdccr - mmsv`

where `mdsdr` is the maximum divergence of the weights from the ratios of the standard deviations, `mdccr` is the maximum divergence of 
the weights from the ratios of the conflicts of the criteria, which are calculated using the correlations, and `mmsv` is the smallest change 
in a weight that changes the ranking of the weighted sum model.

A change that is larger than 1 is not meaningful for a weight, so `mmsv` is limited by 1. This limit is reached if the ranking 
does not depend on the weights. The optimal weights can be not unique for some decision matrices.

A constant criterion has no weight and does not affect the others. The weights are equal if none of the criteria varies.

The computation time increases rapidly with the numbers of alternatives and criteria. If the time limit is reached, the best 
solution found is returned with a warning and `isoptimal` is false.

# Output 
- `::ROCOSDResult`: ROCOSDResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> using JMcDM, JuMP, HiGHS

julia> decisionMat = [30 30 38 29; 19 54 86 29; 19 15 85 28.9; 68 70 60 29];

julia> fns = [maximum, maximum, maximum, maximum];

julia> result = rocosd(decisionMat, fns, normalization = Normalizations.dividebycolumnsumnormalization);

julia> round.(result.w, digits = 2)
4-element Vector{Float64}:
 0.43
 0.36
 0.19
 0.03
```

# References
Pala, Osman. "A new objective weighting method based on robustness of ranking with standard deviation and correlation: 
The ROCOSD method." Information Sciences 636 (2023): 118930. https://doi.org/10.1016/j.ins.2023.04.009

!!! warning "Dependencies"
    This method is enabled when the JuMP and HiGHS packages are installed and loaded.
    Please first load the JuMP and HiGHS packages before using this method.
    The method is not available in the JMcDM module until the JuMP and HiGHS packages are loaded.
"""
function rocosd(
    decisionMat::Matrix,
    fns::Array{F,1};
    normalization::G = Normalizations.maxminrangenormalization,
    constraints::Vector{Pair{Int,Int}} = Pair{Int,Int}[],
    timelimit::Real = Inf,
)::ROCOSDResult where {F<:Function,G<:Function}

    normalizedMat = Utilities.zeroconstantcolumns(normalization(decisionMat, fns))
    m = size(normalizedMat, 2)

    all(c -> 1 <= c.first <= m && 1 <= c.second <= m, constraints) ||
        throw(ArgumentError("the indices of the constraints must be between 1 and $m"))

    varying = filter(j -> any(!iszero, normalizedMat[:, j]), 1:m)

    # The weights are equal, so the constraints are satisfied
    isempty(varying) && return ROCOSDResult(decisionMat, fill(1 / m, m), 0.0, 0.0, 1.0, true)

    Z = normalizedMat[:, varying]
    n, p = size(Z)

    sds = [Utilities.std(Z[:, j]) for j = 1:p]
    conflicts = [sum(k == j ? 0.0 : 1 - Utilities.cor(Z[:, j], Z[:, k]) for k = 1:p) for j = 1:p]
    sdratios = Utilities.scorestoweights(sds)
    # The correlations of the criteria that are the same can be different from 1 because of the rounding errors
    conflictratios = Utilities.scorestoweights(maximum(conflicts) < 1e-10 ? zeros(p) : conflicts)

    model = Model(HiGHS.Optimizer)
    set_silent(model)
    set_optimizer_attribute(model, "mip_rel_gap", 1e-6)
    isfinite(timelimit) && set_time_limit_sec(model, Float64(timelimit))

    @variable(model, 0 <= w[1:p] <= 1)
    @variable(model, mdsdr >= 0)
    @variable(model, mdccr >= 0)
    @variable(model, 0 <= mmsv <= 1)

    @objective(model, Min, mdsdr + mdccr - mmsv)

    @constraint(model, sum(w) == 1)

    for j = 1:p
        @constraint(model, w[j] - sdratios[j] <= mdsdr)
        @constraint(model, sdratios[j] - w[j] <= mdsdr)
        @constraint(model, w[j] - conflictratios[j] <= mdccr)
        @constraint(model, conflictratios[j] - w[j] <= mdccr)
    end

    position = Dict(varying[k] => k for k = 1:p)
    for (smaller, greater) in constraints
        # The weight of a constant criterion is zero
        haskey(position, smaller) || continue
        @constraint(model, w[position[smaller]] <= (haskey(position, greater) ? w[position[greater]] : 0))
    end

    # The maximum stable value of the criterion j for the alternatives i and k is |s / d[j]|, where s is the difference of the 
    # scores and d[j] is the difference of the normalized values. The constraints are multiplied by |d[j]| to avoid large 
    # numbers in the model.
    for i = 1:n, k = (i+1):n
        d = Z[i, :] .- Z[k, :]
        all(iszero, d) && continue
        d = d ./ maximum(abs.(d))

        # 1 if the score of the alternative i is not less than the score of the alternative k
        isbetter = @variable(model, binary = true)

        for (sign, inactive) in ((1, 1 - isbetter), (-1, isbetter))
            s = @expression(model, sign * sum(d[j] * w[j] for j = 1:p))
            @constraint(model, s >= -inactive)

            for j = 1:p
                e = sign * d[j]
                if e < 0
                    # The ranking changes if the weight increases
                    @constraint(model, s >= -e * mmsv - 2 * inactive)
                elseif e > 0
                    # The ranking changes if the weight decreases, unless the required change is greater than the weight 
                    isstable = @variable(model, binary = true)
                    @constraint(model, s >= e * mmsv - 2 * inactive - 2 * isstable)
                    @constraint(model, s >= e * w[j] - 2 * inactive - 2 * (1 - isstable))
                end
            end
        end
    end

    optimize!(model)

    has_values(model) || error("ROCOSD model could not be solved: $(termination_status(model))")

    isoptimal = termination_status(model) == MOI.OPTIMAL
    isoptimal || @warn "The optimal solution of the ROCOSD model was not found: $(termination_status(model))"

    weights = zeros(Float64, m)
    weights[varying] = Utilities.scorestoweights(max.(value.(w), 0))

    return ROCOSDResult(decisionMat, weights, value(mdsdr), value(mdccr), value(mmsv), isoptimal)
end


"""
    rocosd(setting; normalization, constraints, timelimit)

Apply ROCOSD (RObustness, COrrelation and Standard Deviation) method for a given matrix and criteria types.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - The optional arguments are the same as in `rocosd(decisionMat, fns)`.

# Output 
- `::ROCOSDResult`: ROCOSDResult object that holds multiple outputs including weights.
"""
function rocosd(
    setting::MCDMSetting;
    normalization::G = Normalizations.maxminrangenormalization,
    constraints::Vector{Pair{Int,Int}} = Pair{Int,Int}[],
    timelimit::Real = Inf,
)::ROCOSDResult where {G<:Function}
    rocosd(setting.df, setting.fns, normalization = normalization, constraints = constraints, timelimit = timelimit)
end

end # end of module ROCOSD
