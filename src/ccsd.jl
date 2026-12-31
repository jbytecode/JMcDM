module CCSD

export ccsd, CCSDResult, CCSDMethod

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..Normalizations
import ..Utilities


struct CCSDMethod <: MCDMMethod
    tol::Float64
    maxiter::Int
    normalization::G where {G<:Function}
end

CCSDMethod() = CCSDMethod(1e-10, 1000, Normalizations.maxminrangenormalization)

struct CCSDResult <: MCDMResult
    decisionMatrix::Matrix
    w::Vector
end


"""
    ccsd(decisionMat, fns; tol, maxiter, normalization)

Apply CCSD (Correlation Coefficient and Standard Deviation) method for a given matrix and criteria types.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n alternatives and m criteria 
 - `fns::Array{<:Function, 1}`: m-vector of functions, either maximum or minimum for the default normalization.
 - `tol`: The iterations stop when none of the weights would change more than this value. The default is 1e-10.
 - `maxiter::Int`: Maximum number of iterations. The default is 1000. A warning is given if it is reached.
 - `normalization{<:Function}`: Optional normalization function. The default is 
   `Normalizations.maxminrangenormalization`.

# Description 
ccsd() applies the CCSD method to calculate objective weights using a decision matrix with  
n alternatives subject to m criteria which are supposed to be either maximized or minimized.
The weight of a criterion is proportional to σ * sqrt(1 - R), where σ is the standard deviation of its normalized 
values and R is the correlation between these values and the overall scores of the alternatives calculated without 
the criterion. Since the scores depend on the weights, the nonlinear system is solved by averaged fixed-point iterations 
that start with the equal weights. The iterations may not converge if there are only two or three alternatives, since 
the correlations are not informative in this case. A constant criterion has no weight. The weights are equal if none of the criteria varies.

# Output 
- `::CCSDResult`: CCSDResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> decisionMat = [
            660 1000 1600 18 1200
            800 1000 1600 24 900
            980 1000 2500 24 900
            920 1500 1600 24 900
           1380 1500 1500 24 1150
           1230 1000 1600 24 1150
            680 1500 1600 18 1100
            960 2000 1600 12 1150
       ];

julia> fns = [minimum, maximum, maximum, maximum, maximum];

julia> result = ccsd(decisionMat, fns);

julia> round.(result.w, digits = 4)
5-element Vector{Float64}:
 0.1833
 0.1942
 0.1707
 0.2114
 0.2405
```

# References
Wang, Ying-Ming, and Ying Luo. "Integration of correlations with standard deviations for determining attribute 
weights in multiple attribute decision making." Mathematical and Computer Modelling 51.1-2 (2010): 1-12. 
https://doi.org/10.1016/j.mcm.2009.07.016

Ulutaş, Alptekin, et al. "Development of a novel integrated CCSD-ITARA-MARCOS decision-making approach for 
stackers selection in a logistics system." Mathematics 8.10 (2020): 1672. https://doi.org/10.3390/math8101672
"""
function ccsd(
    decisionMat::Matrix,
    fns::Array{F,1};
    tol = 1e-10,
    maxiter = 1000,
    normalization::G = Normalizations.maxminrangenormalization,
)::CCSDResult where {F<:Function,G<:Function}

    normalizedMat = Utilities.zeroconstantcolumns(normalization(decisionMat, fns))
    m = size(normalizedMat, 2)

    sds = map(j -> Utilities.std(normalizedMat[:, j]), 1:m)

    w = fill(1 / m, m)
    converged = false

    for _ = 1:maxiter
        scores = map(1:m) do j
            column = normalizedMat[:, j]
            others = normalizedMat[:, 1:m .!= j] * w[1:m .!= j]
            distance = 1 - Utilities.corzeroifconstant(column, others)
            # A perfect correlation can be slightly different from one because of the rounding errors
            distance < 1e-12 ? zero(distance) : sds[j] * sqrt(distance)
        end
        updated = Utilities.scorestoweights(scores, sds)
        converged = maximum(abs.(updated .- w)) <= tol
        # The weights can oscillate without averaging
        w = converged ? updated : (w .+ updated) ./ 2
        converged && break
    end

    converged || @warn "CCSD did not converge in $maxiter iterations"

    return CCSDResult(decisionMat, w)
end


"""
    ccsd(setting; tol, maxiter, normalization)

Apply CCSD (Correlation Coefficient and Standard Deviation) method for a given matrix and criteria types.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `tol`: The iterations stop when none of the weights would change more than this value. The default is 1e-10.
 - `maxiter::Int`: Maximum number of iterations. The default is 1000. A warning is given if it is reached.
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::CCSDResult`: CCSDResult object that holds multiple outputs including weights.
"""
function ccsd(
    setting::MCDMSetting;
    tol = 1e-10,
    maxiter = 1000,
    normalization::G = Normalizations.maxminrangenormalization,
)::CCSDResult where {G<:Function}
    ccsd(setting.df, setting.fns, tol = tol, maxiter = maxiter, normalization = normalization)
end

end # end of module CCSD
