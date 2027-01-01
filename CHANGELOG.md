### 0.9.2

- Use the absolute values in the normalization of `logsta`, as in the original paper. The values of a criterion can be on both sides of one, which caused an `ArgumentError`. The other results do not change
- Fix the `MethodError` in `opa` for a single expert if the ranks of the criteria have `missing` values. Julia versions before 1.12 were affected

### 0.9.1

- Fix the direction of the minimized criteria in `todim`. They were reversed twice, so higher costs were better. The results change if at least one of the criteria is minimized
- `todim` returns finite scores if a criterion is constant or all of the alternatives are the same. The scores were `NaN`
- Implement MARA (Magnitude of the Area for the Ranking of Alternatives) method
- Implement RAFSI (Ranking of Alternatives through Functional mapping of criterion sub-intervals into a Single Interval) method
- Implement REGIME method with cardinal weights
- Implement ROC (Rank Order Centroid), RRW (Rank Reciprocal Weighting), and RSW (Rank Sum Weighting) methods for determining subjective weights from the ranks of the criteria
- Implement MACBETH (Measuring Attractiveness by a Categorical Based Evaluation TecHnique) method for quantitative data. The scales and the weights are not derived from the categorical judgments
- `promethee` also returns the positive and negative flows, and the partial ranking of PROMETHEE I in `relations`
- `promethee` normalizes the weights as documented. The scores change if the sum of the weights is not 1, the ranking does not
- Implement FlowSort method, which assigns the alternatives to ordered categories using limiting or central profiles
- Implement SBWM (Simplified Best-Worst Method) for determining subjective weights. JuMP and Ipopt are not required
- Implement MAUT (Multi-Attribute Utility Theory) method with linear, exponential, logarithmic, quadratic, step, and user defined utility functions
- Implement SMART (Simple Multi-Attribute Rating Technique) method with the geometric scale of Lootsma, and `smartweights` for determining the weights from the grades of the criteria
- Implement ELECTRE I (`electre1`) with concordance and discordance thresholds and the kernel of the outranking graph, ELECTRE II (`electre2`) with strong and weak outranking relations, and ELECTRE III (`electre3`) with indifference, preference, and veto thresholds. `electre` is not changed
- Implement ELECTRE Tri-B and ELECTRE Tri-nB (`electretrib`), and ELECTRE Tri-C and ELECTRE Tri-nC (`electretric`), which assign the alternatives to ordered categories using limiting and characteristic profiles
- Implement WINGS (Weighted Influence Non-linear Gauge System) method for determining the weights of the criteria from their strengths and influences on each other
- Implement OPA (Ordinal Priority Approach) for determining the weights of the experts, the criteria, and the alternatives from ranks. An LP solver is not required

### 0.9.0

#### Breaking changes

- `mcdm` uses the normalization function of the method, e.g. `mcdm(df, w, fns, TopsisMethod(normalization))`. It was ignored and the default normalization was used for 18 ranking methods, so the results change if a different normalization is given
- `normalization` is a keyword argument in `saw`, as documented and as in the other methods. It was a positional argument
- `mcdm` works only with the methods that rank the alternatives. It throws an `ArgumentError` for the weighting methods `CriticMethod`, `MERECMethod`, `LOPCOWMethod`, `MPSIMethod`, and `LODECIMethod`. Call `critic`, `merec`, `lopcow`, `mpsi`, and `lodeci` directly
- `copeland` uses the options of the methods, which were ignored for most of them, so the results change if different options are given. It works with all of the ranking methods except `ElectreMethod`, and the keys are numbered if a method is used more than once, e.g. `"Moora"` and `"Moora2"`

#### Other changes

- `mcdm` is implemented with multiple dispatch. Each ranking method defines its own `mcdm` method next to its type, so new methods can be added without changing the package
- `mcdm` works with `RAMMethod`, `TODIMMethod`, and `CradisMethod`. `CradisMethod` was exported but not defined
- `summary` is implemented with `mcdm`. `:ram`, `:todim`, `:cradis`, `:codas`, `:moosra`, `:piv`, `:psi`, `:lmaw`, `:ocra`, `:aroman`, and `:fuca` are also available
- Implement CCSD (Correlation Coefficient and Standard Deviation) method for determining weights
- Implement Angular (Angle) method for determining weights
- Implement D-CRITIC (Distance Correlation-based CRITIC) method for determining weights
- Implement GMD-CRITIC (Gini's Mean Difference-based CRITIC) method for determining weights
- Implement IQRBOW (InterQuartile Range-Based Objective Weighting) method for determining weights
- Implement CRITIC-M (Modified CRITIC) method for determining weights. Add `Normalizations.reversedividebycolumnmaxnormalization`
- Implement ROCOSD (RObustness, COrrelation and Standard Deviation) method for determining weights. The method is available if JuMP and HiGHS are loaded
- Separate the documentation of the weighting methods from the MCDM methods. Add the missing documentation of `entropy` and update the package dependencies
- Implement ITARA (Indifference Threshold-based Attribute Ratio Analysis) method for determining weights
- Implement WENSLO (Weights by ENvelope and SLOpe) method for determining weights
- Implement SPC (Symmetry Point of Criterion) method for determining weights
- Implement MAXC (MAXimum of Criterion) method for determining weights. MAXC2 is available with `maxc(decisionMat, fns, normalization = Normalizations.vectornormnormalization)`
- Implement LOGSTA (LOGarithmic normalization and STAndard deviation) method for determining weights
- Implement CRISUS (CRiterion Importance based on SUm of Squares) method for determining weights
- Implement Centroidous method for determining weights
- Implement SCIV-Weight (Spearman Correlation and Importance Vector-based Weighting) method for determining weights
- Implement FUCOM (Full Consistency Method) method for determining subjective weights
- Implement LBWA (Level Based Weight Assessment) method for determining subjective weights
- Implement SWARA (Step-wise Weight Assessment Ratio Analysis) method for determining subjective weights
- Implement PIPRECIA-S (Simplified PIvot Pairwise RElative Criteria Importance Assessment) method for determining subjective weights
- Implement SIWEC (SImple WEight Calculation) method for determining subjective weights
- Implement RANCOM (RANking COMparison) method for determining subjective weights
- Implement ORESTE (Organisation, Rangement Et Synthèse De Données Relationnelles) method for ranking the alternatives
- Implement EATWIOS (Efficiency Analysis Technique With Input and Output Satisficing) method, which includes EATWOS, for ranking the alternatives
- Add `Normalizations.complementvectornormnormalization` and `Normalizations.logarithmicnormalization`
- Fix the NaN weights of `critic`, `sd`, and `lopcow` for the constant criteria. A constant criterion has no weight and does not affect the others. The weights are equal in these methods, `gini`, and `merec` if none of the criteria varies
- Fix the NaN weights of `entropy` for the criteria with zero values, which also affected `idocriw`

### 0.8.8

- Fix PROMETHEE, which returned the net flows with the opposite sign and selected the worst alternative as the best
- Fix `prometUShape`, which also returned 1 for negative differences, so the criterion had no effect on the net flows
- Fix `PrometheeMethod`, which caused a stack overflow when `qs` and `ps` were `Float64` vectors
- Compute the column sums once in `dividebycolumnsumnormalization`
- `copeland` and `summary` accept the 12 ranking methods implemented in 0.8.7, and `summary` warns when a method is not implemented
- `dividebycolumnmaxminnormalization` and `inversedividebycolumnmaxminnormalization` throw an `ArgumentError` when they would divide by zero, instead of returning NaN values
- Fix the `InexactError` thrown by many ranking methods, weighting methods, and normalizations for integer decision matrices
- `MooraMethod()` uses the reference method by default, like `moora()`. The ratio method is available with `MooraMethod(:ratio, Normalizations.vectornormnormalization)`
- Fix ROV, which sorted the reversed scores and returned wrong `ranks` and `bestIndex` values
- Add `piv(setting::MCDMSetting)`

### 0.8.7

- Implement MULTIMOORA method
- Fix MOORA reference method, which used the worst value of cost criteria as the reference point
- Fix MOORA ratio and reference methods failing on integer decision matrices
- Fix `mcdm` and `copeland` ignoring the fields of `MooraMethod`; `MooraMethod()` now runs the ratio method as declared
- Implement LODECI (LOgarithmic DEcomposition of Criteria Importance) method for determining weights
- Implement MPSI (Modified Preference Selection Index) method for determining weights
- Implement sPROBID (simplified PROBID) method
- Implement WEDBA (Weighted Euclidean Distance Based Approach) method
- Implement PROBID (Preference Ranking On the Basis of Ideal-average Distance) method
- Implement SYAI (Simplified Yielded Aggregation Index) method
- Add `Normalizations.targetrangenormalization`
- Implement RAMS (Ranking Alternatives by Median Similarity) and RATMI (Ranking the Alternatives based on the Trace to Median Index) methods
- Implement RAWEC (Ranking Alternatives with Weights of Criterion) method
- Implement COBRA (COmprehensive Distance Based RAnking) method
- Implement MCRAT (Multiple Criteria Ranking by Alternative Trace) method
- Implement RAPS (Ranking Alternatives by Perimeter Similarity) method
- Implement WISP (Simple Weighted Sum Product) method
- Add `Normalizations.dividebycolumnmaxnormalization`
- Fix Electre Inf and NaN errors
- Fix `copeland(decisionMat, weights, fns, methods)`: the ranks of the methods are passed with rank 1 for the best alternative, so the alternative that the methods rank first gets the highest Copeland score (MAIRCA, MOORA, PIV and VIKOR, where a lower score is better, now give ranks instead of orderings)


### 0.8.6 

- Bug fixes

### 0.8.5

- Implement FUCA (Faire Un Choix Adéquat) 
- Implement AROMAN (Alternative Ranking Order Method Accounting for Two-Step Normalization)
- Implement GINI Coefficient Method for automatic weighting

### 0.8.4 

- Simplify code and documentation of CRADIS method.
- Implement SPOTIS method
- Implement RIM method (reference ideal method in multicriteria decision making)
- Implement ERVD method (Election based on Relative Value Distances)

### 0.8.3

- Remove redundant code in `sd`.
- Remove redundant code in `saw`.
- Add Julia v1.12 to GitHub workflows.
- Add Borda count method.
- Add CRADIS method.
- Export weighted normalized matrix from SAW.


### 0.8.2 

- Fix P(i) values in Fuzzy Cocoso 


### 0.8.1

- Fix indices in Fuzzy Cocoso
 

### 0.8.0 

- Fix typos in documentation.
- Update output of Todim.
- Move Marcos's original normalization to a separate function. Now Marcos can take any arbitrary normalization method as an optional argument.
- Remove some unnecessary codes from LMAW, LOPCOW, MABAC, MAIRCA, and PSI. 
- Add Fuzzy TOPSIS method.
- Add Fuzzy VIKOR method.
- Add Fuzzy EDAS method.
- Add Fuzzy COCOSO method.
- Add Fuzzy SAW method.

### 0.7.24

- Remove some unnecessary lines in Aras. This will not reflect the results.
- Remove some unnecessary lines in Copras and Edas.
- Remove some unnecessary lines in Codas, Marcos, Merec, and Moosra.

### 0.7.23 

- RAM (Root Assessment Method) implemented.


### 0.7.22 

- Marcos and Codas have more verbose output object with more fields.

### 0.7.21

- Update documentation
- Initial implementation of the Best-Worst method.
- Fixed Best-Worst method's optimization stage inconsistency in Windows.

### 0.7.20 

- Implement IDOCRIW for automatic weight selection

### 0.7.19

- Fix clos().

### 0.7.18 

- Implement CILOS (The Criterion Impact Loss Method) for determining weights objectively.
- Separate MCDM tests into folders


### 0.7.17

- The type changed as `comparisonMatrixList::Vector{Matrix{Float64}}` instead of `comparisonMatrixList::Vector` in ahp (#62).


### 0.7.16

- Remove legacy normalization in Waspas
- Add documentation for Grey Numbers
- Add citations to operations on Grey Numbers
- Binary comparison operators are redefined as in the citation given
- Add tests for center() and radius() of grey numbers


### 0.7.15

- Export more inner state variables of critic method. 


### 0.7.14 

- Implement nullnormalization for disabling normalization

### 0.7.13

- Fix docstring of todim method (delete the special characters).

### 0.7.12 

- Implementation of TODIM method as a new MCDM tool.


### 0.7.11

- ARAS, EDAS, and WASPAS results are now holding more inner-calculation results.

### 0.7.10 

- Add LMAW (Logarithm Methodology of Additive Weights) as a new MCDM tool.
- add OCRA (Operational Competitiveness RAting)  a new MCDM tool.

### 0.7.9

- Add LOPCOW (LOgarithmic Percentage Change-driven Objective Weighting) method for automatic calculation of weights.


### 0.7.8

- Add normalization option to WPM method
- XYZMethod() now defines the default normalization for the possible copeland calls.
- Test code coverage increased.
- Added isfinite(), isnan(), one() for GreyNumber.
- Added simplify() for GreyNumber.

### 0.7.7

- Update documentation to method which takes optional normalization argument.
- Add optional normalization to SECA method.
- Add optional normalization to Moora ref and ratio methods.

### 0.7.6

- Remove Base.show methods of McDMResults. The structure is already readable enough.
- Custom normalization feed for other methods 


### 0.7.5
- Users can now manually feed a normalization method for any MCDM tool.
- Normalization parts of the methods separated as a new module. 


### 0.7.4 
- Topsis returns ideal vectors in TopsisResult structure


### 0.7.3

- Implement SECA method.
- Remove DataFrames dependency from tests and DataEnvelop
- DataEnvelop now works with dictionaries


### 0.7.2

- Remove redundant nds() method that takes a DataFrame argument.


### 0.7.1
- Remove redundant functions from Utility.jl after the dependency of DataFrames.jl was removed.
- Update README
- Update Jupyter notebook for example usage
- Reformat source code using JuliaFormatter


### 0.7.0 
- Remove dependency of DataFrames.jl. All of the functions now takes the decision matrix in type of Matrix.
  

### 0.6.0 
- Dependencies for JuMP and GLPK removed. Requires.jl automatically activates Game and DataEnvelop modules when these two packages are loaded manually by the user. 

### 0.5.7 
- Documentation for copeland
  

### 0.5.7
- Copeland with vector of methods implemented. With this implementation 

```julia
  met = [
    PIVMethod(),
    PSIMethod(),
    ROVMethod(),
    SawMethod(),
    VikorMethod(),
    WaspasMethod(),
    WPMMethod(),
]
result = copeland(df, w, fns, met)
```

type call is possible
  

### 0.5.6 
- Remove dependency of `makeminmax()`. Now functions take Vector{F} where {F <: Function}

### 0.5.5
- Report more result in JMcDMResults
- Add new methods to mcdm()
- Update documentation system and integrate with CI

### 0.5.4 
- More verbose Topsis output with distances to positive and negative ideal solutions.
  
### 0.5.3 
- Add tests for GreyNumber type
- methods now accept Matrix (in addition to DataFrame)
- PIV (Proximity Indexed Value) method implemented

### 0.5.2 
- Implement MEREC

### 0.5.1
- Grey Number support for more methods 


### 0.5.0
- game() now returns solution vector for both players
- mcdm() function receives TopsisMethod() as default argument
- yml file updates for testing
- Julia version is updated from ^1.4 to ^1.5
- minor fixes and new tests on mcdm methods
- Grey Numbers and their operations
- Grey Number support for Topsis, Vikor, Aras, Cocoso, Codas, Copras, Edas, Mabac 
- Grey Number support for Mairca, Marcos, Moosra, Waspas, Wpm, Saw, Rov, Psi
- Grey Number support for Moora, Electre
  
### 0.4.1
- Update documents for CRITIC method 
- Update mcdm()

### 0.4.0 
- Modular system

### 0.3.11 
- game() accepts matrix
- Implement MOOSRA method

### 0.3.10
- Fix game solver

### 0.3.9
- Implement PSI (Preference Selection Index) method

### 0.3.8
- Small bug fixes 
- Remove the critic method from summary()
- print and summary for ROV method


### 0.3.7 
- Add compat entry for new JuMP version 1.0.0
- Update README
  
### 0.3.6
- Fix Vikor 


### 0.3.5
- Update dependencies GLPK and JuMP

### 0.3.4 
- Add new tests for Copeland
- Documentation added for Copeland 
  
  
### 0.3.3
- ROV (Range of Value) Method implemented.

### 0.3.2
- SD method implemented for determining weights.

### 0.3.1
- fix Copeland.
- add Moora Ratio method with new tests.

### 0.3.0
- entropy() returns a result even though there are NaNs for some criterion.
- rwrapper.R added so the library is callable from within R
- copeland() method added for combining multiple ordering results.
  

### 0.2.9
- Default optimizer is now GLPK (Cbc removed)


### 0.2.8
- Direction of optimization added for nds()
- New tests added

### 0.2.7
- Bug in Moore fixed.
- Bug in Marcos fixed.


### 0.2.6
- Bug in Electre fixed.
- New tests added.
- Tests were divided into several files
- Dependencies upgraded


### 0.2.5
- On/Off switch for tests. 
- New tests.

### 0.2.4
- Base.show(io:IO, MCDMResult) implementations for pretty printing all of the results
- I() implemented, LinearAlgebra package removed from dependencies.
- mean(), geomean(), std(), and cor() are implemented and StatsBase & Statistics packages are removed
- using keyword replaced by import and only the needed functions are loaded at startup.
