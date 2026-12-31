module JMcDM

# Dependencies
using Requires


# Modules Game, DataEnvelop, and SECA are activated
# whenever the JuMP and Ipopt packages are required
# manually by the user.
export game, dataenvelop

function __init__()
    @require Ipopt = "b6b21f68-93f8-5de0-b562-5493be1d77c9" begin
        @require JuMP = "4076af6c-e467-56ae-b986-b466b2749572" begin
            include("game.jl")
            import .Game: game, GameResult
            export GameResult

            include("seca.jl")
            import .SECA: seca, SECAResult, SECAMethod
            export SECAMethod
            export SECAResult
            export seca

            include("dataenvelop.jl")
            import .DataEnvelop: dataenvelop, DataEnvelopResult
            export DataEnvelopResult

            include("bestworst.jl")
            import .BestWorstMethod: bestworst, BestWorstResult
            export bestworst 
            export BestWorstResult
        end
    end

    # ROCOSD is a mixed-integer model, which is not supported by Ipopt
    @require HiGHS = "87dc4568-4c63-4d18-b0c0-bb2238e4078b" begin
        @require JuMP = "4076af6c-e467-56ae-b986-b466b2749572" begin
            include("rocosd.jl")
            import .ROCOSD: rocosd, ROCOSDResult
            export rocosd
            export ROCOSDResult
        end
    end
end

# Abstract Types
abstract type MCDMResult end
abstract type SCDMResult end
abstract type MCDMMethod end

"""
    struct MCDMSetting
        df::Matrix
        weights::Array{Float64, 1}
        fns::Array{Function, 1}
    end

    Immutable data structure for a MCDM setting.

# Arguments
- `df::Matrix`: The decision matrix in type of Matrix.
- `weights::Array{Float64,1}`: Array of weights for each criterion.
- `fns::Array{<:Function, 1}`: Array of functions. The elements are either minimum or maximum.

# Description
Many methods including Topsis, Electre, Waspas, etc., use a decision matrix, weights, and directions
of optimizations in types of Matrix and Vector, respectively. The type MCDMSetting simply
holds these information to pass them into methods easily. Once a MCDMSetting object is created, the problem
can be passed into several methods like topsis(setting), electre(setting), waspas(setting), etc.

# Examples

```julia-repl
julia> df = DataFrame();
julia> df[:, :x] = Float64[9, 8, 7];
julia> df[:, :y] = Float64[7, 7, 8];
julia> df[:, :z] = Float64[6, 9, 6];
julia> df[:, :q] = Float64[7, 6, 6];

julia> w = Float64[4, 2, 6, 8];

julia> fns = [maximum, maximum, maximum, maximum];

julia> setting = MCDMSetting(Matrix(df), w, fns)

julia> result = topsis(setting);
julia> # Same result can be obtained using
julia> result2 = mcdm(setting, TopsisMethod())
```

"""
struct MCDMSetting
    df::Matrix
    weights::Array{Float64,1}
    fns::Array{F,1} where {F<:Function}
end

# mcdm() is extended by the modules of the ranking methods
include("mcdm.jl")

# includes
include("greynumber.jl")
include("utilities.jl")
include("normalizations.jl")
include("topsis.jl")
include("fuca.jl")
include("oreste.jl")
include("eatwios.jl")
include("ervd.jl")
include("vikor.jl")
include("electre.jl")
include("outranking.jl")
include("electre1.jl")
include("electre2.jl")
include("electre3.jl")
include("electretri.jl")
include("moora.jl")
include("dematel.jl")
include("ahp.jl")
include("nds.jl")
include("singlecriterion.jl")
include("grey.jl")
include("saw.jl")
include("aras.jl")
include("aroman.jl")
include("wpm.jl")
include("waspas.jl")
include("edas.jl")
include("marcos.jl")
include("mabac.jl")
include("mairca.jl")
include("copras.jl")
include("promethee.jl")
include("flowsort.jl")
include("cocoso.jl")
include("critic.jl")
include("criticm.jl")
include("gmdcritic.jl")
include("iqrbow.jl")
include("entropy.jl")
include("gini.jl")
include("angular.jl")
include("codas.jl")
include("psi.jl")
include("moosra.jl")
include("merec.jl")
include("lopcow.jl")
include("mpsi.jl")
include("lodeci.jl")
include("ccsd.jl")
include("dcritic.jl")
include("itara.jl")
include("wenslo.jl")
include("spc.jl")
include("maxc.jl")
include("logsta.jl")
include("crisus.jl")
include("centroidous.jl")
include("sciv.jl")
include("fucom.jl")
include("lbwa.jl")
include("swara.jl")
include("piprecias.jl")
include("siwec.jl")
include("rancom.jl")
include("roc.jl")
include("rrw.jl")
include("rsw.jl")
include("sbwm.jl")
include("wings.jl")
include("opa.jl")
include("multimoora.jl")
include("ocra.jl")
include("lmaw.jl")
include("todim.jl")
include("spotis.jl")

include("summary.jl")

include("sd.jl")
include("rov.jl")
include("piv.jl")
include("cilos.jl")
include("idocriw.jl")
include("ram.jl")
include("wisp.jl")
include("rim.jl")
include("raps.jl")
include("mcrat.jl")
include("cobra.jl")
include("rawec.jl")
include("rams.jl")
include("ratmi.jl")
include("syai.jl")
include("probid.jl")
include("sprobid.jl")
include("wedba.jl")
include("mara.jl")
include("rafsi.jl")
include("regime.jl")
include("macbeth.jl")
include("maut.jl")
include("smart.jl")

include("copeland.jl")
include("borda.jl")
include("cradis.jl")

include("fuzzy/fuzzy.jl")

# imports from modules
import .Topsis: topsis, TopsisMethod, TopsisResult
import .FUCA: fuca, FucaMethod, FUCAResult
import .ORESTE: oreste, ORESTEMethod, ORESTEResult
import .EATWIOS: eatwios, EATWIOSMethod, EATWIOSResult
import .ERVD: ervd, ERVDMethod, ERVDResult
import .SPOTIS: spotis, SpotisMethod, SPOTISResult
import .WPM: wpm, WPMResult, WPMMethod
import .WASPAS: waspas, WASPASResult, WaspasMethod
import .VIKOR: vikor, VikorMethod, VikorResult
import .SD: sd, SDResult
import .SAW: saw, SawResult, SawMethod
import .ROV: rov, ROVMethod, ROVResult
import .PSI: psi, PSIMethod, PSIResult
import .PROMETHEE: promethee, PrometheeMethod, PrometheeResult
import .PROMETHEE: prometLinear, prometVShape, prometUShape, prometQuasi, prometLevel
import .FLOWSORT: flowsort, FlowSortResult
import .ELECTRETRI: electretrib, ElectreTriBResult, electretric, ElectreTriCResult
import .NDS: nds, NDSResult
import .MOOSRA: moosra, MoosraResult, MoosraMethod
import .MOORA: moora, MooraMethod, MooraResult
import .MARCOS: marcos, MarcosMethod, MarcosResult
import .MAIRCA: mairca, MaircaMethod, MAIRCAResult
import .MABAC: mabac, MABACResult, MabacMethod
import .GREY: grey, GreyMethod, GreyResult
import .ARAS: aras, ArasMethod, ARASResult
import .AROMAN: aroman, AROMANMethod, AROMANResult
import .COCOSO: cocoso, CocosoMethod, CoCoSoResult
import .CODAS: codas, CodasMethod, CODASResult
import .COPRAS: copras, CoprasMethod, COPRASResult
import .EDAS: edas, EdasMethod, EDASResult
import .CRITIC: critic, CRITICResult, CriticMethod
import .CRITICM: criticm, CRITICMResult
import .GMDCRITIC: gmdcritic, GMDCRITICResult
import .IQRBOW: iqrbow, IQRBOWResult
import .ELECTRE: electre, ElectreMethod, ElectreResult
import .ELECTRE1: electre1, Electre1Method, Electre1Result
import .ELECTRE2: electre2, Electre2Method, Electre2Result
import .ELECTRE3: electre3, Electre3Method, Electre3Result
import .DEMATEL: dematel, DematelResult
import .Entropy: entropy, EntropyResult
import .Gini: gini, GiniResult
import .ANGULAR: angular, AngularResult
import .AHP: ahp, ahp_consistency, ahp_RI, AHPResult, AHPConsistencyResult
import .MEREC: merec, MERECResult, MERECMethod
import .PIV: piv, PIVResult, PIVMethod
import .LOPCOW: lopcow, LOPCOWResult, LOPCOWMethod
import .MPSI: mpsi, MPSIResult, MPSIMethod
import .LODECI: lodeci, LODECIResult, LODECIMethod
import .CCSD: ccsd, CCSDResult
import .DCRITIC: dcritic, DCRITICResult
import .ITARA: itara, ITARAResult
import .WENSLO: wenslo, WENSLOResult
import .SPC: spc, SPCResult
import .MAXC: maxc, MAXCResult
import .LOGSTA: logsta, LOGSTAResult
import .CRISUS: crisus, CRISUSResult
import .CENTROIDOUS: centroidous, CENTROIDOUSResult
import .SCIV: sciv, SCIVResult
import .FUCOM: fucom, FUCOMResult
import .LBWA: lbwa, LBWAResult
import .SWARA: swara, SWARAResult
import .PIPRECIAS: piprecias, PIPRECIASResult
import .SIWEC: siwec, SIWECResult
import .RANCOM: rancom, RANCOMResult
import .ROC: roc, ROCResult
import .RRW: rrw, RRWResult
import .RSW: rsw, RSWResult
import .SBWM: sbwm, SBWMResult
import .WINGS: wings, WINGSResult
import .OPA: opa, OPAResult
import .MULTIMOORA: multimoora, MULTIMOORAResult, MULTIMOORAMethod
import .OCRA: ocra, OCRAResult, OCRAMethod
import .LMAW: lmaw, LMAWResult, LMAWMethod
import .TODIM: todim, TODIMResult, TODIMMethod
import .CILOS: cilos, CILOSResult
import .IDOCRIW: idocriw, IDOCRIWResult
import .RAM: ram, RAMResult, RAMMethod
import .WISP: wisp, WISPResult, WISPMethod
import .RIM: rim, RIMResult, RimMethod
import .RAPS: raps, RAPSResult, RAPSMethod
import .MCRAT: mcrat, MCRATResult, MCRATMethod
import .COBRA: cobra, COBRAResult, COBRAMethod
import .RAWEC: rawec, RAWECResult, RAWECMethod
import .RAMS: rams, RAMSResult, RAMSMethod
import .RATMI: ratmi, RATMIResult, RATMIMethod
import .SYAI: syai, SYAIResult, SYAIMethod
import .PROBID: probid, PROBIDResult, PROBIDMethod
import .WEDBA: wedba, WEDBAResult, WEDBAMethod
import .SPROBID: sprobid, SPROBIDResult, SPROBIDMethod
import .MARA: mara, MARAResult, MARAMethod
import .RAFSI: rafsi, RAFSIResult, RAFSIMethod
import .REGIME: regime, REGIMEResult, REGIMEMethod
import .MACBETH: macbeth, MACBETHResult, MACBETHMethod
import .MAUT: maut, MAUTResult, MAUTMethod
import .MAUT: mautLinear, mautExp, mautLog, mautLn, mautQuadratic, mautStep
import .SMART: smart, smartweights, SMARTResult, SMARTMethod
import .CRADIS: cradis, CradisMethod, CRADISResult
import .Borda: borda

import .SCDM: LaplaceResult, MaximinResult, MaximaxResult, MinimaxResult, MiniminResult
import .SCDM: SavageResult, HurwiczResult, MLEResult, ExpectedRegretResult
import .SCDM:
    laplace, maximax, maximin, minimax, minimin, savage, hurwicz, mle, expectedregret

import .GreyNumbers: GreyNumber, kernel, whitenizate, simplify, center, radius

import .Utilities: *
using .Utilities

# export imported functions
export Utilities

# export MCDM methods
export MCDMMethod
export ArasMethod
export AROMANMethod
export CocosoMethod
export CodasMethod
export CoprasMethod
export CriticMethod
export EdasMethod
export ElectreMethod
export Electre1Method
export Electre2Method
export Electre3Method
export GreyMethod
export MabacMethod
export MaircaMethod
export MooraMethod
export PrometheeMethod
export SawMethod
export TopsisMethod
export FucaMethod
export ORESTEMethod
export EATWIOSMethod
export ERVDMethod
export VikorMethod
export WPMMethod
export WaspasMethod
export MarcosMethod
export PSIMethod
export MoosraMethod
export ROVMethod
export MERECMethod
export PIVMethod
export LOPCOWMethod
export MPSIMethod
export LODECIMethod
export MULTIMOORAMethod
export OCRAMethod
export LMAWMethod
export TODIMMethod
export RAMMethod
export WISPMethod
export RimMethod
export CradisMethod
export SpotisMethod
export RAPSMethod
export MCRATMethod
export COBRAMethod
export RAWECMethod
export RAMSMethod
export RATMIMethod
export SYAIMethod
export PROBIDMethod
export WEDBAMethod
export SPROBIDMethod
export MARAMethod
export RAFSIMethod
export REGIMEMethod
export MACBETHMethod
export MAUTMethod
export SMARTMethod

export MCDMSetting

# export MCDM types
export MCDMResult
export TopsisResult
export FUCAResult
export ORESTEResult
export EATWIOSResult
export ERVDResult
export VikorResult
export ElectreResult
export Electre1Result
export Electre2Result
export Electre3Result
export MooraResult
export AHPConsistencyResult
export AHPResult
export NDSResult
export GreyResult
export SawResult
export ARASResult
export AROMANResult
export WPMResult
export WASPASResult
export EDASResult
export MarcosResult
export MABACResult
export MAIRCAResult
export COPRASResult
export PrometheeResult
export FlowSortResult
export ElectreTriBResult
export ElectreTriCResult
export CoCoSoResult
export CRITICResult
export CRITICMResult
export GMDCRITICResult
export IQRBOWResult
export EntropyResult
export GiniResult
export AngularResult
export CODASResult
export SDResult
export ROVResult
export PSIResult
export MoosraResult
export MERECResult
export PIVResult
export LOPCOWResult
export MPSIResult
export LODECIResult
export CCSDResult
export DCRITICResult
export ITARAResult
export WENSLOResult
export SPCResult
export MAXCResult
export LOGSTAResult
export CRISUSResult
export CENTROIDOUSResult
export SCIVResult
export FUCOMResult
export LBWAResult
export SWARAResult
export PIPRECIASResult
export SIWECResult
export ROCResult
export RRWResult
export RSWResult
export SBWMResult
export WINGSResult
export OPAResult
export RANCOMResult
export MULTIMOORAResult
export OCRAResult
export LMAWResult
export TODIMResult
export CILOSResult
export IDOCRIWResult
export SPOTISResult
export RAMResult
export WISPResult
export CRADISResult
export RIMResult
export RAPSResult
export MCRATResult
export COBRAResult
export RAWECResult
export RAMSResult
export RATMIResult
export SYAIResult
export PROBIDResult
export WEDBAResult
export SPROBIDResult
export MARAResult
export RAFSIResult
export REGIMEResult
export MACBETHResult
export MAUTResult
export SMARTResult

#  export SCDM types
export SCDMResult
export LaplaceResult
export MaximinResult
export MaximaxResult
export MinimaxResult
export MiniminResult
export SavageResult
export HurwiczResult
export MLEResult
export ExpectedRegretResult


# export utility functions
export euclidean
export normalize
export colmaxs
export colmins
export unitize
export reverseminmax
export makegrey

#  export MCDM tools
export topsis
export fuca
export oreste
export eatwios
export ervd
export vikor
export electre
export electre1, electre2, electre3
export moora
export dematel
export ahp_RI, ahp_consistency, ahp
export nds
export grey
export saw
export aras
export aroman
export wpm
export waspas
export edas
export marcos
export mabac
export mairca
export copras
export flowsort
export electretrib, electretric
export promethee, prometLinear, prometVShape, prometUShape, prometQuasi, prometLevel
export cocoso
export critic
export criticm
export gmdcritic
export iqrbow
export entropy
export gini
export angular
export codas
export sd
export rov
export psi
export moosra
export merec
export piv
export lopcow
export mpsi
export lodeci
export ccsd
export dcritic
export itara
export wenslo
export spc
export maxc
export logsta
export crisus
export centroidous
export sciv
export fucom
export lbwa
export swara
export piprecias
export siwec
export rancom
export roc
export rrw
export rsw
export sbwm
export wings
export opa
export multimoora
export ocra
export lmaw
export todim
export cilos
export idocriw
export ram
export wisp
export rim
export borda
export cradis
export spotis
export raps
export mcrat
export cobra
export rawec
export rams
export ratmi
export syai
export probid
export wedba
export sprobid
export mara
export rafsi
export regime
export macbeth
export maut, mautLinear, mautExp, mautLog, mautLn, mautQuadratic, mautStep
export smart, smartweights

#  export SCDM tools
export laplace
export maximin
export maximax
export minimax
export minimin
export savage
export hurwicz
export mle
export expectedregret

#  export summary function
export summary
export mcdm

# export Copeland module
import JMcDM.Copeland: copeland
export copeland

# export Grey Number elements
export GreyNumber, kernel, whitenizate, simplify, center, radius

export Normalizations

export Fuzzy # Export the whole module

end # module
