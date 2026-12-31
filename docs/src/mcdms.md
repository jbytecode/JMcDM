# MCDM Methods

The methods in this page rank the alternatives using a decision matrix, the weights of the criteria, and the directions of 
optimization. The weights can be determined using one of the [Weighting Methods](@ref).

SECA and PSI determine the weights themselves. [AHP](@ref) can also rank the alternatives, but it is in the page of the 
weighting methods.

## Ranking Methods

### ARAS
```@docs
JMcDM.aras
```

### AROMAN
```@docs
JMcDM.aroman
```

### COBRA
```@docs
JMcDM.cobra
```

### CoCoSo
```@docs
JMcDM.cocoso
```

### CODAS
```@docs
JMcDM.codas
```

### COPRAS
```@docs
JMcDM.copras
```

### CRADIS
```@docs
JMcDM.cradis
```

### EATWOS and EATWIOS
```@docs
JMcDM.eatwios
```

### EDAS
```@docs
JMcDM.edas
```

### ELECTRE
```@docs
JMcDM.electre
```

### ELECTRE I
```@docs
JMcDM.electre1
```

### ELECTRE II
```@docs
JMcDM.electre2
```

### ELECTRE III
```@docs
JMcDM.electre3
```

### ERVD
```@docs
JMcDM.ervd
```

### FUCA
```@docs
JMcDM.fuca
```

### Grey Relational Analysis
```@docs
JMcDM.grey
```

### LMAW
```@docs
JMcDM.lmaw
```

### MABAC
```@docs
JMcDM.mabac
```

### MACBETH
```@docs
JMcDM.macbeth
```

### MAIRCA
```@docs
JMcDM.mairca
```

### MARA
```@docs
JMcDM.mara
```

### MARCOS
```@docs
JMcDM.marcos
```

### MAUT
```@docs
JMcDM.maut
JMcDM.mautLinear
JMcDM.mautExp
JMcDM.mautLog
JMcDM.mautLn
JMcDM.mautQuadratic
JMcDM.mautStep
```

### MCRAT
```@docs
JMcDM.mcrat
```

### MOORA
```@docs
JMcDM.moora
```

### MOOSRA
```@docs
JMcDM.moosra
```

### MULTIMOORA
```@docs
JMcDM.multimoora
```

### Non-dominated Sorting
```@docs
JMcDM.nds
```

### OCRA
```@docs
JMcDM.ocra
```

### ORESTE
```@docs
JMcDM.oreste
```

### PIV
```@docs
JMcDM.piv
```

### PROBID
```@docs
JMcDM.probid
```

### PROMETHEE
```@docs
JMcDM.promethee
```

### PSI
```@docs
JMcDM.psi
```

### RAFSI
```@docs
JMcDM.rafsi
```

### RAM
```@docs
JMcDM.ram
```

### RAMS
```@docs
JMcDM.rams
```

### RAPS
```@docs
JMcDM.raps
```

### RATMI
```@docs
JMcDM.ratmi
```

### RAWEC
```@docs
JMcDM.rawec
```

### REGIME
```@docs
JMcDM.regime
```

### RIM
```@docs
JMcDM.rim
```

### ROV
```@docs
JMcDM.rov
```

### SAW
```@docs
JMcDM.saw
```

### SECA
```@docs
JMcDM.seca
```

### SMART
```@docs
JMcDM.smart
```

### SPOTIS
```@docs
JMcDM.spotis
```

### sPROBID
```@docs
JMcDM.sprobid
```

### SYAI
```@docs
JMcDM.syai
```

### TODIM
```@docs
JMcDM.todim
```

### TOPSIS
```@docs
JMcDM.topsis
```

### VIKOR
```@docs
JMcDM.vikor
```

### WASPAS
```@docs
JMcDM.waspas
```

### WEDBA
```@docs
JMcDM.wedba
```

### WISP
```@docs
JMcDM.wisp
```

### WPM
```@docs
JMcDM.wpm
```

## Sorting Methods

These methods assign the alternatives to ordered categories.

### ELECTRE Tri-B and Tri-nB
```@docs
JMcDM.electretrib
```

### ELECTRE Tri-C and Tri-nC
```@docs
JMcDM.electretric
```

### FlowSort
```@docs
JMcDM.flowsort
```

## Combining Rankings

These methods combine the results of other methods.

### Borda Count
```@docs
JMcDM.borda
```

### Copeland
```@docs
JMcDM.copeland
```
