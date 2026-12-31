# Weighting Methods

The methods in this page determine the weights of the criteria. The weights are in the field `w` of the result and can be 
passed to one of the [MCDM Methods](@ref):

```julia
using JMcDM

decisionMat = [250.0 16 12 5; 200 16 8 3; 300 32 16 4; 275 32 8 4; 225 16 16 2]
fns = [minimum, maximum, maximum, maximum]

w = critic(decisionMat, fns).w

result = topsis(decisionMat, w, fns)
result.scores
```

[SECA](@ref) and [PSI](@ref) also determine the weights, but they are in the page of the MCDM methods because they rank the 
alternatives.

## Objective Methods

The objective methods calculate the weights from the decision matrix.

### Angular
```@docs
JMcDM.angular
```

### CCSD
```@docs
JMcDM.ccsd
```

### Centroidous
```@docs
JMcDM.centroidous
```

### CILOS
```@docs
JMcDM.cilos
```

### CRISUS
```@docs
JMcDM.crisus
```

### CRITIC
```@docs
JMcDM.critic
```

### CRITIC-M
```@docs
JMcDM.criticm
```

### D-CRITIC
```@docs
JMcDM.dcritic
```

### Entropy
```@docs
JMcDM.entropy
```

### Gini Coefficient
```@docs
JMcDM.gini
```

### GMD-CRITIC
```@docs
JMcDM.gmdcritic
```

### IDOCRIW
```@docs
JMcDM.idocriw
```

### IQRBOW
```@docs
JMcDM.iqrbow
```

### ITARA
```@docs
JMcDM.itara
```

### LODECI
```@docs
JMcDM.lodeci
```

### LOGSTA
```@docs
JMcDM.logsta
```

### LOPCOW
```@docs
JMcDM.lopcow
```

### MAXC
```@docs
JMcDM.maxc
```

### MEREC
```@docs
JMcDM.merec
```

### MPSI
```@docs
JMcDM.mpsi
```

### ROCOSD
```@docs
JMcDM.rocosd
```

### SCIV-Weight
```@docs
JMcDM.sciv
```

### SD
```@docs
JMcDM.sd
```

### SPC
```@docs
JMcDM.spc
```

### WENSLO
```@docs
JMcDM.wenslo
```

## Subjective Methods

The subjective methods calculate the weights from the judgments of the decision makers.

### AHP
```@docs
JMcDM.ahp
```

### Best-Worst
```@docs
JMcDM.bestworst
```

### DEMATEL
```@docs
JMcDM.dematel
```

### FUCOM
```@docs
JMcDM.fucom
```

### LBWA
```@docs
JMcDM.lbwa
```

### OPA
```@docs
JMcDM.opa
```

### PIPRECIA-S
```@docs
JMcDM.piprecias
```

### RANCOM
```@docs
JMcDM.rancom
```

### ROC
```@docs
JMcDM.roc
```

### RRW
```@docs
JMcDM.rrw
```

### RSW
```@docs
JMcDM.rsw
```

### SBWM
```@docs
JMcDM.sbwm
```

### SIWEC
```@docs
JMcDM.siwec
```

### SMART Weights
```@docs
JMcDM.smartweights
```

### SWARA
```@docs
JMcDM.swara
```

### WINGS
```@docs
JMcDM.wings
```
