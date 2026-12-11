# SensitiveLettuce

Julia code accompanying the article:

> *Sensitivity over infinite and finite lattices*

The code computes the frequency and time domain response of the networked
control system over square lattices (infinite and finite, 2D and 1D, 
periodic and mixed boundary conditions) and reproduces the plots.
- Tested with Julia `1.13.3`

## Installation

```
git clone <repository URL>
cd <repository folder>
julia --project -e 'using Pkg; Pkg.instantiate()'
```

## Reproducing plots
Start Julia in the project folder, then:

```julia
using Pkg; Pkg.activate(".")        # or start Julia with --project
include("plottice.jl")              # defines the figure functions only
pltSinf(); pltNyq()                 # Fig.3 left
pltSinf(1); pltNyq()                # Fig.3 right
pltfrSinf()                         # Fig.4
pltH2conv(2*primes(60,100).+1)      # Fig.5
Ns=vcat(55:3:64, 123:10:153);
pltFRSN(Ns,2,Cyc())                 # Fig.6 top left
pltFRSN(Ns,1,Cyc())                 # Fig.6 bot left
Ns=vcat(17:2:23, 123:10:153);
pltFRSN(Ns,2,Acy())                 # Fig.6 top right
pltFRSN(Ns,1,Acy())                 # Fig.6 bot right
pltFRSNh(61,2,Cyc())                # Fig.7 left
pltFRSNh(61,1,Cyc())                # Fig.7 right
pltFRSNh(61,2,Acy())                # Fig.8 left
pltFRSNh(61,1,Acy())                # Fig.8 right
t,v=simlat(61,Cyc()); pltSIM(t,v)   # Fig.9 left
t,v=simlat(21,Acy()); pltSIM(t,v)   # Fig.9 right
pltSIMf(t,v)			    # Fig.10
t,v=simstr(61,Cyc()); pltSIM(t,v)   # Fig.11 left
t,v=simstr(21,Acy()); pltSIM(t,v)   # Fig.11 right
```

## Using the functions directly

```julia
include("SensitiveLettuce.jl")
using .SensitiveLettuce

w = 10 .^ range(-2, 0, length = 400)
r = frSN(23, (17,19), (13,11), w, Acy())   # 23x23 lattice mixed boundary
```

Node indices are an integer for string and a tuple for lattice. For example
`frSN(23, 17, 13, w, Cyc())` and `fr(23, (17,19), (13,11), w, Cyc())`.

## Files

| File | Contents |
|---|---|
| `SensitiveLettuce.jl` | The module: loads packages, includes the files below |
| `bctype.jl` | Boundary-condition types (`Cyc`, `Acy`) |
| `lettucef.jl` | Frequency response over infinite `frSinf` and finite `frSN` lattices |
| `lettucet.jl` | ODE-based time-domain simulations over lattices `simlat` and strings `simstr` |
| `plottice.jl` | Plot functions |