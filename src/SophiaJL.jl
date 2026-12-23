module SophiaJL

# Write your package code here.

# Estruturas e dados
include("data.jl")
include("types.jl")

# Matemática e física
include("math.jl")
include("crossection.jl")

# Amostragem e decaimentos
include("sampling.jl")
include("decays.jl")

export PhotonField, BlackbodyField, PowerLawField
export Event, ResonanceProps, EventState, SimulationConfig
export reset!, push_particle!
export decpar, decpar_phasespace, decsib!
export gauss_legendre_16, po_altra, po_trans, po_xlam, po_rndgam, po_rndbet
export initial, crossection

end
