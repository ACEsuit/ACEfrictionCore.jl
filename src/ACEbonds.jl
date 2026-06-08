module ACEbonds

import ACEfrictionCore 

include("./bonds/envelopes.jl") # MS: I believe code in this file is depreciated? 

include("./bonds/bselectors.jl")

include("./bonds/bondcutoffs.jl")

include("./bonds/iterator.jl")


# bondpot.jl defines a JuLIP-calculator-style ACEBondPotential that is unused by
# ACEfriction and is tightly coupled to JuLIP's calculator interface
# (AbstractCalculator / JuLIP.MLIPs.IPBasis / energy). It is intentionally not
# included as part of the JuLIP -> AtomsBase migration.
# include("./bonds/bondpot.jl")

include("./bonds/utils.jl")

end
