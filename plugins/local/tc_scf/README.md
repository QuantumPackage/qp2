Transcorrelated SCF
===================

### Three-electron contribution

TC-SCF makes the energy of the bi-orthogonal determinant,
$\langle \Phi_L | \bar{H} | \Phi_R \rangle$, stationary. The
three-electron term enters this functional (energy `noL_0e` and Fock
matrices `fock_3e_mo_a/b`) whenever the Hamiltonian used afterwards
contains it, explicitly (`three_body_h_tc=True`) or through normal
ordering (`noL_standard=True`, the default): for a single determinant
both give the same energy, hence the same orbitals. This is the
provider `tc_scf_three_e`. With both keywords `False`, the
three-electron term is dropped from the energy and from the Fock
matrices. In all cases the converged orbitals satisfy the left and
right Brillouin conditions of the reported energy. Setting both
keywords to `True` is an error (the three-electron term would be
counted twice) and stops the TC programs.

Each spin Fock matrix includes its three-electron contribution, so the
total Fock matrix, which combines the spin matrices, contains it once.

### Level-shift retries

When the fallback orbital update increases the residual by more than
10%, TC-SCF clears the DIIS history and tries up to five level shifts
from the saved incoming orbitals. It accepts the first shifted update
that lowers the incoming residual. If all attempts fail, it restores
both sets of incoming orbitals and checks convergence as usual.
