#ifndef MP2_ECP_H
#define MP2_ECP_H

#include "hartree_fock.h"

#include <libecpint/ecp.hpp>

struct MolecularEcp {
  libecpint::ECPBasis potentials;
  std::vector<int> core_electrons;
};

struct MolecularBasis {
  BasisSet orbitals;
  MolecularEcp ecp;
};

MolecularBasis load_molecular_basis(
    const std::string& name, const std::vector<Atom>& atoms,
    const std::vector<std::string>& ecp_options = {});
Matrix compute_ecp_integrals(const BasisSet& obs,
                             const libecpint::ECPBasis& potentials);
Matrix compute_sad_guess(const std::vector<Atom>& atoms, const BasisSet& obs,
                         const MolecularEcp& ecp);

#endif
