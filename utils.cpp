/*
 *  Original file: hartree-fock++.cc
 *  Copyright (C) 2004-2026 Edward F. Valeev
 *
 *  This file is part of Libint library.
 *
 *  Libint library is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU Lesser General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  Libint library is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public License
 *  along with Libint library.  If not, see <http://www.gnu.org/licenses/>.
 *
 */

#include "hartree_fock.h"
#include <algorithm>
#include <cerrno>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <system_error>
#include <unistd.h>

void write_molden_orbitals(std::ostream& output,
                           const libint2::molden::Export& exporter,
                           const std::vector<int>& core_electrons) {
  exporter.write_prologue(output);
  exporter.write_atoms(output);
  exporter.write_basis(output);
  if (std::any_of(core_electrons.begin(), core_electrons.end(),
                  [](int count) { return count != 0; })) {
    output << "[core]\n";
    for (size_t i = 0; i < core_electrons.size(); ++i) {
      if (core_electrons[i] != 0)
        output << i + 1 << " : " << core_electrons[i] << '\n';
    }
  }
  exporter.write_lcao(output);
}

void write_mp2_natural_orbitals(const std::string& filename,
                               const std::vector<Atom>& atoms,
                               const BasisSet& obs, const Matrix& C,
                               Eigen::Index n_frozen,
                               const Matrix& density_mo,
                               const std::vector<int>& core_electrons) {
  if (!density_mo.allFinite())
    throw std::runtime_error("MP2 density contains non-finite values");

  const Eigen::Index n_active = density_mo.rows();
  Eigen::SelfAdjointEigenSolver<Matrix> solver(density_mo);
  if (solver.info() != Eigen::Success || !solver.eigenvalues().allFinite())
    throw std::runtime_error("Could not diagonalize the MP2 density");

  Matrix natural_coefficients(C.rows(), C.cols());
  natural_coefficients.leftCols(n_frozen) = C.leftCols(n_frozen);
  natural_coefficients.rightCols(n_active).noalias() =
      C.rightCols(n_active) * solver.eigenvectors();
  if (!natural_coefficients.allFinite())
    throw std::runtime_error("MP2 natural orbitals contain non-finite coefficients");

  Eigen::VectorXd occupations(C.cols());
  occupations.head(n_frozen).setConstant(2.0);
  occupations.tail(n_active) = solver.eigenvalues();

  std::vector<Eigen::Index> order(C.cols());
  std::iota(order.begin(), order.end(), Eigen::Index{0});
  std::stable_sort(order.begin(), order.end(), [&](Eigen::Index a, Eigen::Index b) {
    return occupations(a) > occupations(b);
  });

  Matrix sorted_coefficients(C.rows(), C.cols());
  Eigen::VectorXd sorted_occupations(C.cols());
  for (Eigen::Index i = 0; i < C.cols(); ++i) {
    sorted_coefficients.col(i) = natural_coefficients.col(order[i]);
    sorted_occupations(i) = occupations(order[i]);
  }

  // The default Molden orbital energy is zero. Only occupations have meaning
  // for the eigenvectors of the MP2 density.
  const libint2::molden::Export exporter(atoms, obs, sorted_coefficients,
                                         sorted_occupations);
  std::string temporary_path = filename + ".XXXXXX";
  const int fd = mkstemp(&temporary_path[0]);
  if (fd == -1)
    throw std::system_error(errno, std::generic_category(),
                            "Could not create a temporary file for " + filename);

  try {
    if (close(fd) == -1)
      throw std::system_error(errno, std::generic_category(),
                              "Could not close the temporary file for " + filename);
    std::ofstream output(temporary_path);
    if (!output)
      throw std::runtime_error("Could not open the temporary file for " + filename);
    write_molden_orbitals(output, exporter, core_electrons);
    output.close();
    if (!output)
      throw std::runtime_error("Could not write " + filename);
    if (std::rename(temporary_path.c_str(), filename.c_str()) != 0)
      throw std::system_error(errno, std::generic_category(),
                              "Could not replace " + filename);
  } catch (...) {
    std::remove(temporary_path.c_str());
    throw;
  }
}

std::vector<Atom> read_geometry(const std::string& filename) {
  std::cout << "Will read geometry from " << filename << std::endl;
  std::ifstream is(filename);
  if (not is.good()) {
    char errmsg[256] = "Could not open file ";
    strncpy(errmsg + 20, filename.c_str(), 235);
    errmsg[255] = '\0';
    throw std::runtime_error(errmsg);
  }

  // to prepare for MPI parallelization, we will read the entire file into a
  // string that can be
  // broadcast to everyone, then converted to an std::istringstream object that
  // can be used just like std::ifstream
  std::ostringstream oss;
  oss << is.rdbuf();
  // use ss.str() to get the entire contents of the file as an std::string
  // broadcast
  // then make an std::istringstream in each process
  std::istringstream iss(oss.str());

  // check the extension: if .xyz, assume the standard XYZ format, otherwise
  // throw an exception
  if (filename.rfind(".xyz") == std::string::npos)
    throw std::invalid_argument{"only .xyz files are accepted"};
  long long natoms;
  if (!(iss >> natoms) || natoms <= 0)
    throw std::invalid_argument("Expected a positive atom count in " + filename);
  iss.seekg(0);
  return libint2::read_dotxyz(iss);
}

int count_frozen_core_orbitals(const std::vector<Atom>& atoms,
                               const std::string& basisname,
                               const std::vector<int>& core_electrons) {
  std::string basis_family;
  for (const unsigned char ch : basisname) {
    if (ch != '+') basis_family += static_cast<char>(std::tolower(ch));
  }
  const bool freeze_g2 = basis_family.rfind("6-31g", 0) == 0 ||
                         basis_family.rfind("6-311g", 0) == 0 ||
                         basis_family.rfind("mc-311g", 0) == 0;

  struct CoreRange {
    int last_atomic_number;
    int default_count;
    int g2_count;
  };
  // Gaussian FC counts. K/Ca and Rb/Sr retain their outer core s and p shells.
  // Extend the G2 filled d-shell rule to In-I for Libint2's Pople basis sets.
  static constexpr CoreRange core_ranges[] = {
      {2, 0, 0},    // H-He
      {10, 1, 1},   // Li-Ne
      {20, 5, 5},   // Na-Ca
      {30, 9, 9},   // Sc-Zn
      {36, 9, 14},  // Ga-Kr
      {38, 14, 14}, // Rb-Sr
      {48, 18, 18}, // Y-Cd
      {53, 18, 23}, // In-I
      // PySCF's chemcore_atm convention for Xe and heavier elements.
      {70, 18, 18},   // Xe-Yb
      {80, 23, 23},   // Lu-Hg
      {103, 34, 34},  // Tl-Lr
      {112, 50, 50},  // Rf-Cn
      {118, 55, 55},  // Nh-Og
  };

  int count = 0;
  for (size_t i = 0; i < atoms.size(); ++i) {
    const auto z = atoms[i].atomic_number;
    const auto range = std::find_if(
        std::begin(core_ranges), std::end(core_ranges), [z](const CoreRange& core) {
          return z <= core.last_atomic_number;
        });
    if (z < 1 || range == std::end(core_ranges))
      throw std::invalid_argument("Invalid atomic number for frozen core: " +
                                  std::to_string(z));
    const auto all_electron_count = freeze_g2 ? range->g2_count : range->default_count;
    count += std::max(0, all_electron_count - core_electrons[i] / 2);
  }
  return count;
}

Matrix compute_shellblock_norm(const BasisSet& obs, const Matrix& A) {
  const auto nsh = obs.size();
  Matrix Ash(nsh, nsh);

  auto shell2bf = obs.shell2bf();
  for (size_t s1 = 0; s1 != nsh; ++s1) {
    const auto& s1_first = shell2bf[s1];
    const auto& s1_size = obs[s1].size();
    for (size_t s2 = 0; s2 != nsh; ++s2) {
      const auto& s2_first = shell2bf[s2];
      const auto& s2_size = obs[s2].size();

      Ash(s1, s2) = A.block(s1_first, s2_first, s1_size, s2_size)
                        .lpNorm<Eigen::Infinity>();
    }
  }

  return Ash;
}
