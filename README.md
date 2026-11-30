# MP2-libint2

MP2-libint2 is a C++ command-line program for single-point restricted
Hartree–Fock (RHF) and second-order Møller–Plesset perturbation theory (MP2)
calculations on neutral, closed-shell molecules. It is designed for learning and
experimenting with quantum chemistry implementation.

It uses Libint2 for Gaussian integrals and libecpint for scalar effective core
potentials (ECPs). The program starts RHF from a superposition of atomic
densities (SAD), transforms atomic-orbital integrals to the molecular-orbital
basis, and computes frozen-core or full MP2 energies. It can also export RHF
orbitals and MP2 natural orbitals in Molden format.

- [Installation](#installation)
- [Usage](#usage)
- [Basis sets and effective core potentials](#basis-sets-and-effective-core-potentials)
- [Implementation notes](#implementation-notes)
- [Contributing](#contributing)
- [License and acknowledgments](#license-and-acknowledgments)

## Installation

### Requirements

| Dependency | Requirement |
| --- | --- |
| C++ compiler | C++17 support, for example GCC or Clang |
| CMake | 3.18 or later, with a build tool such as Make or Ninja |
| Eigen3 | Development headers and the Eigen3 CMake package |
| Libint2 | C++ API with one-electron and four-center electron-repulsion integrals, and the CMake target `Libint2::int-cxx-static` or `Libint2::cxx` |
| libecpint | Version 1.1 or later with the CMake target `ECPINT::ecpint` |

CMake uses OpenMP when available. On Debian and Ubuntu, the `libeigen3-dev`
package provides the Eigen3 headers and CMake configuration.

### Install the integral libraries

If you already have compatible installations, proceed to the project build.
To install from source, use a generated Libint2 library archive and the
libecpint source. See the [Libint2 build guide](https://github.com/evaleev/libint/wiki#compiling-libint-library)
and [libecpint installation instructions](https://github.com/robashaw/libecpint#installation)
for their build prerequisites and configuration options.

For example, replace the two source paths below with the directories you
unpacked or checked out. These commands install both libraries under
`$HOME/.local`.

```bash
cmake -S /path/to/libint2-source -B build-libint2 \
  -DCMAKE_INSTALL_PREFIX="$HOME/.local/libint2" \
  -DLIBINT2_REQUIRE_CXX_API=ON
cmake --build build-libint2 --parallel 1
cmake --install build-libint2

cmake -S /path/to/libecpint-source -B build-libecpint \
  -DCMAKE_INSTALL_PREFIX="$HOME/.local/libecpint" \
  -DLIBECPINT_BUILD_TESTS=OFF
cmake --build build-libecpint --parallel 1
cmake --install build-libecpint
```

### Build MP2-libint2

Clone the development branch and configure from the repository root. Set the
two package roots to your installation prefixes. Omit them if CMake already
finds both packages. If Eigen3 is installed in a custom location, pass its
prefix through `-DCMAKE_PREFIX_PATH`.

```bash
git clone --branch developing https://github.com/zhaixiaoyi001/MP2-libint2.git
cd MP2-libint2
cmake -S . -B build \
  -DLibint2_ROOT="$HOME/.local/libint2" \
  -Decpint_ROOT="$HOME/.local/libecpint"
cmake --build build --parallel 1
```

With a single-configuration generator such as Unix Makefiles or Ninja,
`Release` is the default build type and `build/MP2` is the executable. CMake
prefers the precompiled `Libint2::int-cxx-static` target when available.

The repository Makefile wraps CMake and copies the executable to `./MP2`.

```bash
CMAKE_BUILD_PARALLEL_LEVEL=1 make \
  Libint2_ROOT="$HOME/.local/libint2" ecpint_ROOT="$HOME/.local/libecpint"
```

## Usage

### Run your first calculation

From the repository root, run the water example. Omit both positional arguments
to use the same `h2o.xyz` geometry and `aug-cc-pVDZ` basis.

```bash
./build/MP2 h2o.xyz aug-cc-pVDZ
```

The program prints SCF iterations followed by the RHF energy, MP2 correlation
energy, and their sum in hartrees (Eh). The default water calculation freezes one
occupied orbital and correlates four. A reference run produced these energies.

```text
** Hartree-Fock energy =     -76.003354058438
** MP2 correction energy =    -0.232465399498
** Total energy =            -76.235819457937
```

For your own molecule, pass a standard XYZ file and a basis name. The first
line of the XYZ file gives the atom count, the second line is a comment (which
can be blank), and each subsequent line gives an element symbol and its x, y,
and z coordinates in ångströms. Use a basis that covers every element in the
geometry.

### Command-line options

```text
MP2 [-np N] [--frozen-core | --full] [--natural-orbitals]
    [--ecp ELEMENT=FILE]... [geometry.xyz [basis]]
```

| Option | Effect |
| --- | --- |
| `-h`, `--help` | Show command-line help. |
| `-np N` | Set the number of calculation threads. The default is 1. |
| `--frozen-core` | Freeze the lowest-energy occupied orbitals during MP2 according to the selected basis and ECPs. This is the default. |
| `--full` | Correlate all explicit electrons. Electrons represented by an ECP are implicit. |
| `--natural-orbitals` | Export natural orbitals from the unrelaxed MP2 density. |
| `--ecp ELEMENT=FILE` | Override the ECP for an element with a MOLPRO-format file. Repeat for different elements. |

Use `--full` to correlate all five occupied orbitals in the water example.
Quote basis names containing shell metacharacters, as in the `'6-31G*'`
example.

```bash
./build/MP2 --full h2o.xyz aug-cc-pVDZ
./build/MP2 h2o.xyz '6-31G*'
```

### Export orbitals

When the basis is compatible with Molden export, the program writes
`hf.molden` with the RHF orbitals and orbital energies. Use
`--natural-orbitals` to also write `mp2-no.molden` after a completed MP2
calculation. Both files are written to the current working directory and can
replace files with those names.

```bash
./build/MP2 --natural-orbitals h2o.xyz aug-cc-pVDZ
```

The MP2 file lists the natural orbitals of the unrelaxed, spin-summed density
in descending order of occupation.
`Occup=` records the occupation, and `Ene=` is set to zero. Frozen-core
orbitals retain their RHF coefficients and an occupation of 2. For ECP
calculations, both files include a `[core]` section giving the number of
electrons replaced on each ECP center.

MP2 requires at least one active occupied orbital and one virtual orbital.
Requesting natural orbitals when MP2 is skipped produces an error.

## Basis sets and effective core potentials

The bundled files are Gaussian94 exports from Basis Set Exchange 0.12. The
program matches basis names case-insensitively and loads the orbital basis and
any scalar ECP for each element from the same file. Elements with only orbital
data are treated as all-electron. [Basis Set Exchange paper](https://doi.org/10.1021/acs.jcim.9b00725)

| Basis | Gaussian94 file | Data revision |
| --- | --- | --- |
| STO-3G | [sto-3g.g94](basis/sto-3g.g94) | 1 |
| 6-31G | [6-31g.g94](basis/6-31g.g94) | 1 |
| 6-31G* | [6-31g-star.g94](basis/6-31g-star.g94) | 1 |
| cc-pVDZ | [cc-pvdz.g94](basis/cc-pvdz.g94) | 1 |
| cc-pVTZ | [cc-pvtz.g94](basis/cc-pvtz.g94) | 1 |
| aug-cc-pVDZ | [aug-cc-pvdz.g94](basis/aug-cc-pvdz.g94) | 1 |
| aug-cc-pVTZ | [aug-cc-pvtz.g94](basis/aug-cc-pvtz.g94) | 1 |
| def2-SVP | [def2-svp.g94](basis/def2-svp.g94) | 1 (Turbomole 7.3) |
| LANL2DZ | [lanl2dz.g94](basis/lanl2dz.g94) | 0 |
| LANL2TZ | [lanl2tz.g94](basis/lanl2tz.g94) | 0 |
| SBKJC-VDZ | [sbkjc-vdz.g94](basis/sbkjc-vdz.g94) | 0 |

`6-31G(d)`, `LAN2DZ`, `LAN2TZ`, and `SBKJC` are aliases for the corresponding
bundled bases. The bundled Pople bases use Cartesian d functions, and the LANL
bases use Cartesian functions. LANL2TZ covers selected metals.

To use another collection of compatible Gaussian94 files, set
`-DMP2_BASIS_DIR=/path/to/basis` at configure time and rebuild. The default
directory is `basis/` in the source tree. Give each custom file a lowercase
name ending in `.g94`, and pass its name without the extension. Libint2 must
support the highest angular momentum used by the molecule's basis, such as
g shells for Ce–Lu in the bundled def2-SVP data.

### Run an ECP calculation

The bundled HI example with def2-SVP applies the iodine ECP automatically.
It has 26 explicit electrons and 4 frozen occupied orbitals. The RHF energy is
approximately −297.23152552 Eh and the frozen-core MP2 correlation energy
is approximately −0.12855305 Eh.

```bash
./build/MP2 test/HI.xyz def2-SVP
```

To supply your own scalar iodine ECP, place a compatible MOLPRO-format file at
`iodine.ecp` and pass the override. The orbital basis still comes from
`def2-svp.g94`.

```bash
./build/MP2 --ecp I=iodine.ecp test/HI.xyz def2-SVP
```

## Implementation notes

- **RHF initial guess.** The program solves a spherically averaged atomic RHF
  problem for each distinct element in the selected basis and distributes
  open-shell occupations equally within each subshell. ECP atoms use their
  selected potentials and explicit electron counts. For an incompatible basis
  or an unlisted ECP core, the atomic core orbital energies determine the
  occupations. If an atomic SCF reaches its iteration limit, the program uses
  the lowest-energy density found.
  [Lehtola, Phys. Rev. A 101, 012516 (2020)](https://doi.org/10.1103/PhysRevA.101.012516)
- **Frozen-core MP2.** The atomic frozen-orbital counts follow a noble-gas-core
  convention through iodine. The 6-31G, 6-311G, and MC-311G families use the
  G2 convention, extended to the filled 4d shell for In–I. Both conventions
  keep the outer core s and p orbitals of K, Ca, Rb, and Sr active. For Xe and
  heavier elements, the counts follow PySCF's `chemcore_atm` convention. For
  each ECP atom, the number of replaced electron pairs is subtracted from its
  frozen-orbital count, down to a minimum of zero. MP2 includes all retained
  virtual orbitals. [Frozen-core count implementation](utils.cpp)
- **Integral screening.** The MP2 atomic-orbital to molecular-orbital
  transformation reuses the RHF Cauchy–Schwarz bounds and skips shell quartets
  whose bound is below `1e-12`. [AO-to-MO implementation](ao2mo.cpp)

## Contributing

Use GitHub issues for bug reports and pull requests for code or documentation
changes. For calculation discrepancies, include the XYZ input, basis, command
line, dependency versions, and the relevant output. The `test/` directory
contains sample inputs, program outputs, and Gaussian reference logs. The
repository also includes DPPBz as a larger molecular example.
[Issues](https://github.com/zhaixiaoyi001/MP2-libint2/issues) · [Example files](test/) · [DPPBz geometry](DPPBz.xyz)

## License and acknowledgments

Xiaoyi Zhai extended the Libint Hartree–Fock example by Edward F. Valeev with MP2.
The Libint-derived files carry LGPL notices in their source headers. The
repository includes the upstream Libint license notice and the GPL version 3
text. [LICENSE](LICENSE) · [COPYING](COPYING)

The bundled basis data carry their own license. [Basis data license](basis/LICENSE)
