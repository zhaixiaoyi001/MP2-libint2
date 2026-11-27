# MP2-libint2

A minimal implementation of second-order Møller-Plesset perturbation theory (MP2) based on the Libint2 integral library. This project is intended for learning and experimenting with quantum chemistry programming, including Hartree-Fock, AO integrals, AO-MO transformation, and MP2 energy evaluation.

This is the **developing branch**, which contains an actively evolving implementation with modularized code structure and experimental features.

---

# Features

Current capabilities include:

* Gaussian basis integral evaluation using Libint2
* Restricted Hartree-Fock (RHF) framework
* AO to MO integral transformation
* MP2 correlation energy calculation
* Modular structure suitable for learning and extension
* CMake-based build system
* Example molecular geometry files (.xyz), output files (.out) and Gaussian 16 results (.log)

---

# Project Structure

```
.
├── main.cpp          # Program entry point
├── integrals.cpp     # AO integral and MP2 energy evaluation using Libint2
├── ao2mo.cpp         # AO to MO integral transformation
├── hartree_fock.h    # Hartree-Fock related definitions
├── linalg.cpp        # Linear algebra utilities
├── globals.cpp       # Global variables and shared data
├── utils.cpp         # Utility functions
├── CMakeLists.txt    # CMake build configuration
├── Makefile          # Makefile build configuration
├── h2o.xyz           # Example molecule: water
├── DPPBz.xyz         # Example molecule: DPPBz
└── test/             # Test files and results
```

---

# Dependencies

* CMake 3.18 or later
* A C++ compiler supporting C++11 or later (GCC or Clang)
* Libint2 with a CMake package that provides `Libint2::int-cxx-static` or `Libint2::cxx`
* Eigen3 with its CMake package configuration

CMake enables OpenMP when it is available.

---

# Installing Libint2

See the [Libint2 project](https://github.com/evaleev/libint) for installation instructions.

---

# Build Instructions

From the repository root, configure and build with CMake.

```bash
cmake -S . -B build
cmake --build build
```

CMake searches for the Libint2 and Eigen3 package configurations automatically. If Libint2 is installed outside the default search paths, pass its installation prefix as `Libint2_ROOT`.

```bash
cmake -S . -B build -DLibint2_ROOT=/path/to/libint2/install
cmake --build build
```

Use `CMAKE_PREFIX_PATH` to add installation prefixes for either dependency. If you know the location of `Libint2Config.cmake` or `libint2-config.cmake`, you can also set `Libint2_DIR` to the directory containing that file.

CMake prefers the precompiled `libint2-cxx.a` through `Libint2::int-cxx-static` when the Libint2 package exports that target. Otherwise, it uses `Libint2::cxx`.

With a single-configuration generator such as Unix Makefiles or Ninja, the executable is `build/MP2` and the build type defaults to `Release`.

---

# Running the Program

Set the thread count and run an example from the repository root.

```bash
export LIBINT_NUM_THREADS=20
./build/MP2 h2o.xyz aug-cc-pVTZ
```

To run the DPPBz example, use the following command.

```bash
./build/MP2 DPPBz.xyz def2-SVP
```

MP2 uses frozen core by default. Use `--frozen-core` to select it explicitly or
`--full` to correlate all electrons.

```bash
./build/MP2 h2o.xyz aug-cc-pVTZ --frozen-core
./build/MP2 h2o.xyz aug-cc-pVTZ --full
```

For neutral, closed-shell, all-electron calculations, the program freezes the
lowest-energy occupied orbitals in the MP2 step and includes every virtual
orbital. The output shows the number of frozen and correlated occupied orbitals.

The molecular count is the sum of the atomic counts below. The 6-31G and
6-311G families, including diffuse and polarized variants, use the `FreezeG2`
convention. Other bases use the largest noble-gas core. Both conventions keep
the outer core s and p orbitals of K, Ca, Rb, and Sr in the correlation space.
[Gaussian Frozen Core Options](https://wild.life.nctu.edu.tw/~jsyu/compchem/g09/g09ur/k_fc.htm)

| Elements | Other basis sets | 6-31G and 6-311G families |
| --- | ---: | ---: |
| H–He | 0 | 0 |
| Li–Ne | 1 | 1 |
| Na–Ca | 5 | 5 |
| Sc–Zn | 9 | 9 |
| Ga–Kr | 9 | 14 |
| Rb–Sr | 14 | 14 |
| Y–Cd | 18 | 18 |
| In–I | 18 | 23 |

The existing STO-3G initial guess sets the H–I element range. For In–I with a
6-31G or 6-311G family basis supplied by Libint2, the table extends the G2 rule
to the filled 4d shell.

The program will:

1. Read molecular geometry
2. Construct basis set
3. Compute AO integrals
4. Perform Hartree-Fock calculation
5. Transform integrals to MO basis
6. Compute MP2 correlation energy

The MP2 AO-to-MO transformation uses Cauchy–Schwarz screening by default. It
reuses the Hartree–Fock shell-pair bounds and skips shell quartets whose bound is
below `1e-12`. The threshold bounds the magnitude of each discarded AO integral.

## Molden orbital export

`hf.molden` contains the RHF orbitals and orbital energies. Add
`--natural-orbitals` to write a separate `mp2-no.molden` file in the current
directory after MP2 completes.

```bash
LIBINT_NUM_THREADS=1 ./build/MP2 --natural-orbitals h2o.xyz aug-cc-pVDZ
```

The MP2 file contains all retained orbitals of the unrelaxed, spin-summed MP2
density, sorted by decreasing natural occupation. `Occup=` records the natural
occupation, and `Ene=` uses zero as a placeholder. In frozen-core mode, the core
orbitals retain their RHF coefficients and occupation of 2.

MP2 requires at least one active occupied orbital and one virtual orbital. If
MP2 is skipped and `--natural-orbitals` is set, the program exports `hf.molden`
as usual and then exits with an error. It only creates or replaces
`mp2-no.molden` after a successful export.

---

# License

This project uses Libint2, which is distributed under GPL/LGPL licenses.

See:

```
LICENSE
COPYING
```

for details.

---

# Author

Xiaoyi Zhai

---

# Acknowledgements

* Libint2 by Edward F. Valeev
* Quantum chemistry open source community

---

# Notes

This code is intended primarily for educational and research learning purposes, not production-level calculations.
