/*
 *  Original file: hartree-fock++.cc
 *  Modified by Xiaoyi Zhai, code for MP2 energy calculation was added.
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

#include "ecp.h"

#include <charconv>

int main(int argc, char* argv[]) {
  using std::cerr;
  using std::cout;
  using std::endl;

  try {
    std::vector<std::string> positional_args;
    std::vector<std::string> ecp_options;
    std::string mp2_option;
    int thread_count = 1;
    bool parse_options = true;
    bool show_help = false;
    bool export_natural_orbitals = false;
    for (int i = 1; i < argc; ++i) {
      const std::string arg = argv[i];
      if (parse_options && arg == "--") {
        parse_options = false;
      } else if (parse_options && (arg == "--help" || arg == "-h")) {
        show_help = true;
      } else if (parse_options && arg == "-np") {
        if (i + 1 == argc)
          throw std::invalid_argument("-np requires a thread count");
        const std::string value = argv[++i];
        const auto end = value.data() + value.size();
        const auto [ptr, error] = std::from_chars(value.data(), end, thread_count);
        if (error != std::errc{} || ptr != end || thread_count < 1 ||
            thread_count > (1 << 16))
          throw std::invalid_argument("-np requires an integer from 1 to 65536");
      } else if (parse_options && arg == "--natural-orbitals") {
        export_natural_orbitals = true;
      } else if (parse_options && arg == "--ecp") {
        if (i + 1 == argc || argv[i + 1][0] == '-')
          throw std::invalid_argument("--ecp requires ELEMENT=FILE");
        ecp_options.emplace_back(argv[++i]);
      } else if (parse_options && (arg == "--frozen-core" || arg == "--full")) {
        if (!mp2_option.empty() && mp2_option != arg)
          throw std::invalid_argument(
              "--frozen-core and --full are mutually exclusive");
        mp2_option = arg;
      } else if (parse_options && !arg.empty() && arg.front() == '-') {
        throw std::invalid_argument("Unknown option " + arg + ". See --help.");
      } else {
        positional_args.push_back(arg);
      }
    }
    if (positional_args.size() > 2)
      throw std::invalid_argument(
          "Expected at most a geometry file and a basis set. See --help.");
    if (show_help) {
      cout << "Usage: " << argv[0]
           << " [-np N] [--frozen-core | --full] [--natural-orbitals]\n"
           << "       [--ecp ELEMENT=FILE]... [geometry.xyz [basis]]\n"
           << "  -np N               Number of threads (default: 1)\n"
           << "  --frozen-core       Freeze core orbitals in MP2 (default)\n"
           << "  --full              Correlate all electrons in MP2\n"
           << "  --natural-orbitals  Write unrelaxed MP2 orbitals to mp2-no.molden\n"
           << "                      Requires a completed MP2 calculation. RHF uses hf.molden.\n"
           << "  --ecp ELEMENT=FILE  Use a MOLPRO ECP file for an element (repeatable)\n"
           << "  RHF initial guess: SAD (superposition of atomic densities)\n"
           << "  Defaults: h2o.xyz aug-cc-pVDZ\n";
      return 0;
    }

    const bool frozen_core = mp2_option != "--full";

    /*** =========================== ***/
    /*** initialize molecule         ***/
    /*** =========================== ***/

    const auto filename =
        positional_args.empty() ? "h2o.xyz" : positional_args[0];
    const auto basisname =
        positional_args.size() < 2 ? "aug-cc-pVDZ" : positional_args[1];
    bool do_density_fitting = false;
    double cholesky_threshold = 1e-4;
    const auto atoms = read_geometry(filename);
    libint2::Shell::do_enforce_unit_normalization(false);
    const auto [obs, ecp] = load_molecular_basis(basisname, atoms, ecp_options);
    const bool has_ecp = ecp.potentials.getN() != 0;

    // set up thread pool
    {
      using libint2::nthreads;
      nthreads = thread_count;
#if defined(_OPENMP)
      omp_set_num_threads(nthreads);
#endif
      std::cout << "Will scale over " << nthreads
#if defined(_OPENMP)
                << " OpenMP"
#else
                << " C++11"
#endif
                << " threads" << std::endl;
    }

    auto point_charges = libint2::make_point_charges(atoms);
    auto nelectron = 0;
    for (size_t i = 0; i < atoms.size(); ++i) {
      const int charge = atoms[i].atomic_number - ecp.core_electrons[i];
      point_charges[i].first = charge;
      nelectron += charge;
    }
    if (nelectron <= 0 || nelectron % 2 != 0)
      throw std::invalid_argument("RHF requires a positive even electron count. Got " +
                                  std::to_string(nelectron));
    const auto ndocc = nelectron / 2;
    const int n_frozen =
        frozen_core ? count_frozen_core_orbitals(atoms, basisname, ecp.core_electrons) : 0;
    if (n_frozen > ndocc)
      throw std::invalid_argument(
          "Frozen core count exceeds the number of occupied orbitals");
    cout << "# of electrons = " << nelectron << endl;
    for (int i = 0; i < ecp.potentials.getN(); ++i) {
      const auto atom = ecp.potentials.getAtom(i);
      cout << "ECP on atom " << atom + 1 << " ("
           << libint2::chemistry::get_element_info().at(atoms[atom].atomic_number - 1).symbol
           << ") replaces " << ecp.core_electrons[atom] << " core electrons\n";
    }

    // compute the nuclear repulsion energy
    auto enuc = 0.0;
    for (auto i = 0; i < atoms.size(); i++)
      for (auto j = i + 1; j < atoms.size(); j++) {
        auto xij = atoms[i].x - atoms[j].x;
        auto yij = atoms[i].y - atoms[j].y;
        auto zij = atoms[i].z - atoms[j].z;
        auto r2 = xij * xij + yij * yij + zij * zij;
        auto r = sqrt(r2);
        enuc += point_charges[i].first * point_charges[j].first / r;
      }
    cout << "Nuclear repulsion energy = " << std::setprecision(15) << enuc
         << endl;

    cout << "Atomic Cartesian coordinates (a.u.):" << endl;
    for (const auto& a : atoms)
      std::cout << a.atomic_number << " " << a.x << " " << a.y << " " << a.z
                << std::endl;

    cout << "orbital basis set rank = " << obs.nbf() << endl;

    // initializes the Libint integrals library ... now ready to compute
    libint2::initialize();

    /*** =========================== ***/
    /*** compute 1-e integrals       ***/
    /*** =========================== ***/

    // compute OBS non-negligible shell-pair list
    shellpair_list_t obs_shellpairs;
    shellpair_data_t obs_shellpair_data;
    {
      const auto tstart = std::chrono::high_resolution_clock::now();
      std::tie(obs_shellpairs, obs_shellpair_data) = compute_shellpairs(obs);
      size_t nsp = 0;
      for (const auto& sp : obs_shellpairs) {
        nsp += sp.second.size();
      }
      const auto tstop = std::chrono::high_resolution_clock::now();
      const std::chrono::duration<double> time_elapsed = tstop - tstart;
      std::cout << "computed shell-pair data in " << time_elapsed.count()
                << " seconds: # of {all,non-negligible} shell-pairs = {"
                << obs.size() * (obs.size() + 1) / 2 << "," << nsp << "}"
                << std::endl;
    }

    // compute one-body integrals
    auto S = compute_1body_ints<Operator::overlap>(obs, obs_shellpairs)[0];
    auto T = compute_1body_ints<Operator::kinetic>(obs, obs_shellpairs)[0];
    auto V = compute_1body_ints<Operator::nuclear>(obs, obs_shellpairs,
                                                  point_charges)[0];
    Matrix H = T + V;
    T.resize(0, 0);
    V.resize(0, 0);
    if (has_ecp) H += compute_ecp_integrals(obs, ecp.potentials);

    // compute orthogonalizer X such that X.transpose() . S . X = I
    Matrix X, Xinv;
    double XtX_condition_number;  // condition number of "re-conditioned"
                                  // overlap obtained as Xinv.transpose() . Xinv
    // one should think of columns of Xinv as the conditioned basis
    // Re: name ... cond # (Xinv.transpose() . Xinv) = cond # (X.transpose() .
    // X)
    // by default assume can manage to compute with condition number of S <=
    // 1/eps
    // this is probably too optimistic, but in well-behaved cases even 10^11 is
    // OK
    double S_condition_number_threshold =
        1.0 / std::numeric_limits<double>::epsilon();
    std::tie(X, Xinv, XtX_condition_number) =
        conditioning_orthogonalizer(S, S_condition_number_threshold);
    if (ndocc > X.cols())
      throw std::invalid_argument("Orbital basis cannot accommodate " +
                                  std::to_string(ndocc) + " occupied orbitals");

    const auto guess_start = std::chrono::high_resolution_clock::now();
    cout << "Forming SAD initial guess" << endl;
    Matrix D = compute_sad_guess(atoms, obs, ecp);
    const std::chrono::duration<double> guess_time =
        std::chrono::high_resolution_clock::now() - guess_start;
    cout << "SAD initial guess complete (" << guess_time.count() << " s)" << endl;

    Matrix C;
    Matrix C_occ;
    Eigen::VectorXd evals;

    // pre-compute data for Schwarz bounds
    auto K = compute_schwarz_ints<>(obs);


    /*** =========================== ***/
    /***          SCF loop           ***/
    /*** =========================== ***/

    const auto maxiter = 100;
    const auto conv = 1e-9;
    auto iter = 0;
    auto rms_error = 1.0;
    auto ediff_rel = 0.0;
    auto ehf = 0.0;
    auto n2 = D.cols() * D.rows();
    libint2::DIIS<Matrix> diis(3);  // start DIIS on second iteration

    // prepare for incremental Fock build ...
    Matrix D_diff = D;
    Matrix F = H;
    bool reset_incremental_fock_formation = false;
    bool incremental_Fbuild_started = false;
    double start_incremental_F_threshold = 1e-5;
    double next_reset_threshold = 0.0;
    size_t last_reset_iteration = 0;
    // ... unless doing DF, then use MO coefficients, hence not "incremental"
    if (do_density_fitting) start_incremental_F_threshold = 0.0;

    do {
      const auto tstart = std::chrono::high_resolution_clock::now();
      ++iter;

      // Last iteration's energy and density
      auto ehf_last = ehf;
      Matrix D_last = D;

      if (not incremental_Fbuild_started &&
          rms_error < start_incremental_F_threshold) {
        incremental_Fbuild_started = true;
        reset_incremental_fock_formation = false;
        last_reset_iteration = iter - 1;
        next_reset_threshold = rms_error / 1e1;
        std::cout << "== started incremental fock build" << std::endl;
      }
      if (reset_incremental_fock_formation || not incremental_Fbuild_started) {
        F = H;
        D_diff = D;
      }
      if (reset_incremental_fock_formation && incremental_Fbuild_started) {
        reset_incremental_fock_formation = false;
        last_reset_iteration = iter;
        next_reset_threshold = rms_error / 1e1;
        std::cout << "== reset incremental fock build" << std::endl;
      }

      // build a new Fock matrix
      if (not do_density_fitting) {
        // totally empirical precision variation, involves the condition number
        const auto precision_F = std::min(
            std::min(1e-3 / XtX_condition_number, 1e-7),
            std::max(rms_error / 1e4, std::numeric_limits<double>::epsilon()));
        F += compute_2body_fock(obs, D_diff, obs_shellpairs,
                                obs_shellpair_data, precision_F, K);
      }

      // compute HF energy with the non-extrapolated Fock matrix
      ehf = D.cwiseProduct(H + F).sum();
      ediff_rel = std::abs((ehf - ehf_last) / ehf);

      // compute SCF error
      Matrix FD_comm = F * D * S - S * D * F;
      rms_error = FD_comm.norm() / n2;
      if (rms_error < next_reset_threshold || iter - last_reset_iteration >= 8)
        reset_incremental_fock_formation = true;

      // DIIS extrapolate F
      Matrix F_diis = F;  // extrapolated F cannot be used in incremental Fock
                          // build; only used to produce the density
                          // make a copy of the unextrapolated matrix
      diis.extrapolate(F_diis, FD_comm);

      // solve F C = e S C by (conditioned) transformation to F' C' = e C',
      // where
      // F' = X.transpose() . F . X; the original C is obtained as C = X . C'
      Eigen::SelfAdjointEigenSolver<Matrix> eig_solver(X.transpose() * F_diis *
                                                       X);
      evals = eig_solver.eigenvalues();
      C = X * eig_solver.eigenvectors();

      // compute density, D = C(occ) . C(occ)T
      C_occ = C.leftCols(ndocc);
      D = C_occ * C_occ.transpose();
      D_diff = D - D_last;

      const auto tstop = std::chrono::high_resolution_clock::now();
      const std::chrono::duration<double> time_elapsed = tstop - tstart;

      if (iter == 1)
        std::cout << "\n\nIter         E(HF)                 D(E)/E         "
                     "RMS([F,D])/nn       Time(s)\n";
      printf(" %02d %20.12f %20.12e %20.12e %10.5lf\n", iter, ehf + enuc,
             ediff_rel, rms_error, time_elapsed.count());

    } while (((ediff_rel > conv) || (rms_error > conv)) && (iter < maxiter));

    printf("** Hartree-Fock energy = %20.12f\n\n\n", ehf + enuc);
    printf("*******************************************************\n");

    const int n_active_occ = ndocc - n_frozen;
    const auto n_virt = C.cols() - ndocc;
    const char* mp2_skip_reason = nullptr;
    if (n_active_occ == 0)
      mp2_skip_reason = "no active occupied orbitals";
    else if (n_virt == 0)
      mp2_skip_reason = "no virtual orbitals";

    if (mp2_skip_reason)
      cout << "** MP2 skipped: " << mp2_skip_reason << endl;
    else
      printf("**Start MP2 calculation\n");
    cout << "** MP2 mode = " << (frozen_core ? "Frozen core" : "Full") << '\n'
         << "** Frozen occupied orbitals = " << n_frozen << '\n'
         << "** Correlated occupied orbitals = " << n_active_occ << endl;

    C_occ = C.middleCols(n_frozen, n_active_occ);
    const Matrix C_virt = C.rightCols(n_virt);
    const Eigen::VectorXd mp2_evals = evals.tail(n_active_occ + n_virt);
    Matrix mp2_density;

    const auto tstart = std::chrono::high_resolution_clock::now();
    const double emp2 = cal_mp2_batch(obs, C_occ, C_virt, mp2_evals, 80,
                                     export_natural_orbitals ? &mp2_density : nullptr,
                                     &K);
    const auto tstop = std::chrono::high_resolution_clock::now();
    const std::chrono::duration<double> time_elapsed = tstop - tstart;
    
    printf("** MP2 correction energy = %20.12f\n", emp2);
    printf("** Total energy = %20.12f\n", ehf + enuc + emp2);
    if (!mp2_skip_reason)
      printf("** The MP2 computation completed in %10.5lf seconds.\n",
             time_elapsed.count());

    // try dumping orbs to a molden file
    try {
      Eigen::VectorXd occs(C.cols());
      occs.setZero();
      for (size_t o = 0; o != ndocc; ++o) occs[o] = 2.0;

      libint2::molden::Export xport(atoms, obs, C, occs, evals);
      const auto molden_file_name = "hf.molden";
      std::ofstream molden_file(molden_file_name);
      write_molden_orbitals(molden_file, xport, ecp.core_electrons);
      std::cout << "wrote HF orbitals to " << molden_file_name << std::endl;
    } catch (std::logic_error& e) {
      if (std::strstr(e.what(), "molden::Export") == nullptr) throw e;
    }

    if (export_natural_orbitals) {
      if (mp2_skip_reason) {
        cerr << "Cannot export MP2 natural orbitals: MP2 was skipped ("
             << mp2_skip_reason << ")." << endl;
        libint2::finalize();
        return 1;
      }
      const auto molden_file_name = "mp2-no.molden";
      write_mp2_natural_orbitals(molden_file_name, atoms, obs, C, n_frozen,
                                 mp2_density, ecp.core_electrons);
      cout << "wrote MP2 natural orbitals to " << molden_file_name << endl;
    }

    libint2::finalize();  // done with libint

  }  // end of try block; if any exceptions occurred, report them and exit
     // cleanly

  catch (const char* ex) {
    cerr << "caught exception: " << ex << endl;
    return 1;
  } catch (std::string& ex) {
    cerr << "caught exception: " << ex << endl;
    return 1;
  } catch (std::exception& ex) {
    cerr << ex.what() << endl;
    return 1;
  } catch (...) {
    cerr << "caught unknown exception\n";
    return 1;
  }

  return 0;
}
