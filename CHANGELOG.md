# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- `tools/install_stopt.sh` builds StOpt in MSYS2 too, without MPI, which
  the Boost of MSYS2 does not have, and the makefiles then build
  SDDPBlock without `USE_MPI` (since SMS++ 0.9.0)

- `intAcceptStop` of `SDDPSolver`: with 1, a backward pass takes the cut of
  a problem of a stage whose Solver has stopped at its limit on the
  iterations or on the time (kStopIter, kStopTime), if the BendersBFunction
  has a diagonal linearization and the bound its constant is made of is
  finite, in place of ending compute() with an exception; such a cut is
  valid when the bound and the dual solution describe the same dual point,
  as a CDASolver ensures after these two returns. Each one is written on
  the log and counted by `get_number_accepted_stops()`; 0, the default,
  keeps the exception, and the forward passes are unchanged

- `tools/install_stopt.sh`, which builds StOpt at its release 7.1 (that of
  the recipes of SMS++, `--version` another one) under `$HOME/StOpt` by
  default, in place of the code of `INSTALL.sh` of the umbrella, which calls
  it: the same options of CMake and, with `--system` or on macOS, the same
  packages, with the contract of the installers of the modules of SMS++
  (`--prefix`, `--version`, `--jobs`, `--system`, `--env-file`, the
  set-aside of a new clone whose build fails, exit 3 out of Linux and
  macOS); `tools/install_stopt.ps1` exits with 3, since on Windows StOpt
  comes from vcpkg

- `SDDPSolver` with `intCutsOnChange` 1 moves the cuts after a change of
  the scenarios, with `SDDPBlock::shift_cuts()`, by an amount that keeps
  them valid for the new data, rather than removing them (2, the default)
  or keeping them (0): under the assumption that a change of a random datum
  moves the value of a stage by at most `vdblScenarioLipschitz` per unit,
  the cost-to-go function of stage t + 1 decreases by at most the sum over
  the stages after t of the mean (or, when the backward pass does not weigh
  the scenarios equally, the largest) change of the value of a stage, as
  proven in the documentation of `SDDPSolver`, so that the next `compute()`
  starts from the old cuts and its lower bounds are valid;
  `get_cuts_shift()` gives what has been done

### Changed

- the helpers of the toolchains of `tools/install_*.sh` (`.ps1`) read the
  columns `license` and `users` of `packages.tsv`, the same as in the
  installers of the other modules and in `INSTALL.sh` (`INSTALL.ps1`)

- `tools/install_stopt.ps1` installs the runtime of Microsoft MPI (MS-MPI),
  by which SDDPBlock runs in parallel, at the version of the port `msmpi`
  of vcpkg, in place of `INSTALL.ps1` of the umbrella, which calls it;
  StOpt itself still comes from the feature `stopt` of vcpkg

- `SDDPSimulationSolver::compute()`, with the `SDDPGreedySolver` and the
  `SDDPSolver` it runs, lends the identity, and gives it back, by
  `Solver::LentId` rather than by a guard of its own

- the active lock on the queue of the `Modification` is taken by the
  `FlagLock` of SMS++, which does the same, rather than by a private copy of
  it (`ModLock`)

- `tools/install_stopt.sh` and `.ps1` take `--toolchain` (`-Toolchain`),
  the toolchain of `toolchains.tsv` of the umbrella that `INSTALL.sh` and
  `INSTALL.ps1` give them (by default the one of the system): StOpt is
  built with its compiler, and the libraries it looks for (`zlib`,
  `libbz2` and `boost-mpi` of `packages.tsv` of the umbrella) are installed
  by its package manager, in place of the calls to apt and Homebrew of the
  script; `.ps1` refuses an argument that is none of its parameters, which
  it took by position

- `tools/install_stopt.sh` takes the latest release of StOpt at run time, and
  the fallback of its record of `deps.tsv` of the umbrella when the latest
  cannot be read, in place of the version written in it

- breaking: the weight of the Variable of a `Block` is renamed its
  constraints weight [see `Block::set_constraints_weight()`], with no alias
  for the old names: `SDDPSolver`, `SDDPGreedySolver`
  and `SDDPSimulationSolver` say that they apply it by
  `handles_constraints_weight()`

- the documentation of `SDDPSolver` says what the method is and where it
  comes from (Pereira and Pinto 1991, Birge 1985, Shapiro 2011, Philpott
  and Guan 2008, StOpt), what the three work files of StOpt hold, what the
  mesh of `vintMeshDiscretization` does to the cuts, and which Solvers
  `intForwardSolverIndex` and `intBackwardSolverIndex` select; the lists of
  the defaults name every parameter; that of `SDDPBlock` says that the cuts
  of a relaxed integer stage are not those of SDDiP (Zou, Ahmed and Sun
  2019); that of `ParallelSDDPSolver` says that its threads are those of
  OpenMP, with no parameter of the Solver

- the documentation of `SDDPSolver` says what moving the cuts after a
  change of the scenarios (`intCutsOnChange` 1) costs, i.e., that the
  amount, read from constants valid for every state, is far larger than the
  actual change when those constants are deficit costs, and how it relates
  to the exact update of the cut sharing of Infanger and Morton

- the documentation of `SDDPBlock::deserialize()` says that the dimension
  `NumSubBlocksPerStage` of the file overrides the value given beforehand
  by `set_num_sub_blocks_per_stage()`, as the `-n` of `sddp_solver`

- the makefiles give the shared library of the module by default, a DLL on
  Windows, as CMake does, and its objects with `SMSppSTATIC` [see
  `lib/makefile-shared` of SMS++]

- the library is kept in whoever links it by a source that calls its
  `SMSpp_force_load_` function, the tests and the tools take the static
  libraries whole by the `WHOLE_ARCHIVE` feature of CMake and copy the DLLs
  next to them only where there are any, and the installed run-time path is
  the one of `smspp_install_rpath()`, with no test on the system or on the
  compiler [see `SMSppModule.cmake` of SMS++]; CMake 3.24 or later is needed

### Fixed

- the state that a forward pass of `SDDPSolver` hands to the next stage has
  each integer state `Variable` within 1e-5 of an integer at that integer
  [see `get_solution()`]: the `Solver` of the stage gives it integer up to
  its tolerance, and a binary state 1e-6 away from 0 or 1 gave the next
  stage of SDDiP a Lagrangian dual of the copy with no finite value and
  steep cuts, which kept the forward value above the backward one until
  `intMaxIter` (`batch-sddp` of `tests/PlanningBlock`, the gripper in 5
  stages)

- `SDDPSolver::get_ComputeConfig()`, and so that of `ParallelSDDPSolver`,
  also returns the extra Configuration, as `SDDPGreedySolver` does: the
  vector of the BlockConfig and of the BlockSolverConfig of the inner
  Blocks and of the Configuration of `get_var_solution()` and
  `get_dual_solution()` of their Solver, which `set_ComputeConfig()` reads
  and were lost when the ComputeConfig was asked back; the unit test in
  `test/` checks it

- `tools/install_stopt.ps1` stops when `choco install` fails,
  in place of going on without the package

- `SDDPSimulationSolver::compute()` `lock()`s the `SDDPBlock` by a
  `BlockLock`, unless its identity owns it already, as `Block.h` asks of a
  `Solver` that changes its `Block`, during the training, which changes the cuts, and until its
  image is taken, the scenarios being simulated on copies made out of the
  image; the `SDDPSolver` and the `SDDPGreedySolver`, which have its
  identity lent meanwhile, therefore find it owned, and it returns
  `kBlockLocked` if the `SDDPBlock` cannot be locked

- `compute()` of `SDDPSolver`, and so of `ParallelSDDPSolver`, of
  `SDDPGreedySolver` and of `SDDPSimulationSolver` holds the mutex of the
  Solver, as the other Solver of SMS++ do, so that two calls from different
  threads run one after the other instead of together on the same state;
  the threads of the passes of `ParallelSDDPSolver` do not take it

- The files of the random cuts, of the `State` of `SDDPSolver` and of the
  cuts that `SDDPGreedySolver` loads are read and written under the
  `NcLock` of SMS++, since the `SDDPBlock` copies of
  `SDDPSimulationSolver`, and other `Solver` in other threads, may read or
  write netCDF at the same time

- `SDDPGreedySolver::set_ComputeConfig()` deletes the Configurations for
  `get_var_solution()` and `get_dual_solution()` of the inner Solver before
  cloning the new ones, as `SDDPSolver` does, which leaked the previous ones
  at every call; the message of its exception on the second element of the
  extra Configuration names `SDDPGreedySolver`, not `SDDGreedyPSolver`

- `ParallelSDDPSolver`: a thread that finds no sub-Block available waits on
  a condition variable that `unlock()` notifies, while it polled the
  sub-Blocks with a `std::this_thread::sleep_for()` of zero seconds, i.e.,
  it spun on a core for as long as the other threads held them; `lock()`,
  `unlock()` and `is_scenario_set()` work under one `std::mutex` in place of
  the critical section of OpenMP

- `SDDPSolver::compute()` and `SDDPGreedySolver::compute()` give the lock
  of the `SDDPBlock` back also when they throw (say, on cuts of the wrong
  size), which left it locked forever (by the `BlockLock` of SMS++)

- `SDDPBlock::set_scenario()` throws `std::runtime_error`, with the scenario,
  the stage and the message of the exception of `set_data()`, instead of
  ending the process with `std::exit( EXIT_FAILURE )`, so that the caller
  can handle it

- `ParallelSDDPSolver` reads in `is_scenario_set()` the scenario set in a
  sub-Block inside the same critical section where `lock()` resizes and
  `unlock()` writes it, while the read outside it was a data race with the
  other threads

- `SDDPSolver::process_outstanding_Modification()` and that of
  `SDDPGreedySolver` take the queue of the `Modification` under `f_mod_lock`
  by a scoped lock and destroy what it held with the lock given back, while
  they cleared it without the lock, racing with `add_Modification()` of
  another thread

- `SDDPBlock::store_random_cut()` reads whether the random cuts are
  initialized from an atomic flag, with acquire and release, while the
  plain `bool` read outside the critical section that initializes them was
  a data race, and a thread could see the flag set before the random cuts

- `SDDPSolver` and `SDDPGreedySolver` keep in view all the `set_par()` and
  `get_*_par()` of their base, by index and by name, which those they
  redefine hid when the class is the static type of the call (e.g.,
  `set_par( "intMaxIter" , 5 )` did not compile); a double given by index to
  a `SDDPGreedySolver`, which only redefines the int version of the scalars,
  was converted to int

- the documentation of `intNStepConv` and `dblAccuracy` of `SDDPSolver`
  gives the two tests that decide the end: StOpt stops the iterations when
  the gap divided by the forward value is at most `dblAccuracy`, or when the
  curves cross, while `compute()` returns `kOK` also when the gap divided
  by the maximum of 1 and the backward value is, hence `dblAccuracy` is an
  absolute accuracy for a backward value below 1; it said that the gap was
  divided by the upper bound only, and that the accuracy was relative

- the documentation of `strDirOUT` of `SDDPSolver` says that it is put as
  it is, with no separator, in front of every file that the Solver writes
  (the work files of StOpt, the outputs and the logs of the sub-Solvers);
  it said only "path where the results are written"

- `SDDPSolver::compute()` throws `std::invalid_argument` when
  `intNbSimulForward`, `intNbSimulBackward` or `intNbSimulCheckForConv` is
  larger than the number of scenarios, among which the simulations are drawn
  without replacement, and so does `ScenarioSimulator` for such a sample,
  which in a build without assertions repeated the scenario 0 in the
  simulations beyond the scenarios; the documentation of these parameters
  says so, and that with fewer backward simulations than the scenarios the
  backward value is no lower bound, while that of `kCurveCross` says when the
  curves cross

- the documentation of `SDDPBlock` and `SDDPSolver` says that the training
  gives the first stage the data of the scenario `intFirstStageScenarioId`
  (0 by default) rather than their expectation, since the first stage is
  deterministic, while a simulation gives each stage the data of its scenario

- `FindStOpt.cmake` looks for the libraries of StOpt and geners first in
  their own directories alone, so that a build of several configurations
  with vcpkg takes the release ones for the release configurations, and the
  debug ones only for Debug.

- `SDDPSimulationSolver` gives the status of a failed scenario with no
  conditional between two enumerations

## [0.9.0] - 2026-11-16

### Added

- `SDDPSolver::get_number_solves()` gives the problems of the stages that
  the last `compute()` has solved in the forward and in the backward passes

### Fixed

- the installed module `smspp.sddpblock` could not be imported, since its
  package gave the interface of the module the target of the library by its
  name in the build tree, which an installed package does not have

- after a change of the scenarios, `SDDPSolver` no longer starts from the
  cuts of the old ones, whose lower bound may be above the new optimal value
  when the change lowers the costs: the new `SDDPBlock::set_scenarios()`
  replaces the scenarios and issues the new `SDDPBlockMod`, which
  `SDDPSolver` keeps apart from the other Modification, and its next
  `compute()` gives the simulators the new scenarios and, as its new
  parameter `intCutsOnChange` says, removes the cuts (2, the default, as
  `SDDPSimulationSolver` does when the data change) or keeps them (0);
  `get_cuts_change()` gives the number of cuts removed

- the configuration, of the module and of one that finds it, no longer
  warns that policies CMP0144 and CMP0167 are not set: Boost is found by its
  own package configuration file, and the upper-case `<PACKAGE>_ROOT` are
  prefixes of `find_package()`

## [0.8.0] - 2026-11-03

### Added

- `SDDPSimulationSolver`, which trains the policy of an `SDDPBlock` with
  the `SDDPSolver` registered with it and simulates it on every scenario,
  each on a copy of the `SDDPBlock`, with the `SDDPGreedySolver` registered
  there, its value being the mean of the costs; after each scenario it calls
  the events `eEverySolution`, `get_solution_Block()` giving the copy that
  holds the solution, and with MPI the cuts of the process of rank 0 are
  given to all the others, so that every process gives the same results.
  It is what an `InvestmentFunction` whose inner Block is an `SDDPBlock`
  used to do by itself

- the makefiles build the C++20 module `smspp.sddpblock` when `SMSppMOD` is
  not empty (e.g., `make SMSppMOD=1`), with clang++ 16 or later [see
  `lib/makefile-mod` of SMS++]

- `SDDPGreedySolver::get_ComputeConfig()` also returns the extra
  Configuration, i.e., the BlockConfig and the BlockSolverConfig of the inner
  Blocks and the Configuration of their solutions, so that another
  SDDPGreedySolver given it configures the stages in the same way

- the C++20 module `smspp.sddpblock` (`src/SDDPBlock.cppm`), which exports
  every name that the headers declare at namespace scope and re-exports
  `smspp.stochasticblock`, so that a source file can write `import
  smspp.sddpblock;` in place of the `#include` of the headers; it is built
  with the CMake option `SMSpp_BUILD_MODULE`, as the target
  `SMS++::SDDPBlock_module`

### Changed

- `set_scenario()` gives the StochasticBlock of the stage the span of the
  sub-scenario of that stage, so that a DataMapping going past its end is
  refused rather than reading the next stage

- the README leaves the channels that distribute SMS++ to the
  installation guide of the wiki (Installing-SMS++), keeping the names
  of the packages of the module

- `SDDPSolver` and `SDDPGreedySolver` accept the weights of the Objective
  and of the Variable of the Block of the stages, and their changes
  (`handles_weight_change()`, `handles_variable_weight()`): the problems of
  the stages are solved by their own Solver, which apply the weights, and
  are read as they are at each `compute()`

- the pipeline builds the module also with its makefiles, after CMake, and
  runs on a change of the makefiles too [see `ci/makefile` of the umbrella]

- `SMSpp_BUILD_MODULE` no longer stops the configuration when the C++20
  module cannot be built, i.e., with a CMake older than 3.28, a generator
  other than Ninja or Visual Studio, a compiler other than Clang 16 (with
  `clang-scan-deps`) or MSVC 19.34, or a module it imports that is not
  there: the option is turned off with a warning that says why, and the
  build goes on with the headers [see `cmake/CheckModule.cmake` of SMS++]

- the function given to `SDDPGreedySolver::set_callback()` also receives the
  SDDPBlock being simulated, so that the same function serves the
  SDDPGreedySolver of a copy of it; `get_callback()` and `get_end_callback()`
  return the functions given

### Fixed

- the makefiles take the options of OpenMP from `extlib/makefile-libOpenMP`
  of the umbrella instead of `-fopenmp`, which the clang++ of Xcode does not
  take on macOS

- with the compilers of MinGW (MSYS2) the target asks whoever links it
  for the symbol that forces the module in, as with MSVC and on macOS:
  the linker imports a DLL only for the symbols asked for, so that a
  program that used none had the module left out and its classes
  missing from the factory

- `cmake/FindStOpt.cmake` keeps the version of a found library in the cache,
  with the include directory it is read from, and reads it again when that
  directory changes: a configure that took the paths from the cache left
  `StOpt_VERSION` empty

- `cmake/FindStOpt.cmake` drops the cached paths of StOpt and geners when one
  of them does not exist any more (e.g., in a build directory configured once
  outside and once inside a container, or after an upgrade), so that all of
  them are searched again; the stale include directory was kept, since
  `find_path()` does not search a cached one again, and the configuration
  stopped on reading the version from a header that is not there

- `SDDPGreedySolver.h` includes `CDASolver.h`, `BendersBFunction.h` and
  `BendersBlock.h`, which it uses, and so compiles on its own and not only
  after `SDDPGreedySolver.cpp` has included them

- an `SDDPGreedySolver` that leaves its SDDPBlock takes away the Solver it
  has registered to the inner Blocks of the stages

## [0.7.0] - 2026-10-09

### Added

- `SDDPGreedySolver::set_end_callback()`, a function that `compute()` calls at
  the end of the simulation, e.g., to restore the data that the callback has
  changed

- the fourth element of the vector that the extra Configuration of
  `SDDPSolver` can be, as for `SDDPGreedySolver`: the Configuration of
  `get_dual_solution()` of the Solver of the inner Block of each stage,
  which the `BendersBFunction` of the stage is given as its
  `get_dual_solution` and `get_dual_solution_partial` Configurations and
  passes on when it computes or stores a linearization, so that only the
  part of the dual solution that the `BendersBFunction` needs is written; a
  vector of 2 or 3 elements is read as before, and the whole dual solution
  is written

### Changed

- the documentation of `SDDPBlock` derives the convexity of the value
  functions, relates the random cuts and the cuts that depend on the random
  data of the previous stage to the model of the cuts, states the terminal
  function with a global bound only, and describes the scenario pool in the
  present; the error messages of `deserialize()` name the two sources of
  the scenarios

- whoever links the module keeps it: the classes of a module register
  themselves in the factory from a static initialiser, and a linker that
  drops what looks unused takes the registration away with it, so the target
  now tells whoever links it to keep the symbol that forces the module in,
  and on ELF, where naming the symbol is not enough, the library as a whole

### Fixed

- on macOS a program linking the module lost the classes the module
  registers in the factories when the linker dropped the library, as it
  does under `-dead_strip_dylibs`, which conda sets: the target now asks the
  linker for the symbol that forces the module in (`-u`), which ld64,
  unlike the ELF linker, counts as a use of the library

- the header includes the `Solution` it derives from, which it was getting by
  chance from another header and would have stopped getting the day that one
  stopped including it

- the documentation of `SDDPBlock` counts one `PolyhedralFunction` per stage,
  the last one being the terminal value function, which is zero only when no
  last-stage cut is given, and it states the Bellman recursion, the state,
  the cuts and the sign of their coefficients, the random data and the
  initial conditions that are not in the state

## [0.6.1] - 2026-09-13

### Fixed

- `FindStOpt` looks for the library in lowercase too, as a distribution
  packaging StOpt names it

## [0.6.0] - 2026-09-12

### Changed

- `CutProcessing` is gone: removing the redundant rows of a
  `PolyhedralFunction` is done by the `PolyhedralFunctionBlock` that owns it,
  through `PolyhedralFunctionBlock::remove_redundant_rows()`

- the scenario tree of a MultiStageScenarioGenerator is walked through its
  View only, the pool being sized and rewound by `root_view()` and `descend()`

- the version of the module is the git tag of its repository, or the
  VERSION.txt of a release tarball, and the shared library carries it: its
  SONAME is major.minor while the major is 0, and it is installed with an
  RPATH relative to itself, so that an installed tree keeps working wherever
  it is moved

### Fixed

- the cuts of an all-zero last stage were sized on the wrong number of
  Variable in SDDPSolver, and a constant future cost with no Variable at all
  is handled through the bound

- `serialize()` writes the AbstractPath in a sub-group of their own, so that
  what it writes is read back

- SDDPGreedySolver un-configures the inner Block of each stage with the clone
  that configured it

- the package configuration file finds OpenMP, MPI and StOpt, which the
  library links

## [0.5.4] - 2025-12-12

### Added

- SDDPSolver parameters to better control outputs

- parameter to set the seed of the forward simulator

### Changed

- adapted to new standard organization of makefiles

- parameter in set\_ComputeConfig() is now const

- made USE_MPI public

### Fixed

- corrected dysfunctional makefile-s and -c

## [0.5.3] - 2024-02-29

### Changed

- adapted to new CMake / makefile organisation

## [0.5.2] - 2023-05-17

### Added

- Handle eEverykIteration events in SDDPSolver.

### Fixed

- Windows compilation issues.

## [0.5.1] - 2022-07-01

### Added

- SDDPGreedySolver::set\_ComputeConfig()

- Load cuts from file

- Allow scenarios to be randomly chosen in SDDPGreedySolver

- Multiple parameters to SDDPGreedySolver

### Changed

- Update interface with StOpt

- SDDPGreedySolver becomes a CDASolver

- Output of SDDPSolver and SDDPGreedySolver

- Define the sense of the "Objective" of the SDDPBlock

## [0.5.0] - 2021-12-08

### Added

- Multiple parameters to SDDPSolver and SDDPGreedySolver

- Support for multiple sub-Blocks per stage in SDDPBlock

- ParallelSDDPSolver

- SDDPSolverState

- SDDPSolver::set_ComputeConfig()

- Handling Configuration for get\_var\_solution()

- Storage of random cuts

### Changed

- Cuts provided by StOpt are added incrementally

### Fixed

- Objective value of subproblem in SDDPGreedySolver

- Bug in oneStepForward() regarding the simulation id

## [0.4.0] - 2021-05-02

### Added

- Inner Blocks of SDDPBlock can be configured by SDDPSolver and
  SDDPGreedySolver

- Implementation of SDDPSolver

## [0.3.0] - 2020-09-16

### Added

- SDDPGreedySolver

## [0.2.0] - 2020-03-06

### Added

- Serialization

## [0.1.0] - 2020-01-09

### Added

- First test release

[Unreleased]: https://gitlab.com/smspp/sddpblock/-/compare/0.9.0...develop
[0.9.0]: https://gitlab.com/smspp/sddpblock/-/compare/0.8.0...0.9.0
[0.8.0]: https://gitlab.com/smspp/sddpblock/-/compare/0.7.0...0.8.0
[0.7.0]: https://gitlab.com/smspp/sddpblock/-/compare/0.6.1...0.7.0
[0.6.1]: https://gitlab.com/smspp/sddpblock/-/compare/0.6.0...0.6.1
[0.6.0]: https://gitlab.com/smspp/sddpblock/-/compare/0.5.4...0.6.0
[0.5.4]: https://gitlab.com/smspp/sddpblock/-/compare/0.5.3...0.5.4
[0.5.3]: https://gitlab.com/smspp/sddpblock/-/compare/0.5.2...0.5.3
[0.5.2]: https://gitlab.com/smspp/sddpblock/-/compare/0.5.1...0.5.2
[0.5.1]: https://gitlab.com/smspp/sddpblock/-/compare/0.5.0...0.5.1
[0.5.0]: https://gitlab.com/smspp/sddpblock/-/compare/0.4.0...0.5.0
[0.4.0]: https://gitlab.com/smspp/sddpblock/-/compare/0.3.0...0.4.0
[0.3.0]: https://gitlab.com/smspp/sddpblock/-/compare/0.2.0...0.3.0
[0.2.0]: https://gitlab.com/smspp/sddpblock/-/compare/0.1.0...0.2.0
[0.1.0]: https://gitlab.com/smspp/sddpblock/-/tags/0.1.0
