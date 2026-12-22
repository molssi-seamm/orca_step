=======
History
=======
2026.12.22 -- TCP_NODELAY for the MDI engine
    * The ORCA MDI engine sets TCP_NODELAY on its connection to SEAMM. MDI writes each
      message as a header and then a body, so on Linux every command and its reply
      waited ~82 ms for delayed acknowledgements; with seamm-mdi 2026.12.22 setting it
      on the driver's end, a round trip takes 0.04 ms. SEAMM_MDI_NODELAY=0 turns it
      off.

2026.12.17.1 -- Bugfix: 'Previous wavefunction' from an earlier ORCA step
    * 'Previous wavefunction' found only the orbitals of an earlier sub-step of
      the same ORCA step. In the first sub-step of a later ORCA step it found
      nothing and stopped with an error. It now also looks through the steps
      before the ORCA step, searching an earlier ORCA step from its last sub-step
      back.

2026.12.17 -- Bugfix: 'Previous wavefunction' and 'Specified orbitals' guesses
    * An initial guess of 'Previous wavefunction' or 'Specified orbitals' always failed
      with "No orbitals were found in the gbw file". The starting orbitals were given
      to ORCA as 'orca.gbw', the run's own orbital file, which ORCA's guess program
      writes before it reads the starting orbitals. They are now staged as
      'seamm_guess.gbw'.

2026.12.4 -- Bugfix: a dispersion correction in the extra keywords is part of the label
    * A functional given with its dispersion correction in the extra keywords (PBE0
      with "D4") was labelled with the functional alone (DFT@PBE0/def2-TZVPP), so its
      results were stored under a level of theory without the correction. They are
      now labelled as the Model Chemistry labels the same calculation
      (DFT@PBE0-D4/def2-TZVPP); "D3" is ORCA's D3BJ. A functional that has its own
      dispersion (wB97X-D3, wB97X-V, revDSD-PBEP86-D4/2021) keeps its name. The
      settings fingerprints, taken from the input, are unchanged.

2026.11.26 -- The MDI engine keeps a reference guess and can tighten its SCF
    * The ORCA MDI engine answers SAVE_GUESS (keep the last SCF's orbitals) and
      RESTORE_GUESS (start the next SCF from them), so the points of a finite
      difference no longer start each from the previous point's orbitals. That chain
      made the warm-engine Hessian of 4-hydroxy-TEMPO depend on the order of its
      points (SEAMM job 6074).
    * TIGHT_SCF / NORMAL_SCF switch the engine to VeryTightSCF and exact exchange for
      finite differences, as precision="tight" gives a batch calculation, and back.

2026.11.25.1 -- <S**2> of every open-shell separate calculation
    * The results of a separate calculation (a task) now carry <S**2> and its ideal value
      S(S+1) for any open-shell SCF, as the MDI engine's ``<SPIN`` gives them. Before,
      <S**2> was kept only with the parts of a correlated energy, so a DFT run had none.

2026.11.25 -- Bugfix: the MDI engine no longer leaves one run's files for the next
    * Before each ORCA run (energy and gradient, or analytic Hessian) the warm MDI
      engine now removes what the previous run left in its work directory, keeping
      only ``orca.gbw``, from which ORCA takes the SCF guess. An analytic Hessian run
      after a gradient in the same directory found the gradient's old density
      container ("WARNING: Old DensityContainer found on disk!"), and for
      4-hydroxy-TEMPO at r2SCAN-3c gave a Hessian with eigenvalues of -3e7 cm^-1.

2026.11.23.2 -- The MDI engine reports <S**2>
    * The ORCA MDI engine answers a new custom command, ``<SPIN``, with <S**2> of its
      last energy and gradient and the ideal value S(S+1), read from ORCA's output
      (NaN for a closed-shell calculation). Drivers such as the Thermochemistry step's
      CBH approach can then store the spin contamination of open-shell species,
      although the engine's output stays where it runs.

2026.11.23.1 --Bugfix: an optimization that did not converge passed silently
    * When ORCA reported that a geometry optimization did not converge, the step
      printed a warning that did not reach job.out from inside a Loop, and kept the
      last geometry, so a production set could contain unconverged structures. The
      warning now goes to job.out, and a new control, **If not converged**, can
      instead stop the step with an error before anything is stored (*fail the
      step*), so a Loop counts the iteration as failed.
    * The results can store whether the optimization converged and how many cycles
      it took, as the properties ``optimization converged`` and ``optimization
      cycles``.

2026.11.23 --Bugfix: flowchart variables in the extra keywords and extra blocks
    * The extra ORCA blocks wrote a variable such as ``$Fz`` from a loop into the
      input as it was, and ORCA failed in every iteration. Both free-text fields now
      expand flowchart variables with SEAMM's ``${...}``, as any text does, e.g.
      ``EField 0, 0, ${Fz}``; a variable with units is written as a number with
      ``${Fz.m_as("hartree/(e*bohr)")}``. ``$${`` writes a literal ``${``.
    * A bare ``$name`` (other than ORCA's ``$new_job``), or ``${name}`` of a variable
      with units, now stops the step before ORCA runs, with a message that suggests
      the right form. Requires seamm 2026.11.23.

2026.11.13 --Bugfix: correlated energies of small species on several cores
    * ORCA's coupled-cluster module refuses to run on more processes than there are
      correlated electron pairs, so CCSD(T) and CCSD(T)-F12 failed for H2 (one pair)
      and other small species given several cores, e.g. in the Thermochemistry
      step's 'high' preset. Such a calculation now runs on at most as many processes
      as it has pairs.

2026.11.12.3 -- Bugfix: correlated energies of one-electron systems
    * Correlated model chemistries (MP2, CCSD(T) and their F12 and DLPNO forms) failed
      for a system with one electron, such as the hydrogen atom, because ORCA's
      correlation modules refuse it. Such a calculation now runs as HF in the same
      basis and Hamiltonian; its correlation energy is zero, and its energy parts are
      the HF energy alone. The CABS singles correction of an F12 method is not
      included, since ORCA cannot compute it for one electron.
    * In a system with more electrons, a frozen core that leaves fewer than two
      correlated is refused before the calculation runs.

2026.11.12.2 -- Quasi-restricted orbitals for open-shell model chemistries
    * An open-shell correlated calculation run through a model chemistry can be told
      its reference: ORCA's default (UHF) or quasi-restricted orbitals (QRO). QRO is
      written only for open-shell systems, so closed-shell calculations and their
      fingerprints are unchanged, and after the run the reference ORCA used is
      checked. Composite recipes use it for open-shell species.

2026.11.12.1 -- Frozen cores and scalar-relativistic Hamiltonians for model chemistries
    * A model-chemistry calculation can be given its frozen core (a number of frozen
      orbitals per element, all electrons, or ORCA's default), a scalar-relativistic
      Hamiltonian (DKH2 or X2C) with the nucleus model stated explicitly, and a
      decontracted orbital basis. Only frozen-core counts that differ from ORCA's
      own defaults are written, so asking for the default leaves the calculation,
      and its fingerprint, unchanged.
    * After each calculation the number of frozen orbitals ORCA used is checked
      against the count asked for, and a mismatch fails the calculation.
    * ORCA 6.1.1 reads ``NewNCore Hf`` as hydrogen, so the step writes atomic
      numbers; the documentation warns about this.
    * The model chemistries say what settings they can take, for composite recipes
      to check.

2026.11.12 -- The parts of correlated energies
    * Correlated calculations run through a model chemistry (MP2, RI-MP2, CCSD(T),
      DLPNO-CCSD(T) and their F12 forms) also return the parts of their energy: the
      HF energy, the F12 CABS singles, the correlation energies and the triples,
      with the reference (RHF, UHF or quasi-restricted orbitals), the number of
      frozen-core orbitals, the T1 diagnostic and <S**2>. The parts must add up to
      ORCA's final energy within 2e-9 E_h, or none are returned.
    * Composite recipes use them, for example to extrapolate the correlation energy
      separately, and the Thermochemistry step keeps them in its fragment store.

2026.11.11.1 -- CCSD(T)-F12 as model chemistries
    * Canonical CCSD(T)-F12D/RI and DLPNO-CCSD(T)-F12D (TightPNO, TCutPNO 1e-8) are
      offered as model chemistries with cc-pVTZ-F12, the basis they were validated
      with: ``ORCA:QC@CCSD(T)-F12D_RI/cc-pVTZ-F12`` and
      ``ORCA:QC@DLPNO-CCSD(T)-F12D(TightPNO,TCutPNO=1e-8)/cc-pVTZ-F12``. They run
      with the matching CABS, the cc-pVQZ/C fitting basis and tight SCF, as the
      Energy sub-step runs F12, and are what the Thermochemistry step's ``high``
      preset uses.
    * Model-chemistry calculations of the double hybrids' DLPNO variants are still
      refused for open-shell structures; other methods with extra input blocks no
      longer are.

2026.11.11 -- The fingerprints of a calculation, predicted before it runs
    * ``ORCAStep.expected_fingerprints`` (and ``orca_step.batch.expected_fingerprints``)
      gives the settings fingerprints a calculation of a structure would record,
      without running ORCA: the energy of the Model Chemistry's tasks, or the MDI
      engine's analytic Hessian. ORCA's settings depend on the structure's elements
      (exact exchange, NoCOSX, for atoms and for Na, Mg, Zn, B and P), so the
      Thermochemistry step uses this to look each species up in the fragment store
      with its own fingerprint. Checked against the fingerprints stored by a real
      job.

2026.11.8.3 -- VeryTightSCF for every calculation with an MP2 part
    * Double hybrids and MP2 now run with at least VeryTightSCF for energies too, not
      only for gradients, optimizations and frequencies, on every path (the ORCA step,
      the Model Chemistry's tasks and the MDI engine). The MP2 part is not variational
      in the orbitals, so the SCF's convergence error enters its energy at first
      order: with TightSCF, revDSD-PBEP86 energies of single molecules were off by
      about 0.05-0.1 kJ/mol, an error that does not cancel between the species of a
      reaction or between monomers and clusters. VeryTightSCF costs 2-17 % more.
    * Energies of double hybrids or MP2 computed earlier with TightSCF differ
      slightly from new ones: do not mix the two within one reaction or many-body
      expansion.

2026.11.8.2 -- Calculation records from the batch path
    * An ORCA calculation run as a task (the Model Chemistry's batch path, used by
      the MBE, Energy and Thermochemistry steps) now returns the record of its
      settings with its results, as the ORCA step's own calculations store it: the
      settings fingerprint, which identifies the level of theory independently of the
      cores, memory and geometry, and the fingerprint of the geometry it ran on. A
      step can then store the energy with its level of theory and check that it is
      paired with the right geometry.

2026.11.8.1 -- Exact exchange for finite differences
    * Steps that take finite differences of ORCA's gradients or Hessians and ask for
      tight convergence, such as the Vibrational Analysis step, now also get exact
      exchange (NoCOSX), in the MDI engine and in separate ORCA calculations. COSX
      evaluates the exchange on a grid that moves with the atoms, and its noise in the
      gradients is magnified in the force constants. Functionals without exact
      exchange are unaffected; hybrids and double hybrids are slower. 'RIJCOSX' in the
      extra keywords keeps COSX.

2026.11.8 -- Bugfix: MP2 frequencies no longer ask ORCA for an analytic Hessian
    * ORCA 6 has no analytic Hessian for MP2 or RI-MP2 (AnFreq stops at once with
      "MP2 analytic Hessian calculations are not implemented"), but the ORCA step
      treated them like HF. With the default 'second derivatives', the Frequencies
      step now uses ORCA's numerical Hessian (NumFreq) for MP2 and RI-MP2, and the
      MDI engine no longer offers an analytic Hessian for them, so drivers such as
      the Normal Mode Sampling and Vibrational Analysis steps take finite
      differences of the gradients instead of failing.

2026.11.5 -- Tight convergence on request for finite differences
    * Steps that take finite differences of ORCA's gradients or Hessians, such as the
      new Vibrational Analysis step, can now ask for tight convergence: the MDI engine
      and the separate ORCA calculations then use VeryTightSCF. The engine starts each
      SCF from the previous structure's orbitals, and a loosely converged SCF left
      noise depending on the previous structure (water's anharmonic force constants:
      6.4 cm^-1 of noise with TightSCF tasks, 0.19 with VeryTightSCF).

2026.11.4 -- Fingerprints no longer split by NoCOSX where COSX cannot be used; added MP2-F12
    * The settings fingerprint now leaves out COSX and NoCOSX when ORCA's output shows
      that COSX could not have been used: the SCF has no exact exchange (e.g.
      r2SCAN-3c), or the basis set has no auxiliary Coulomb basis (e.g. cc-pVTZ-F12
      for CCSD(T)-F12, which ORCA runs with exact exchange anyway). NoCOSX, which the
      step adds for atoms and for boron and some other elements, changes nothing
      there, but it gave those species a different fingerprint, so a lookup by
      fingerprint, such as the Thermochemistry step's for CBH fragments, missed them.
    * NoCOSX still counts wherever COSX could be used, e.g. for hybrid functionals
      with def2 basis sets.
    * Fingerprints stored before this release for such calculations differ from the
      new ones.
    * Added the explicitly-correlated methods MP2-F12 and RI-MP2-F12, with the F12
      basis sets and their CABS added automatically, as for the F12 coupled-cluster
      methods. They report the MP2 energy and have numerical gradients; ORCA has no
      relaxed MP2-F12 density, so that choice is not offered for them.

2026.10.30.1 -- Bugfix: 3c composites from the model chemistry ran with the step's basis
    * An Energy, Optimization or Frequencies step using the model chemistry
      ``ORCA:CMP@R2SCAN-3C`` (or another 3c composite) filled in the step's own default
      basis, def2-TZVP, and then stopped with "R2SCAN-3C is a composite method with its
      own basis". A composite now takes no basis from the step, and its level is shown
      and stored without one, ``CMP@R2SCAN-3C``, also when the method is chosen in the
      step itself.

2026.10.30 -- Bugfix: queued ORCA runs ask for their memory; 3c composites as ORCA:CMP@
    * The "3c" composites (r2SCAN-3c, B97-3c, PBEh-3c, B3LYP-3c, wB97X-3c) are now
      composite methods of their own, ``ORCA:CMP@R2SCAN-3C`` etc., with no basis, run by
      their keyword alone. They were offered as functionals with ordinary basis sets,
      e.g. ``ORCA:DFT@R2SCAN-3C/def2-TZVP``, run as ``! R2SCAN-3C def2-TZVP``; ORCA then
      uses that basis instead of the composite's own, so the result was not r2SCAN-3c
      (2.2 mEh off for CH4). A basis other than the composite's own is refused. In the
      Energy dialog they are among the methods, with no basis or auxiliary basis to set.
    * A calculation sent to a queue as its own task, as in a parallel Loop whose
      calculations run as separate tasks, asked only for its cores, so it got the
      queue's default memory: 32 GB on ARC's Owl for a 4-rank CCSD(T)-F12 using 96 GB,
      which was killed. It now asks for the memory that the last ``%maxcore`` in its
      input needs, the same 25 % headroom as the batch calculations, so a ``%maxcore``
      given in the extra blocks is sized for too.

2026.10.28.1 -- Double hybrids with Grimme's D3 correction
    * The double hybrids B2PLYP, B2GP-PLYP, mPW2PLYP and PWPB95 are offered as model
      chemistries with Grimme's D3 dispersion correction: ``<functional>-D3ZERO``
      with the original zero damping, as Gaussian's ``EmpiricalDispersion=GD3`` --
      e.g. ``ORCA:DFT@B2PLYP-D3ZERO/cc-pVTZ``, which runs ``! B2PLYP D3ZERO`` -- and
      ``<functional>-D3BJ`` with Becke-Johnson damping. The Energy step, batch tasks
      and the MDI engine all use them, and the dispersion correction is part of the
      fingerprint of the settings.

2026.10.28 -- Fingerprints of the settings of calculations; standard thermochemistry names
    * The Energy, Optimization and Frequencies sub-steps store, with their results, a
      fingerprint of the settings of the calculation -- ``settings fingerprint``,
      ``element fingerprints`` and ``calculation`` (#ORCA#<model>), and the
      ``frequency`` ones for Frequencies -- so that one can tell whether results on
      different structures, such as the energies of the species of a reaction, come
      from the same kind of calculation. The fingerprint is a hash of the ORCA input
      as it ran, less the cores, memory, files, printing, starting guess, task and
      the structure's geometry, charge and multiplicity; basis sets written per
      element are hashed per element. Only ORCA's major and minor version count.
    * The MDI engine gives the same fingerprints for the same calculation, through
      the new commands ``<FINGERPRINT_LENGTH`` and ``<FINGERPRINT``, and has a new
      option ``--cosx by-element|on|off`` to use one exchange scheme for every
      structure, e.g. all the species of a reaction.
    * Frequencies also stores the zero-point energy and the absolute enthalpy under
      the names the quantum-chemistry steps and the Thermochemistry step share:
      ``ZPE``, ``H`` with its temperature ``T``, and ``H(298.15 K)`` at 298.15 K.
      The older names remain. These, and the total energy, are now always stored
      as properties, whether or not they are selected as results, since other
      steps such as Thermochemistry look for them.
    * Requires seamm 2026.10.28 and seamm-util 2026.10.28.1.

2026.10.24 -- The optimized structure keeps its name
    * The structures that optimizations write are now named '{current name} optimized
      with {model}' by default, keeping the name the structure had, such as a title
      read from an SDF file: 'DMC_cc optimized with DFT@B3LYP/def2-SVP'. Before, every
      structure was named 'optimized', so the titles of several molecules were lost.
      Flowcharts already saved keep their setting, and the previous choice remains in
      the list. Needs seamm 2026.10.24.

2026.10.23.1 -- The auxiliary basis 'explicit'
    * The auxiliary basis 'explicit' -- in the steps and as the 'aux_basis' task
      option -- uses def2/J and, for MP2 and double hybrids, the /C set matching the
      orbital basis: def2-TZVPP/C for def2-TZVPP and def2-TZVPPD, likewise for the
      other def2 and the (aug-)cc-pVnZ bases. A basis without a known /C set is
      refused, asking for the sets to be given.
    * With the default AutoAux, every input and its fingerprint is as before.

2026.10.23 -- Explicit auxiliary basis sets instead of AutoAux
    * For some large or highly charged clusters AutoAux makes the auxiliary basis
      linearly dependent, and ORCA stops at the start ("SHARK not equipped"): a
      104-atom cluster with two Li+ at revDSD/def2-TZVPP did. The auxiliary basis can
      now be given explicitly, e.g. 'def2/J def2-TZVPP/C', in the steps -- the menu
      offers the /C sets for MP2 and double hybrids, and others can be typed -- and,
      for tasks run as a batch (MBE), as the 'aux_basis' option, e.g.
      'aux_basis=def2/J,def2-TZVPP/C'. AutoAux remains the default, and the rest of
      the keywords, such as NoCOSX, are as before.
    * A name that is not an auxiliary basis set, or AutoAux combined with explicit
      sets, is reported when the flowchart is checked, before the job runs.

2026.10.21 -- The wfx file from the relaxed MP2 density
    * For MP2 and double-hybrid methods, the wavefunction (wfx) file for a following
      Atomic Charges step can now hold the relaxed MP2 density, from its natural
      orbitals, instead of the SCF density (for a double hybrid, that of its
      hybrid-DFT part). "Density in the wfx file" chooses; the default is the SCF
      density, as before. The step says which density the file holds, checks that
      orca_2aim used it (writing all the natural orbitals, which Chargemol needs),
      and records it beside the file for the Atomic Charges step.
      It is offered only for these methods, and refused for an open-shell DLPNO
      double hybrid, which has no DLPNO-MP2 density in ORCA 6.1.1.
    * The help for the results and the user guide now say that nothing is stored by
      default, and that storing the energy and gradients adds them to the
      configuration -- three values per atom for the gradients -- and that Write
      Structure then writes them, e.g. as REF_energy and REF_forces in an extxyz file.

2026.10.19.1 -- Bugfix: parallel ORCA used InfiniBand where a module set it
    * A parallel ORCA run is on one node and uses shared memory, not InfiniBand, since
      on a busy node InfiniBand (UCX) fails. With 'installation = modules', loading
      the site's modules replaced those settings: ARC's OpenMPI module sets UCX, and
      ORCA died at start-up on a node where UCX failed ("PML ucx cannot be
      selected"). They are now also set in the command, after the modules are
      loaded.

2026.10.19 -- ORCA tasks use the job's cores when there are few
    * ORCA's model chemistries say that a task can use several cores, so a structure
      evaluated alone in a job, e.g. by the Energy step in a scan, runs with %pal over
      the job's cores rather than on one. Needs seamm-exec 2026.10.19.

2026.10.18 -- Internal: read the output files of tasks from disk
    * seamm-exec 2026.10.18 records where each file a task returns is, not its contents,
      since they can be gigabytes. The ORCA step reads the files it needs with
      ``result.read()``, from disk or the task archive, and requires that version of
      seamm-exec.

2026.10.16.2 -- Saying where the time estimates come from
    * Each ORCA calculation's timing record says whether its estimated time came from
      the model fitted to the timing records or from ORCA's rough formula, and when it
      is the formula the log says why, once per reason (with seamm-exec 2026.10.16.2).
      ``seamm-timing check`` flags the estimates from the formula.

2026.10.16.1 -- Bugfix: estimated times were far too short for revDSD-PBEP86-D4/2021
    * The estimate of how long a calculation will take read the basis set wrongly when
      the method's name contains a '/', as revDSD-PBEP86-D4/2021 does: it took
      "2021/def2-TZVPPD" as the basis, counted far too few basis functions, and
      estimated about an eighth of the real time, so the jobs packed with such
      calculations asked for too little time. The method is now passed with the '/'
      spelled '_', as in the model chemistry (REVDSD-PBEP86-D4_2021), and the basis
      separately.

2026.10.16 -- Bugfix: the time of a calculation was estimated far too long
    * The estimate of how long an ORCA calculation will take, which the task layer uses
      to pack calculations into jobs and set their walltimes, came from a rough formula
      rather than the model fitted to the timing records whenever the model used how
      crowded the structure is (the mean number of atoms within 8 Å). The timing
      records carried it but the estimate did not, so every model fitted since
      2026-10-11 was ignored, and the formula was several times too long (4-11x on Owl,
      2-6x on TinkerCliffs for the MBE fragments). The estimates now come from the
      model: within 0.9-1.7x of the measured times for the MBE fragments, on both
      clusters.

2026.10.13 -- Bugfix: calculations through a model chemistry ran out of memory
    * A calculation run through a model chemistry with given resources (e.g. by the MBE
      step) set ORCA's ``%maxcore`` to all of the memory per core, leaving nothing for
      ORCA's overshoot and the leader process, so at 2 ranks x 2 GB the calculations were
      killed for exceeding their memory. ``%maxcore`` is now 80 % of the memory per
      core, as with the default resources and in the ORCA step. Finished calculations
      are not rerun: ``%maxcore`` is not part of a calculation's fingerprint.

2026.10.12.1 -- Hartree-Fock and MP2 are QC model chemistries
    * ORCA's wavefunction methods all have the model-chemistry type ``QC``:
      ``ORCA:QC@HF/...`` and ``ORCA:QC@MP2/...`` as well as coupled cluster, as in SEAMM's
      naming of model chemistries. Results are labelled ``QC@HF/...``. Flowcharts with
      the old names (``ORCA:HF@...``, ``ORCA:MP2@...``) still run, with a warning;
      this needs model-chemistry-step 2026.10.12.
    * A Model Chemistry with a forcefield (``FF``, ``ReaxFF``) or interatomic potential
      (``IP``) is refused with a clear message.

2026.10.12 -- Retry a failed SCF with a larger SThresh
    * If the SCF does not converge and the basis set is nearly linearly dependent
      (the smallest eigenvalue of the overlap matrix below 1e-6), ORCA is run once
      more with SThresh 1e-6. On by default, in the Energy, Optimization,
      Frequencies and BSSE sub-steps ("Retry a failed SCF with a larger SThresh",
      "SThresh for the retry"), and for calculations run through a model chemistry
      (options ``sthresh_retry`` and ``sthresh``). A retry is noted in the output,
      and the failed output is kept with the file ``orca.sthresh-retry``; a retried
      run is not added to the timing records.
    * The help for "SCF SThresh" now says what it is: the threshold for linear
      dependence of the basis set, not an SCF convergence threshold.

2026.10.10 -- Option flags and toggle ladders for the cost model
    * ``TIMING_SPEC`` names the '!' line as the runs' options (``flags``), less the
      task, basis sets and method, so the cost model can learn what an option such as
      NoCOSX or VERYTIGHTSCF costs; predictions pass the line too. Needs seamm-exec
      2026.10.10.2.
    * The timing benchmark adds toggle ladders at def2-TZVP, for B3LYP and the
      double hybrid: the gradients with and without exact exchange (NoCOSX), the
      energies with VERYTIGHTSCF, so that the fit can tell what an option costs from
      what the molecule does.

2026.10.9 -- Bugfix: double-hybrid gradients use VeryTightSCF, and faulty gradients are caught
    * ORCA 6.1.1 occasionally gives a double-hybrid gradient whose forces do not sum
      to zero: with revDSD-PBEP86-D4/2021, exact exchange (NoCOSX) and TightSCF about
      0.8 % of gradients were wrong, the worst by 1.55 eV/Å, against 4 of 221,102
      with RIJCOSX. VeryTightSCF fixes it. Every gradient's net force, over every
      centre with ghosts included, is now checked: at most 5 meV/Å without RIJCOSX
      (sound gradients stay within 2.6) and 50 meV/Å with it (whose grid leaves up to
      18 meV/Å in sound gradients). A model-chemistry task over the limit fails, so its
      forces never reach a label; the Energy step warns not to use them.
    * Every double-hybrid gradient -- forces, optimizations, numerical frequencies, on
      the model-chemistry and MDI paths too -- now runs with at least VERYTIGHTSCF,
      which fixes those gradients at 2-17 % more time. It applies with RIJCOSX as well,
      so the fragments of a many-body expansion share one SCF setting. Labels made
      with earlier versions used TIGHTSCF: do not mix the two in one campaign.

2026.10.8.4 -- DfE0 references for DLPNO double hybrids in other steps
    * ``ORCAStep.thermochemistry_reference(model_chemistry)`` says under which code,
      method and basis the thermochemistry database holds the atomic references for a
      model chemistry: the lookup the Energy sub-step's own DfE0 uses, with a DLPNO
      double hybrid using its canonical parent's atoms. The MBE step uses it for its
      DfE0 energy offsets, so a DLPNO high level is no longer refused there; for
      ethylene carbonate at DLPNO-REVDSD-PBEP86-D4/2021/def2-QZVPPD the offset is the
      canonical functional's, 9300.36249 eV.

2026.10.8.3 -- Bugfix: no single-copy warnings where ptrace is restricted
    * Where the kernel restricts ptrace between processes (Yama ``ptrace_scope`` above
      0, as on ChemAI), OpenMPI's single-copy shared memory (CMA) cannot work: it fell
      back to copying through the shared segment, but wrote a long
      "cma-permission-denied" warning to ``orca.err`` for every rank of a parallel
      run. There a parallel run now asks for no single-copy mechanism
      (``OMPI_MCA_btl_vader_single_copy_mechanism=none``, ``btl_sm_...`` with
      OpenMPI 5), which is what OpenMPI used anyway, and the warnings are gone.
      Where CMA is allowed (TinkerCliffs) it is left on, being faster for large
      messages.

2026.10.8.2 -- The neighbour count in the timing records; the whole basis name
    * Each timing record carries ``neighbours``, the mean number of atoms (ghosts
      included) within 8 Å of an atom, and ``TIMING_SPEC`` uses it as a size variable:
      how crowded a structure is decides how many integrals survive prescreening as
      well as its size does. Needs seamm-exec 2026.10.8.1.
    * Bugfix: a functional whose ORCA keyword contains "/" (REVDSD-PBEP86-D4/2021) put
      part of its name in the record's basis ("2021/def2-TZVPPD").

2026.10.8.1 -- Bugfix: parallel ORCA on InfiniBand clusters uses shared memory
    * A parallel ORCA run uses OpenMPI's shared-memory transport only
      (``OMPI_MCA_pml=ob1``, ``OMPI_MCA_btl=self,vader``, ``OMPI_MCA_osc=^ucx``). ORCA
      always runs on one node, but on a cluster with InfiniBand OpenMPI opened queue
      pairs on the adapter even so, and when many ORCA jobs shared a node the
      adapter ran out of them: runs died at random, at start-up or in mid-run, with
      "UCX ERROR ... Remote I/O error" and "PML ucx cannot be selected" (Owl). The
      setting changes nothing on machines without InfiniBand. With OpenMPI 5 the
      transport is named ``sm``.

2026.10.8 -- A basis-set ladder in the timing benchmark
    * ``TIMING_BENCHMARK`` adds a basis-set ladder: water, ethanol and toluene from
      def2-SVP through def2-TZVP and def2-TZVPPD to def2-QZVPPD, with B3LYP and the
      double hybrid REVDSD-PBEP86-D4_2021, energies and gradients. At one electron
      count each the basis grows fourfold, so a fitted cost model can tell the
      cost of basis functions from that of electrons, and of a larger basis from
      that of a costlier method. Needs seamm-exec 2026.10.8 to leave out
      optimizations at these levels.

2026.10.7 -- The step declares its timing benchmark
    * ``orca_step.TIMING_BENCHMARK`` tells seamm_exec's seed benchmark what to run
      for ORCA: six molecules from water to a 300-atom alkane, B3LYP, HF and MP2 in
      def2-SVP and the MLFF labelling level REVDSD-PBEP86-D4_2021/def2-TZVPPD, as
      energies, gradients and optimizations, with size limits per tier. A model
      fitted from a core sweep of it covers the labelling runs' class, task and
      sizes and the parallel exponent that production records cannot give.
    * Requires Python 3.12 and seamm-exec 2026.10.6.1.

2026.10.6.2 -- Guard against ORCA 6.1.1's wrong batched correlated gradients
    * ORCA 6.1.1 computes the RI-MP2 and double-hybrid gradient wrongly -- the energy
      is unchanged -- whenever its memory per process makes it split the gradient's
      MO loop into more than one batch. Seen with exact exchange (NoCOSX, which this
      step chooses for Na, Mg, Zn, B and P): 417 meV/Å rms on Na+(H2O)6 with four
      batches, forces about 2 eV/Å wrong on 35-atom clusters, and three of 392
      production labels. After such a run the step, and a model-chemistry task,
      now stop with an error naming the remedy (fewer ranks, a larger memory per
      core) instead of returning a gradient that looks fine, and the Energy step
      warns beforehand when exact exchange meets a correlated gradient.

2026.10.6.1 -- The expected time of a run from the fitted cost model
    * A task's ``estimated_seconds`` -- the step's own runs and the model-chemistry
      tasks -- now comes from the cost model fitted to the timing records
      (``seamm_exec.timing_model.predict``, seamm-exec 2026.10.6.1) when this
      installation has one, with the basis functions counted from the Basis Set
      Exchange's definition of the basis and the atoms (ghosts included). The
      median is used, since the task layer adds its own margin. Without a model, or
      with an older seamm-exec, the hand estimate is used as before.
    * The step declares what its cost model is made of (``orca_base.TIMING_SPEC``:
      basis functions, electrons and atoms as size variables, the method class, the
      task, SCF runs as the unit) and passes it when it records a run, so the model
      is fitted from the step's own description of its records rather than a table
      in seamm-exec.
    * Removed the unused Docker option from the orca.ini template.

2026.10.6 -- A clear error instead of ORCA's start-up abort with OpenMPI 5
    * Before a parallel run, the step checks the ``mpirun`` ORCA will start its
      workers with -- the one beside ``library-path`` in ``orca.ini``, else the first
      on the PATH. If it is OpenMPI 5 (Homebrew's on a Mac, for one), which ORCA 6
      cannot use, or there is none, the step stops with a message saying what to set,
      instead of ORCA's workers aborting in its start-up. Not checked on one core, or
      for ``installation = modules``, whose module supplies ``mpirun``.

2026.10.5.2 -- Timing records for a cost model; ORCA found through orca.ini again
    * Bugfix: since 2026.10.3.1 ORCA's calculations did not read ``orca.ini`` and
      took ``orca`` from the PATH instead -- on Debian and Ubuntu systems a screen
      reader of the same name, and nothing on clusters that load ORCA as a module.
      Fixed in seamm-exec 2026.10.5.2; ORCA must be started by its full path,
      which ``orca.ini`` gives.
    * Every ORCA run -- Energy, Optimization, Frequencies, the counterpoise
      sub-jobs, and a model-chemistry task when ``analyze_task`` is given its task
      -- appends a record to ``~/.seamm.d/timing/orca.csv`` through
      ``seamm_exec.record_task_timing``: the machine class, cores and memory, wall
      time and outcome from the task layer, and the descriptors of the calculation
      -- the kind of task, the method's class (HF, the DFT categories, MP2,
      DLPNO-CC, CC), method, basis, atoms, heavy atoms, ghosts, charge and
      multiplicity, and from the output the electrons, basis functions, SCF runs
      and cycles, geometry steps and ORCA's own run time. These replace the hand
      estimate in ``estimated_seconds`` once fitted; see seamm_exec's campaign of
      2026-10-05.
    * An end-to-end test of the run path, with a fake ORCA in CI and the real one
      where it is installed.
    * Requires seamm-exec 2026.10.5.2.
2026.10.5.1 -- Bugfix: exact exchange for Na, Mg, Zn, B and P
    * ORCA's default RIJCOSX exchange gives wrong results for some elements, not
      only for lone atoms: spurious forces for Na in molecules (Na-Cl has a net force
      of 10.8 meV/Å with RIJCOSX against 0.06 meV/Å without it) and for BF4- and
      PF6- (9-11 meV/Å), and wrong MP2 energies for lone Na+, Mg2+ and Zn2+ (up to
      13.9 kJ/mol). A calculation containing any atom of Na, Mg, Zn, B or P, ghosts
      included, now uses exact exchange (NoCOSX), as single atoms already did. This
      applies in the Energy and counterpoise calculations, for ORCA as a model
      chemistry, and in the MDI engine.
    * An exchange scheme in the extra keywords, e.g. RIJCOSX, is still respected.
      Programs using ORCA as a model chemistry can change the element set with the
      ``exact_exchange_elements`` option.
2026.10.5 -- Job-level files for parallel loops
    * Files named ``/name`` are written to the job's own directory (``Node.job_path``)
      and read from it or, in an iteration of a parallel loop (loop_step 2026.10.5),
      from the enclosing iterations and the job. Nothing changes for other jobs.
    * Requires seamm 2026.10.5.
2026.10.3.2 -- D4-corrected functionals as model chemistries; tighter ORCA settings for many structures
    * Functionals without a dispersion correction of their own are offered with the D4
      correction as model chemistries, e.g. ``ORCA:DFT@R2SCAN-D4/def2-TZVP`` (``! R2SCAN
      D4``), for the functionals the D4 model has parameters for. ORCA's own functionals
      that include dispersion, such as ``WB97X-D4``, are unchanged.
    * ORCA run as separate calculations or as an MDI engine (the Energy step, Dimer
      Builder, Normal Mode Sampling, MBE, LAMMPS QM-MD) now uses tight SCF convergence
      and the fine integration grid (``TIGHTSCF DEFGRID3``), which forces need. The
      results change slightly, and the calculations take somewhat longer. A method
      that already names an SCF preset or a grid keeps its own.
2026.10.3.1 -- ORCA as separate calculations for many structures, on this machine or a cluster
    * With an ORCA model chemistry, the Energy step, the Dimer Builder and Normal Mode
      Sampling's finite-difference Hessian now run ORCA as separate calculations, one
      per structure: several at a time on this machine, or on the cluster when the
      job's target sends its calculations to a queue. A rerun reuses the ones that
      had finished. The numbers are the same as through ORCA's MDI engine.
    * The sub-jobs of a counterpoise (BSSE) correction run together, concurrently
      when there are cores for more than one, or as separate calculations on the
      job's cluster queue.
    * How ORCA is run (its full path, the OpenMPI it was built with, ``orca_2aim``)
      is now worked out on the machine that runs it, from that machine's
      ``orca.ini``, so a job can send ORCA calculations to a cluster whose ORCA is
      installed differently, or where ORCA is not installed on the job's machine.
      On a site with environment modules, ``code`` in ``orca.ini`` should be ORCA's
      full path.
    * Behaviour change: ORCA's MDI engine now runs a lone atom or ion without COSX
      (``NoCOSX``), as the ORCA step already did. Single-centre energies from the
      engine (e.g. Li⁺, Na⁺) move by about 5 kJ/mol from before, removing a COSX
      grid artifact; values computed with earlier versions differ by that much.
    * Normal Mode Sampling knows from the model chemistry whether an ORCA method has
      an analytic Hessian, without starting ORCA to ask.
    * Requires seamm-exec 2026.10.3 or later.

2026.10.3 -- Bugfix: the MDI engine runs the chosen basis, including Basis Set Exchange bases
    * Together with model_chemistry_step 2026.10.3, ORCA driven as an MDI engine
      (the Energy, Dimer Builder, Normal Mode Sampling and LAMMPS steps) now runs
      the model chemistry's basis; it used to run def2-SVP whatever basis was
      chosen.
    * The MDI engine accepts Basis Set Exchange bases (``bse:NAME``): it fetches
      the definition for the elements present and passes it to ORCA as the ORCA
      step does, with the same energy as ORCA's own copy of the basis.

2026.10.2.1 -- Rerunning a job reuses ORCA calculations that had finished
    * ORCA now runs through SEAMM's task layer. Rerunning a job in the same directory,
      for example after it was stopped or ran out of time, reuses each ORCA calculation
      that had already finished with the same input instead of computing it again; the
      output says "ORCA had already finished this calculation, with the same input ...
      using those results". A calculation whose input changed is run again.
    * ORCA ends with a success code even after an "error termination", so such a run
      used to look finished. It is now recognized as failed, is not reused, and is run
      again when the job is rerun, up to three attempts in all.
    * Otherwise nothing changes: the output files are where they always were and the
      results are the same. The record of the calculations is in
      ``tasks/manifest.json`` in the step's directory.
    * Requires seamm-exec 2026.10.2 or later.

2026.10.2 -- Bugfix: repeated keywords no longer stop ORCA
    * ORCA refuses a keyword that appears twice on its '!' line, ignoring case. A
      flowchart with, for example, 'TightSCF' in the extra keywords, made before the
      SCF convergence setting existed (which now defaults to TIGHTSCF), failed at once
      with "UNRECOGNIZED OR DUPLICATED KEYWORD(S)". Repeated keywords are now dropped.
    * An SCF-convergence or integration-grid preset in the extra keywords overrides the
      setting's, with a note in the output, rather than giving ORCA two presets.

2026.10.1 -- Settings that depend on each other, and old flowcharts read again
    * The Energy, Optimization, Frequencies and BSSE dialogs show only the settings that
      apply with the current choices, and SEAMM's flowchart tools use the same rules: no
      basis-set extrapolation for F12 methods or for steps that need a gradient or
      Hessian; only F12 bases (from ORCA) for an F12 method; the functionals of the
      functional type, and a functional implies its type. Frequencies and BSSE say which
      Energy settings they do not use.
    * Bugfix: flowcharts saved before the BSSE settings were generalized could not be
      read. ``fragment A atoms`` is now read as ``fragment atoms`` ``"<A>; rest"`` (a last
      group ``rest`` means the remaining atoms) and ``auto (2 molecules)`` as ``auto
      (molecules)``. The method ``CCSD(T)-F12D``, renamed ``CCSD(T)-F12D/RI``, is
      translated too.
    * Documented in the user guide. Needs seamm 2026.10.1.
    * Internal: CI now installs the package's declared dependencies with uv rather than
      a conda test environment.

2026.9.29 -- Bugfix: ORCA is always run by its full path
    * ``code = orca`` in ``orca.ini`` -- a bare name, as in the template -- ran ORCA by
      that name, but ORCA must be run by its full path to find its sub-programs. A bare
      name is now looked up on the PATH, for calculations and for the MDI engine.
    * The template no longer sets ``code``, so until you give the full path SEAMM uses
      the ``orca`` on your PATH. The SEAMM Manager now writes this template to
      ``~/SEAMM/orca.ini`` when the step is installed.
    * The documentation describes installing with the SEAMM Manager.

2026.9.25.1 -- Bugfix: the Energy and related dialogs failed to open
    * Opening the Energy, Optimization, Frequencies or BSSE dialog failed with
      ``module 'seamm_widgets' has no attribute 'LabeledText'`` when the installed
      seamm-widgets was older than 2026.9.25, which is the first release with that
      widget. The plug-in now requires seamm-widgets 2026.9.25 or later so the
      installer brings it in.

2026.9.25 -- DLPNO double hybrids, and fixes for numerical gradients and lone atoms
    * Added DLPNO variants of the double-hybrid functionals (e.g.
      ``DLPNO-REVDSD-PBEP86-D4/2021``), which evaluate the MP2 part with
      near-linear-scaling DLPNO-MP2. ORCA 6.1.1 rejects the ``DLPNO-``
      keyword for some functionals although its manual lists them, so the
      step writes the canonical functional plus ``%mp2 DLPNO true end``. It
      works in the Energy, Optimization, Frequencies and BSSE sub-steps, as
      a model chemistry, and through the MDI engine. ORCA computes DLPNO-MP2
      gradients only for closed-shell systems, so an open-shell job that
      needs gradients stops with a clear error before running.
    * Bugfix: methods without an analytic gradient (e.g. DLPNO-CCSD(T),
      wB97M(2)) produced no gradient at all. The step requested
      ``NumGrad`` alone, which ORCA treats as a plain single point; it now
      requests ``EnGrad NumGrad``.
    * Bugfix: PWPB95, DSD-PBEB95 and wPr2SCAN50 were marked as having
      analytic gradients, but ORCA 6.1.1 cannot compute them, so gradient
      jobs failed. They now use the numerical gradient. ``KPR2SCAN`` is not
      an ORCA keyword and is renamed ``KPR2SCAN50`` (numerical gradient
      only).
    * DLPNO double hybrids use the canonical functional's atomic reference
      energies for the energy of formation, which the report notes. DLPNO
      cannot treat H at all, and it changes isolated-atom energies by less
      than 0.07 kJ/mol.
    * Bugfix: ORCA's default COSX exchange gives wrong results for some lone
      atoms. From scratch, a Na or Mg atom or a bare Na+ ion gets its double
      hybrid MP2 part about 5 kJ/mol too high, He is about 1 kJ/mol too high,
      and at DEFGRID3 a lone Li or H is off by 0.9 or 0.07 kJ/mol. Single-atom jobs, including the bare
      single-atom fragments of a BSSE correction, now use exact exchange
      (``NoCOSX``) unless an exchange scheme is given in the extra keywords.
    * Pinned ``bibtexparser<2``: the step uses the bibtexparser 1.x API, which
      2.x removed, so installing alongside bibtexparser 2 broke ``import
      orca_step``.

2026.8.11 -- Bugfix: parallel ORCA could lose its own shared libraries under installation = modules
    * A parallel run (more than one core) with ``orca.ini``'s
      ``installation = modules`` (e.g. ``modules = ORCA``, for a cluster
      where ORCA is provided via an environment-modules ``module load``)
      could fail with ``error while loading shared libraries`` for
      ORCA's own libraries, even though the module load itself succeeded.
      The generated launch script computed ``LD_LIBRARY_PATH``/
      ``DYLD_LIBRARY_PATH`` too early -- before the module load that runs
      ahead of it had a chance to update the environment -- and then
      overwrote the variable with that stale, pre-module-load value,
      discarding what the module load had just added. Fixed by having
      the OpenMPI library path prepend onto whatever the variable
      actually holds at the point the script runs, instead of a value
      computed in advance. A serial (single-core) run was never affected.

2026.8.7.1 -- Bugfix: report the BSSE gradient-fallback correction size
    * The BSSE gradient-fallback warning now reports
      ``seamm_bsse.CPResult.gradient_correction_magnitude`` (new in
      seamm_bsse 2026.8.7.1) alongside the net-force residual, so it is
      clear whether a triggered fallback discarded something physically
      significant or something negligible. Also drops the "at large
      fragment separation" framing from the message -- the recalibrated,
      much tighter noise guard in seamm_bsse can now also catch corruption
      at short/moderate separation, not just the long-range case the
      warning used to describe.
    * Documentation: the BSSE user guide was rewritten to match the current
      N-fragment implementation (it still described the old two-fragment,
      neutral-closed-shell-only Compound-script path). Added prominent
      documentation of the ``Fragment charges`` default (derived from the
      structure's own formal charges when available, not always
      all-neutral) and a new section explaining the ghost-centre
      gradient-noise warning -- what causes it, what SEAMM does about it,
      and how to read the reported correction magnitude to judge whether a
      given fallback is safe.

2026.8.7 -- Bugfix: catch a mis-assigned per-fragment BSSE charge before running ORCA
    * The BSSE (counterpoise) sub-step now passes the cluster's atomic numbers
      into ``seamm_bsse.validate_fragments``, which checks that every fragment
      has an even electron count at its assigned charge. Previously, a
      per-fragment charge given to the wrong fragment (e.g. an ion's charge
      assigned to its neutral partner, such as ``Na+..H2O`` with the +1 given to
      the water instead of the Na) could still sum correctly to the complex's
      own charge and pass validation, only to fail deep inside ORCA once that
      fragment's ghost-augmented sub-job ran as an impossible odd-electron
      singlet. This is now caught up front with a clear message naming the
      offending fragment. The per-fragment log line also now lists each
      fragment's element composition, to make the atom-order convention
      ``fragment charges`` needs visible before submitting.
    * Leaving ``fragment charges`` empty no longer always means all-neutral: if
      the structure carries per-atom formal charges (e.g. an ion marked with an
      SDF/MOL ``M  CHG`` record, such as the Na+ in a ``Na+..H2O`` complex), each
      fragment now defaults to the sum of its own atoms' formal charge. This
      covers monatomic ions (Na+, Cl-) and polyatomic ions (NH4+, BF4-) alike
      without the caller needing to spell out ``fragment charges`` at all --
      removing the main way to trigger the mis-assignment above in the first
      place. An explicit ``fragment charges`` still overrides it.

2026.8.6 -- Bugfix: warn when the BSSE gradient guard falls back
    * The BSSE (counterpoise) sub-step now depends on a new ``seamm_bsse``
      release that guards against a corrupted counterpoise gradient at large
      fragment separation (net force must be ~zero by translational
      invariance; falls back to the uncorrected cluster gradient when it
      isn't). This step now prints a warning when that fallback fires, so a
      well-separated dimer/cluster with a corrupted ghost gradient doesn't
      silently use the fallback -- the corrected energy is unaffected either
      way.

2026.8.5 -- Bugfix: parallel ORCA jobs colliding on the same CPU cores
    * Running several parallel ORCA jobs at once (e.g. two 2-core jobs) could
      pile all of them onto the same one or two CPU cores instead of spreading
      across the machine. ORCA launches its own internal ``mpirun``, and with
      no scheduler coordinating cores between separate jobs, OpenMPI's default
      binding policy bound every independent job's ranks to the same
      low-numbered cores. Parallel ORCA runs off a scheduler now disable that
      binding so the OS can load-balance ranks from concurrent jobs across all
      cores; under SLURM (where the allocation already restricts the job to
      specific cores) the behavior is unchanged.

2026.8.4 -- BSSE generalized to N fragments with independent per-fragment charge
    * The BSSE (counterpoise) sub-step now supports any number of fragments, not
      just two, and each fragment can have its own charge (a new "Fragment
      charges" control) -- needed for ions, e.g. a Na+/Cl- pair or a
      Na+/Cl-/H2O cluster. "Fragments" gained an "auto (molecules)" mode (every
      separate molecule found, not just exactly two); "Fragment A atoms" became
      "Fragment atoms", taking one semicolon-separated group of atoms per
      fragment.
    * Internally, the correction is now driven by a new shared library,
      ``seamm-bsse``: SEAMM generates the 2N + 1 job specs the counterpoise
      correction needs and runs each as an ordinary ORCA job, rather than the
      previous ORCA *Compound* script (limited to exactly two neutral-singlet
      fragments). Validated against the old Compound-script path on the
      existing water/FEC/EC training data (agreement to SCF-noise level) and
      against literature ion-pair/ion-water binding energies and a
      three-fragment cluster before replacing it as the production path; the
      Compound script itself is kept in the package as a permanent regression
      reference.

2026.8.1 -- Bugfix: run ORCA in node-local scratch under a scheduler, not NFS
    * ORCA is parallel (MPI) and was always launched directly in the SEAMM
      job/step directory. On a cluster that directory is commonly NFS-mounted
      shared storage, and ORCA's parallel modules are not NFS-safe for their
      scratch I/O -- under a busy job array this produced intermittent errors
      such as ``Sorting IAK integrals ... Failed to read asymmetric matrix``
      or ``Error MatrixLife: cannot recover matrix``. ORCA now runs in a
      private temporary directory (node-local scratch, honoring ``$TMPDIR``)
      whenever it detects it is running under a batch scheduler (currently
      SLURM), copying only the needed result files back to the job directory
      afterwards. Local/interactive runs are unaffected. Requires
      ``seamm_exec`` 2026.8.1 or later.
    * ORCA now reports, in job.out/step.out, whether it ran directly in the
      job directory or in node-local scratch (and where), so this is visible
      without having to check the SEAMM logs.

2026.7.31.1 -- BSSE now reports the interaction (binding) energy
    * The BSSE (counterpoise) sub-step now computes and can save two new
      results, in kJ/mol: ``interaction energy`` (the CP-corrected binding
      energy of the complex relative to the two separated monomers) and
      ``uncorrected interaction energy`` (the same, without the counterpoise
      correction). These are distinct from the existing ``energy`` result
      (the BSSE-corrected *total* energy of the complex, on the same
      absolute scale as the raw electronic energy) -- the interaction
      energies are referenced to the separated fragments, the physically
      meaningful quantity for a dimer/cluster. Both are registered as
      save-able properties, alongside ``DfE0``, so they can be written with
      the structure (e.g. for MLFF training data export).

2026.7.31 -- BSSE now reports the energy of formation (DfE0)
    * The BSSE (counterpoise) sub-step now computes ``DfE0`` (and the
      atomization energy it needs) from the BSSE-*corrected* complex energy,
      via the same shared ``seamm_thermochemistry`` reference database used
      by the plain Energy/Frequencies sub-steps -- not from the uncorrected
      energy or any of the five intermediate Compound sub-calculation
      energies. A ``Thermochemistry.txt`` report is written alongside the
      run, and the property-summary table now leads with ``DfE0`` and the
      atomization energy before the raw/uncorrected energies. This gives
      MLFF training data referenced to a physically meaningful zero, as with
      the plain Energy sub-step.

2026.7.30.1 -- Energies of formation, and a smarter default for the Hessian method
    * Energy and Frequencies now report physically meaningful, cross-code-
      comparable formation energies -- ``DfE0`` (0 K, electronic-only,
      available for any energy), and ``DfHT``/``DfGT`` (enthalpy/Gibbs energy
      of formation at the requested temperature, when a full thermochemistry
      calculation is available) -- via the shared ``seamm_thermochemistry``
      reference database, replacing the large, code-dependent-zero raw total
      energy as the headline number. A detailed, citable report
      (``Thermochemistry.txt``: the database version/DOI, the atomic
      reference energies and citations used, each computed quantity) is
      written alongside the run. The property-summary table now leads with
      these formation-referenced quantities, then atomization energy and the
      zero-point energy, before the raw electronic-structure energies.
    * **Frequencies:** "Second derivatives" gained a **default** choice (now
      the default), which uses ORCA's analytic Hessian when available for the
      method and falls back to the numerical one otherwise -- no need to know
      in advance which methods (e.g. double hybrids, (DLPNO-)CCSD(T)) lack an
      analytic Hessian. The explicit "analytic"/"numerical" choices still
      force one or the other.

2026.7.30 -- BSSE gradient guard, Initial-guess validation, and property tagging
    * **Bugfix:** the BSSE (counterpoise) Compound script now guards against a
      silent, long-range ghost-gradient blowup: RIJCOSX/COSX exchange
      integrated on far, diffuse ghost basis functions can corrupt the
      force correction at large fragment separation while the SCF energy
      stays fine -- with no ORCA warning and no linear-dependence removal to
      flag it. A translational-invariance check (the net force on the
      corrected gradient must be ~0) now catches this and falls back to the
      uncorrected supermolecule gradient for the forces; the CP-corrected
      energy is unaffected.
    * **Bugfix:** an unrecognized **Initial guess** value (e.g. a stale value
      from before an earlier rename of one of the choices) is now rejected
      with a clear error before ORCA runs, instead of being written verbatim
      into the ``%scf`` block, where ORCA previously rejected it with an
      opaque "Invalid assignment in SCF block" parser error.
    * Stored properties are now tagged with the ``type@method[/basis]`` level
      of theory -- the model-chemistry grammar's Pople-style level spec
      (e.g. ``DFT@B3LYP/def2-SVP``) -- instead of a bare ``method/basis``
      string. A functional keyword containing ``/`` (e.g.
      ``revDSD-PBEP86-D4/2021``) is aliased the same way the model-chemistry
      advertising already does, so the tag is unambiguous.

2026.7.16 -- Structure handling for Optimization/Frequencies, and unit fixes
    * **Bugfix:** the optimized geometry from an **Optimization** sub-step is now
      correctly carried forward, so a following sub-step (e.g. **Frequencies**)
      runs at the optimized structure. Previously ORCA's ``orca.xyz`` was
      discarded before it could be read, so the frequencies were computed at the
      original, un-optimized geometry.
    * The **Optimization** and **Frequencies** sub-steps now have the standard
      **Structure handling** options -- overwrite the current configuration
      (default), create a new configuration, create a new system and
      configuration, or discard the structure -- to control where the resulting
      structure and its properties are stored.
    * **Units:** the zero-point energy, enthalpy, and Gibbs free energy are now
      reported in **kJ/mol** (SEAMM's SI-based default), and the HOMO/LUMO
      orbital energies in **eV** (the conventional unit for orbital energies)
      throughout the ORCA step.
    * The **Frequencies** step now also reports the **largest of the 5 or 6
      nominally-zero translation/rotation frequencies** -- a gauge of the
      numerical accuracy of the Hessian -- and writes the frequencies (and IR
      intensities) to ``frequencies.csv`` in the step directory. Because ORCA
      projects the translations/rotations to exactly ``0.00`` in its printed
      frequencies, this residual is computed from the raw, un-projected
      mass-weighted Hessian (``orca.hess``), so it shows the true numerical
      value rather than zero.
    * The Frequencies output now includes a **table of the frequencies and IR
      intensities**, and the step writes an **``IR_spectrum.graph``** file with
      the IR spectrum as a stick trace plus a Lorentzian-broadened trace that
      mimics an experimental spectrum.
    * Each ORCA sub-step's output is now followed by a blank line, so the
      sub-steps are visually separated in the output.
    * When a sub-step runs, its output now names the **actual level of theory** --
      the resolved model-chemistry level spec **including the resolved basis**
      (e.g. ``ORCA:DFT@B3LYP/def2-SVP``; the basis is appended when the spec
      itself omits it and the step fills in its own), or the explicit
      method/basis -- instead of the generic "the model chemistry".

2026.7.28 -- Initial guess: wavefunction restart, extra ORCA blocks, job:// support
    * New **Extra ORCA blocks** control: a free-text field for one-off literal
      ORCA input (e.g. a custom ``%scf`` block with ``Shift``/``DIISBfac``/
      ``MaxIter`` for a hard-to-converge atom), inserted verbatim before the
      geometry, alongside the existing **Extra keywords** (``!`` line).
    * New **Initial guess** and orbital-checkpoint controls for stabilizing SCF
      convergence on difficult systems (isolated atoms, transition metals):
      the usual ORCA guess types (``PModel``, ``SAD``, ``Hueckel``, ...), plus
      **Previous wavefunction** (seed from the nearest earlier ORCA step in
      this flowchart) and **Specified orbitals** (seed from a named
      checkpoint file) -- the latter reaches across loop iterations (e.g. a
      basis-set escalation inside a Loop), which the former cannot. **If
      wavefunction not found** controls what happens when there is nothing
      to read (default: raise an error). **Save orbital checkpoint** /
      **Checkpoint name** write this run's orbitals to a named checkpoint
      (under ``checkpoints/`` in the job directory by default) for a later
      step to read back.
    * **Specified orbitals** can now also reference *another* job's
      checkpoint (read-only -- a job cannot write into another job):
      ``job://<job number>/<name>``, or ``job://<job number>/default`` to
      pick up that job's own auto-derived name for this same system, when
      you do not know what it resolved to (SEAMM's ``Node.file_path``
      gained this cross-job reference).

2026.7.15 -- Frequencies sub-step and an MDI Hessian command
    * New **Frequencies** sub-step: the Hessian and harmonic vibrational
      frequencies, IR intensities, and thermochemistry (zero-point energy,
      enthalpy, entropy, Gibbs free energy) via ORCA's analytic (``AnFreq``) or
      numerical (``NumFreq``) second derivatives, at a chosen temperature.
      Imaginary frequencies are reported and flagged.
    * The ORCA **MDI engine** now answers a custom **``<HESSIAN``** command,
      returning the analytic Cartesian Hessian (via ``AnFreq``). It advertises
      ``<HESSIAN`` only when ORCA has an analytic Hessian for the method (HF, MP2,
      ordinary DFT) -- not double hybrids or ``(DLPNO-)CCSD(T)`` -- so a driver's
      capability check is truthful. A driver (e.g. the Normal Mode Sampling step)
      pulls the analytic Hessian over a warm MDI connection when offered, or
      finite-differences the forces otherwise.

2026.7.13.1 -- BSSE: optionally write the wavefunction for DDEC6 charges
    * New **Write the wavefunction (wfx) file** option on the BSSE sub-step
      (default off). When on, the dimer's density is retained and converted to
      an ``orca.wfx`` (via orca_2aim), so a following Atomic Charges step can
      compute DDEC6 charges on the counterpoise complex -- just as after an
      Energy step.

2026.7.13 -- Bugfix: correct the canonical CCSD(T)-F12 keyword
    * The canonical F12 method keyword was ``CCSD(T)-F12D``, which ORCA rejects;
      it is now ``CCSD(T)-F12D/RI`` (canonical F12 uses the RI approximation for
      the F12 integrals). ``DLPNO-CCSD(T)-F12D`` is unchanged (DLPNO implies RI,
      and ORCA rejects a ``/RI`` on it).
    * F12 methods are no longer advertised as generic model chemistries -- they
      need a specific F12 orbital basis, not the generic advertised bases.

2026.7.10.1 -- F12 methods, automatic grid for high-L bases, and GUI fixes
    * Added the explicitly-correlated **CCSD(T)-F12D** and **DLPNO-CCSD(T)-F12D**
      methods to the Method pull-down, and the ``cc-pVDZ-F12`` / ``cc-pVTZ-F12`` /
      ``cc-pVQZ-F12`` orbital bases to the basis list.
    * An F12 method now **adds its complementary auxiliary basis (CABS)
      automatically** -- ``<basis>-CABS`` derived from the chosen F12 basis --
      unless one is already in the extra keywords.
    * Selecting an F12 method **narrows the basis-set list to the F12 bases** and
      **hides the Basis-set source** control (forced to ORCA-internal, as the
      Basis Set Exchange has no CABS), so only a valid basis can be chosen.
    * When the integration grid is left on ``default``, it is **automatically set
      to ``DEFGRID3`` for high-angular-momentum basis sets** (h functions or
      above, e.g. cc-pV5Z), determined from the Basis Set Exchange.
    * Bugfix: **sub-steps can now be deleted** -- right-clicking a sub-step in the
      ORCA sub-flowchart now shows the popup menu (Edit / Delete); the menu code
      was missing.
    * Documented that F12 largely removes basis-set superposition error, so the
      counterpoise (BSSE) correction is unnecessary for F12 methods.

2026.7.10 -- BSSE: energy-only mode (enables CCSD(T))
    * New **Compute the gradient** control on the BSSE sub-step. With it set to
      ``no`` (energy only), the counterpoise correction runs without a gradient,
      which is cheaper and works for methods that have no analytic gradient in
      ORCA -- notably ``CCSD(T)`` / ``DLPNO-CCSD(T)`` -- for gold-standard
      counterpoise interaction energies. The default (``yes``) is unchanged and
      still produces the corrected energy and gradient for MLFF training.

2026.7.9.2 -- BSSE (counterpoise) sub-step
    * New **BSSE** sub-step: the counterpoise-corrected (Boys--Bernardi) energy
      and gradient of a two-fragment complex, in a single ORCA run, for
      BSSE-free machine-learned-force-field training data. It drives ORCA's
      Compound facility (the BSSEGradient script by D. G. Liakos & F. Neese).
    * Reports the BSSE-corrected energy, the uncorrected (raw) energy, and the
      correction (in E_h and kcal/mol), plus the corrected gradient; each can be
      saved from the Results tab.
    * Fragments are found automatically from the two molecules in the structure
      (so it works directly on a Dimer Builder dimer) or specified by atom; an
      option relaxes the free monomers before the correction.
    * First version: a neutral, closed-shell complex of exactly two fragments
      with an ORCA-internal basis set. Any analytic-gradient method works,
      including dispersion-corrected and double-hybrid DFT and MP2.

2026.7.9.1 -- SCF SThresh control on the Energy step
    * New **SCF SThresh** control: set ORCA's SCF convergence threshold (the
      ``%scf SThresh`` value, in E_h). Leave it at ``default`` to let the SCF
      convergence preset (or ORCA's own default) govern SThresh, or give an
      explicit value -- e.g. ORCA's nominal ``1.0e-07`` -- to write it out and
      override whatever the preset would otherwise set. Lower it for a tighter
      SCF (smoother energies and forces), raise it to converge more loosely.
      Available on the Energy and Optimization sub-steps.

2026.7.9 -- MDI engine, integration-grid and SCF controls, and config fixes
    * ORCA can now be driven as a persistent MDI engine, so steps that set up a
      model chemistry and evaluate it at many geometries (for example the Dimer
      Builder's energy-based contact search) can use ORCA -- for methods with an
      analytic gradient. Set this up with a Model Chemistry step; the ORCA step
      does not need configuring for it.
    * New **Integration grid** control: choose ORCA's grid preset (DEFGRID1,
      DEFGRID2, or DEFGRID3), or leave ORCA's default.
    * New **SCF convergence** control: choose the convergence-tolerance preset
      (SLOPPYSCF ... EXTREMESCF), or leave ORCA's default. It defaults to
      TIGHTSCF for smooth energies and forces (previously this was applied via
      the extra-keywords default, which is now empty).
    * Bugfix: a ``$variable`` typed into the basis-set field (e.g. to vary the
      basis in a Loop) is now expanded to its value instead of being passed to
      ORCA literally.
    * Bugfix: the pre-run description of a step showed the basis as a raw
      dictionary; it now shows the basis name.
    * How to find and launch ORCA -- its executable path and, for parallel runs,
      the OpenMPI library directory -- now lives in ``~/SEAMM/orca.ini`` (a
      template is created on install). The ``[orca-step]`` section of the main
      SEAMM configuration keeps only the user run options (ncores, memory).
      NOTE: if you previously set ``library-path`` (or a path) in the
      ``[orca-step]`` section, move it into ``~/SEAMM/orca.ini``.

2026.7.8 -- Ordered basis-set list and complete-basis-set (CBS) extrapolation
    * The basis-set list is now ordered by family and, within a family, into
      valence / polarization / diffuse ladders that each rise DZ -> TZ -> QZ ->
      5Z, so a sensible progression is a single ladder read top to bottom.
    * New complete-basis-set (CBS) extrapolation on the Energy step: set
      'Basis-set extrapolation' to 2/3, 3/4, or 4/5 and pick a family (cc,
      aug-cc, def2, or ANO). This is a single ORCA job (its Extrapolate keyword)
      that runs both basis sets and extrapolates the SCF and correlation parts.
      When it is on, the fixed basis set is ignored, and gradients are not
      available (ORCA has no gradient for an extrapolated energy).
    * The CBS control is hidden for the Optimization step, which needs a
      gradient that an extrapolated energy does not provide.

2026.7.6.1 -- Bugfix: parallel execution and DFT functionals via Model Chemistry
    * Bugfix: the library-path (and orca-path) settings were read under the
      wrong key and so were ignored; they are now applied. The matching OpenMPI
      'mpirun' (the sibling 'bin' of library-path) is put on PATH so ORCA
      launches its workers with the correct OpenMPI -- a mismatched one (e.g. a
      newer system OpenMPI) causes parallel runs to abort with a BLAS-ERROR.
      The loader variables are also exported inside the run command so they
      survive macOS System Integrity Protection. (On macOS ORCA does not pass
      DYLD_* to its MPI sub-processes, so the OpenMPI libraries must additionally
      be on the default loader path, e.g. symlinked into /usr/local/lib; see the
      User Guide.)
    * Bugfix: the DFT functionals are again selectable through the Model
      Chemistry step (each functional is offered as a method); this regressed
      when the functionals moved out of the method list. Keywords containing '/'
      (e.g. REVDSD-PBEP86-D4/2021) appear with '_' in the model-chemistry string,
      since '/' is reserved there, and are translated back to the real keyword
      when the calculation runs.

2026.7.6 -- All ORCA functionals, forces, database properties, and parallel execution
    * Density functional theory now offers the complete set of ORCA functionals
      (117 of them), organized by type: pick a functional type (local, GGA,
      meta-GGA, hybrid, range-separated hybrid, or double-hybrid) and then the
      functional itself, including the double hybrids such as
      REVDSD-PBEP86-D4/2021.
    * Gradients (forces) are produced with the correct ORCA method automatically:
      the analytic gradient where ORCA has one, or the numerical gradient where
      it does not (for example DLPNO-CCSD(T), and the non-self-consistent
      wB97M(2) and wB97X-2 functionals). A note is printed when the slower
      numerical gradient is used.
    * Results can now be saved to the property database, including the gradient,
      the dipole-moment vector, the Mulliken, Löwdin, and Hirshfeld charges, the
      Mayer valences, and the rotational constants, in addition to the energies
      and other scalar results.
    * The curated basis-set list has been filled out across the Pople, Dunning
      (correlation-consistent), and Karlsruhe def2 families, including their
      diffuse and minimally-augmented variants.
    * Choosing 'Basis Set Exchange' as the basis-set source now opens the picker
      directly (it remains available from the '...' button as well).
    * ORCA runs in parallel by default, using the cores the machine or batch job
      provides. The number of cores and the memory per process can be set in the
      [orca-step] section of orca.ini (the ncores and memory options); parallel
      runs need ORCA's OpenMPI runtime, whose location can be given with
      library-path.
    * Documentation: a full User Guide covering methods and functionals, basis
      sets, forces, saving results, and parallel execution.

2026.6.28.1 -- A Basis Set Exchange basis-set picker
    * The basis set now uses the shared Basis Set Exchange picker: type a name,
      pick a common one from the list, or press '...' to browse any basis from
      the Exchange, filtered to the elements you select on a periodic table. A
      choice from the Exchange is stored as 'bse:NAME', and the element selection
      is remembered so the picker is restored when the flowchart is reopened.
    * Bugfix: the basis-set source control no longer appears on its own when the
      model chemistry is used; it is shown only with an explicit method and basis.

2026.6.28 -- Properties, gradients, citations, and wavefunction export
    * Reports many properties from a single calculation: HOMO/LUMO (and the next
      orbitals) and the gap, the dipole moment, rotational constants, <S^2>, the
      Mulliken, Löwdin, and Hirshfeld atomic charges, the Mayer bond orders and
      valences, and the optional dipole polarizability.
    * The Mayer bond orders and Hirshfeld charges can be written to a CSV file
      and applied to the structure.
    * Energy gradients can be requested and are written to Results.json for use by
      driver steps such as Thermochemistry and Reaction Path.
    * Full citations for each run: the ORCA program, the DFT functional (from the
      ORCA manual), the basis set (via the Basis Set Exchange), and the supporting
      integral and exchange-correlation libraries.
    * Basis sets can be taken from the Basis Set Exchange, including a 'bse:NAME'
      shorthand that forces a single basis from the Exchange.
    * Can write an analytic wavefunction (.wfx, via orca_2aim) for a following
      Atomic Charges step to partition into DDEC6 charges.
    * Fixed: the Results tab in the GUI was empty; it now lists the available
      results to save to variables, tables, or JSON.

2026.6.27 -- Initial release of the ORCA step
    * A sub-flowchart ORCA plug-in with Energy and Optimization sub-steps.
    * Single-point energies and geometry optimizations, including DLPNO-CCSD(T).
    * The method and basis set can be set explicitly, or taken from a preceding
      Model Chemistry step. Basis sets use ORCA's built-in families.
