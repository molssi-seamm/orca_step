#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""Tests for the `orca_step` package."""

import importlib.resources
import importlib.util
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import pytest  # noqa: F401

import orca_step
import seamm_exec


def _load_orca_mdi():
    """Load the standalone data/orca_mdi.py engine as a module (it is not part
    of an importable package; `mdi` is imported lazily inside main, so importing
    the module here does not require it)."""
    path = importlib.resources.files("orca_step") / "data" / "orca_mdi.py"
    spec = importlib.util.spec_from_file_location("orca_mdi", str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class _FakeExecutor:
    def __init__(self, name):
        self.name = name


def test_main_factory():
    """The main stevedore helper class."""
    step = orca_step.ORCAStep()
    assert step.description()["name"] == "ORCA"
    assert step.description()["group"] == "Simulations"


def test_substep_factories():
    """The Energy and Optimization sub-step helpers."""
    assert orca_step.EnergyStep().description()["name"] == "Energy"
    assert orca_step.OptimizationStep().description()["name"] == "Optimization"


def test_main_node_has_subflowchart():
    """The main ORCA node owns a sub-flowchart."""
    node = orca_step.ORCA()
    assert node.subflowchart is not None
    assert str(type(node)) == "<class 'orca_step.orca.ORCA'>"


def test_energy_defaults():
    """Energy defaults: model chemistry on, DLPNO-CCSD(T)/def2-TZVP, AutoAux."""
    P = orca_step.EnergyParameters()
    assert P["use model chemistry"].value == "yes"
    assert P["method"].value == "DLPNO-CCSD(T)"
    assert P["basis"].value == "def2-TZVP"
    assert P["auxiliary basis"].value == "AutoAux"


def test_optimization_extends_energy():
    """Optimization is an Energy with the convergence control."""
    assert issubclass(orca_step.Optimization, orca_step.Energy)
    P = orca_step.OptimizationParameters()
    assert P["optimization convergence"].value == "NormalOpt"
    # Inherits the energy parameters
    assert P["method"].value == "DLPNO-CCSD(T)"


def test_keyword_line_explicit():
    """The explicit keyword line assembles method/basis/aux/extra."""
    node = orca_step.Energy()
    line = node.keyword_line(
        {
            "use model chemistry": "no",
            "method": "B3LYP",
            "basis": "def2-SVP",
            "basis source": "ORCA internal",
            "auxiliary basis": "AutoAux",
            "extra keywords": "TightSCF",
        }
    )
    assert line == "B3LYP def2-SVP AutoAux TightSCF"
    # 'none' aux is omitted
    line2 = node.keyword_line(
        {
            "use model chemistry": "no",
            "method": "HF",
            "basis": "6-31G*",
            "basis source": "ORCA internal",
            "auxiliary basis": "none",
            "extra keywords": "",
        }
    )
    assert line2 == "HF 6-31G*"


def test_keyword_line_bse_omits_basis():
    """With the Basis Set Exchange source, the basis name is left off the '!'
    line (it is supplied as an embedded file instead)."""
    node = orca_step.Energy()
    line = node.keyword_line(
        {
            "use model chemistry": "no",
            "method": "HF",
            "basis": "cc-pVDZ",
            "basis source": "Basis Set Exchange",
            "auxiliary basis": "AutoAux",
            "extra keywords": "TightSCF",
        }
    )
    assert line == "HF AutoAux TightSCF"


def test_keyword_line_gradients():
    """Requesting the 'gradients' result appends EnGrad to the keyword line."""
    node = orca_step.Energy()
    base = {
        "use model chemistry": "no",
        "method": "B3LYP",
        "basis": "def2-SVP",
        "basis source": "ORCA internal",
        "auxiliary basis": "none",
        "extra keywords": "",
    }
    assert "EnGrad" not in node.keyword_line(base)
    assert node.keyword_line({**base, "results": {"gradients": {}}}) == (
        "B3LYP def2-SVP EnGrad"
    )


def test_keyword_line_cbs_extrapolation():
    """CBS extrapolation replaces the fixed basis with ORCA's Extrapolate(...)."""
    node = orca_step.Energy()
    line = node.keyword_line(
        {
            "use model chemistry": "no",
            "method": "DLPNO-CCSD(T)",
            "basis": "def2-TZVP",  # ignored when extrapolating
            "basis source": "ORCA internal",
            "auxiliary basis": "AutoAux",
            "extra keywords": "",
            "basis set extrapolation": "2/3",
            "extrapolation family": "cc",
        }
    )
    assert line == "DLPNO-CCSD(T) Extrapolate(2/3,cc) AutoAux"


def test_cbs_extrapolation_blocks_gradients():
    """Requesting gradients with CBS extrapolation is a clear error -- ORCA has
    no gradient for an extrapolated energy."""
    node = orca_step.Energy()
    P = {
        "use model chemistry": "no",
        "method": "HF",
        "basis": "def2-SVP",
        "basis source": "ORCA internal",
        "auxiliary basis": "none",
        "extra keywords": "",
        "basis set extrapolation": "3/4",
        "extrapolation family": "def2",
        "results": {"gradients": {}},
    }
    with pytest.raises(RuntimeError, match="extrapolat"):
        node.keyword_line(P)


def test_optimization_ignores_cbs():
    """The Optimization step never extrapolates: CBS has no gradient, so even a
    hand-set extrapolation is ignored (the control is hidden in its GUI)."""
    node = orca_step.Optimization()
    line = node.keyword_line(
        {
            "use model chemistry": "no",
            "method": "HF",
            "basis": "def2-SVP",
            "basis source": "ORCA internal",
            "auxiliary basis": "none",
            "extra keywords": "",
            "basis set extrapolation": "2/3",  # would extrapolate on an Energy step
            "extrapolation family": "cc",
        }
    )
    assert "Extrapolate" not in line
    assert line == "HF def2-SVP"


def test_keyword_line_keepdensity():
    """Requesting the wavefunction adds 'keepdensity' (orca_2aim then makes wfx)."""
    node = orca_step.Energy()
    base = {
        "use model chemistry": "no",
        "method": "PBE0",
        "basis": "def2-SVP",
        "basis source": "ORCA internal",
        "auxiliary basis": "none",
        "extra keywords": "",
    }
    assert "keepdensity" not in node.keyword_line(base)
    line = node.keyword_line({**base, "save wavefunction": "yes"})
    assert "keepdensity" in line


def test_keyword_line_grid():
    """The integration-grid preset is appended; 'default' emits nothing."""
    node = orca_step.Energy()
    base = {
        "use model chemistry": "no",
        "method": "B3LYP",
        "basis": "def2-SVP",
        "basis source": "ORCA internal",
        "auxiliary basis": "none",
        "extra keywords": "",
    }
    assert node.keyword_line({**base, "grid": "default"}) == "B3LYP def2-SVP"
    assert node.keyword_line({**base, "grid": "DEFGRID3"}) == "B3LYP def2-SVP DEFGRID3"


def test_keyword_line_scf_convergence():
    """The SCF convergence preset is appended; 'default' emits nothing."""
    node = orca_step.Energy()
    base = {
        "use model chemistry": "no",
        "method": "HF",
        "basis": "def2-SVP",
        "basis source": "ORCA internal",
        "auxiliary basis": "none",
        "extra keywords": "",
    }
    assert node.keyword_line({**base, "scf convergence": "default"}) == "HF def2-SVP"
    assert (
        node.keyword_line({**base, "scf convergence": "TIGHTSCF"})
        == "HF def2-SVP TIGHTSCF"
    )


def test_scf_and_extra_keyword_defaults():
    """The SCF tolerance now has its own control (default TIGHTSCF); the extra-
    keywords default is empty so they do not double up."""
    P = orca_step.EnergyParameters()
    assert P["scf convergence"].value == "TIGHTSCF"
    assert P["extra keywords"].value == ""


def test_guess_and_checkpoint_defaults():
    """The SCF-guess/orbital-checkpoint/extra-blocks controls default to
    no-ops."""
    P = orca_step.EnergyParameters()
    assert P["initial guess"].value == "default"
    assert P["if wavefunction not found"].value == "Throw an error"
    assert P["save orbital checkpoint"].value == "no"
    assert P["checkpoint name"].value == "default"
    assert P["specified orbitals"].value == "default"
    assert P["extra blocks"].value == ""


def _fake_configuration(symbols=("Co",), charge=0, spin_multiplicity=4):
    """A minimal stand-in for a molsystem configuration, exposing just what
    '_auto_checkpoint_name' needs."""
    return SimpleNamespace(
        atoms=SimpleNamespace(symbols=list(symbols)),
        charge=charge,
        spin_multiplicity=spin_multiplicity,
    )


def _extra_input_base():
    """A minimal P dict that exercises extra_input's optional keys as no-ops,
    for the tests below to extend."""
    return {
        "use model chemistry": "no",
        "method": "HF",
        "basis": "def2-SVP",
        "basis source": "ORCA internal",
        "auxiliary basis": "none",
        "grid": "default",
        "scf convergence": "default",
        "extra keywords": "",
        "Hirshfeld charges": "no",
        "polarizability": "no",
    }


def test_extra_input_initial_guess():
    """'initial guess' adds a '%scf Guess ... end' block; 'default' emits
    nothing."""
    node = orca_step.Energy()
    blocks, _ = node.extra_input({**_extra_input_base(), "initial guess": "default"})
    assert blocks == ""
    blocks, _ = node.extra_input({**_extra_input_base(), "initial guess": "PModel"})
    assert blocks == "%scf\n  Guess PModel\nend"


def test_extra_input_rejects_unrecognized_guess():
    """A stale/hand-typed 'initial guess' that is not one of ORCA's guess
    keywords (nor 'default'/'Previous wavefunction'/'Specified orbitals')
    raises a clear error instead of being passed through to ORCA verbatim --
    ORCA rejects an unknown '%scf Guess' token with a bare, unhelpful "Invalid
    assignment in SCF block" parser error. Regression test for a value from
    before the 'Specified wavefunction' -> 'Specified orbitals' rename."""
    node = orca_step.Energy()
    P = {**_extra_input_base(), "initial guess": "Specified wavefunction"}
    with pytest.raises(RuntimeError, match="Specified wavefunction"):
        node.extra_input(P)


def test_extra_input_guess_and_sthresh_combine():
    """Guess and SThresh land in the same '%scf' block."""
    node = orca_step.Energy()
    P = {
        **_extra_input_base(),
        "initial guess": "PModel",
        "sthresh": "1.0e-07",
    }
    blocks, _ = node.extra_input(P)
    assert blocks == "%scf\n  Guess PModel\n  SThresh 1.000e-07\nend"


def test_extra_input_extra_blocks_verbatim():
    """'extra blocks' is appended verbatim, after the generated blocks."""
    node = orca_step.Energy()
    P = {**_extra_input_base(), "extra blocks": "%scf\n  MaxIter 400\nend"}
    blocks, _ = node.extra_input(P)
    assert blocks == "%scf\n  MaxIter 400\nend"


def test_auto_checkpoint_name():
    """The default checkpoint label comes from composition/charge/mult."""
    node = orca_step.Energy()
    assert node._auto_checkpoint_name(_fake_configuration()) == "Co_q0_m4"
    assert (
        node._auto_checkpoint_name(_fake_configuration(("H", "H", "O"), 0, 1))
        == "H2O_q0_m1"
    )


def test_resolve_checkpoint_path_default_auto_derives(tmp_path):
    """'default' (the field's own default) auto-derives the name from the
    system, landing under the job's 'checkpoints' folder."""
    node = orca_step.Energy()
    node.flowchart = SimpleNamespace(root_directory=str(tmp_path))
    path = node._resolve_checkpoint_path("default", _fake_configuration())
    assert path == tmp_path / "checkpoints" / "Co_q0_m4.gbw"


def test_resolve_checkpoint_path_bare_name_under_job_root(tmp_path):
    """A bare name lands under a fixed folder inside this job."""
    node = orca_step.Energy()
    node.flowchart = SimpleNamespace(root_directory=str(tmp_path))
    path = node._resolve_checkpoint_path("seed", _fake_configuration())
    assert path == tmp_path / "checkpoints" / "seed.gbw"


def test_resolve_checkpoint_path_absolute_name_used_as_is(tmp_path):
    """An absolute name is honored as given -- e.g. to keep a checkpoint
    outside this job and reuse it across separate flowchart runs."""
    node = orca_step.Energy()
    node.flowchart = SimpleNamespace(root_directory=str(tmp_path))
    outside = tmp_path.parent / "shared_cache" / "co_seed"
    path = node._resolve_checkpoint_path(str(outside), _fake_configuration())
    assert path == outside.with_suffix(".gbw")


def test_resolve_checkpoint_path_this_job_shorthand(tmp_path):
    """'job:seed' and 'job:///seed' both mean this job, same as a bare name."""
    node = orca_step.Energy()
    node.flowchart = SimpleNamespace(root_directory=str(tmp_path))
    expected = tmp_path / "checkpoints" / "seed.gbw"
    assert node._resolve_checkpoint_path("job:seed", _fake_configuration()) == expected
    assert (
        node._resolve_checkpoint_path("job:///seed", _fake_configuration()) == expected
    )


def _make_job_tree(tmp_path, this_job_no=1, other_job_no=53):
    """A fake Jobs/<project>/Job_NNNNNN tree for the cross-job tests."""
    jobs_root = tmp_path / "Jobs"
    this_job = jobs_root / "projects" / "default" / f"Job_{this_job_no:06d}"
    other_job = jobs_root / "projects" / "default" / f"Job_{other_job_no:06d}"
    this_job.mkdir(parents=True)
    other_job.mkdir(parents=True)
    return this_job, other_job


def test_resolve_checkpoint_path_other_job_requires_read_only(tmp_path):
    """A job cannot write into another job -- referencing one without
    read_only=True is a clear error, not a silent same-job fallback."""
    this_job, _ = _make_job_tree(tmp_path)
    node = orca_step.Energy()
    node.flowchart = SimpleNamespace(root_directory=str(this_job))
    with pytest.raises(ValueError, match="another job"):
        node._resolve_checkpoint_path("job://53/seed", _fake_configuration())


def test_resolve_checkpoint_path_other_job_explicit_name(tmp_path):
    """'job://<n>/<name>' reads an explicitly-named checkpoint from job n."""
    this_job, other_job = _make_job_tree(tmp_path)
    (other_job / "checkpoints").mkdir()
    (other_job / "checkpoints" / "my_seed.gbw").write_bytes(b"data")

    node = orca_step.Energy()
    node.flowchart = SimpleNamespace(root_directory=str(this_job))
    path = node._resolve_checkpoint_path(
        "job://53/my_seed", _fake_configuration(), read_only=True
    )
    assert path == other_job / "checkpoints" / "my_seed.gbw"


def test_resolve_checkpoint_path_other_job_default(tmp_path):
    """'job://<n>/default' picks up job n's own auto-derived name for this
    same system -- for when the user does not know what it resolved to."""
    this_job, other_job = _make_job_tree(tmp_path)
    (other_job / "checkpoints").mkdir()
    (other_job / "checkpoints" / "Co_q0_m4.gbw").write_bytes(b"data")

    node = orca_step.Energy()
    node.flowchart = SimpleNamespace(root_directory=str(this_job))
    path = node._resolve_checkpoint_path(
        "job://53/default", _fake_configuration(), read_only=True
    )
    assert path == other_job / "checkpoints" / "Co_q0_m4.gbw"


def test_extra_input_specified_orbitals_other_job(tmp_path):
    """End to end: 'specified orbitals' = 'job://<n>/default' reads job n's
    checkpoint through extra_input, without the caller needing read_only=True
    threaded through by hand -- extra_input passes it itself."""
    this_job, other_job = _make_job_tree(tmp_path)
    (other_job / "checkpoints").mkdir()
    (other_job / "checkpoints" / "Co_q0_m4.gbw").write_bytes(b"other-job-orbitals")

    node = orca_step.Energy()
    node.flowchart = SimpleNamespace(root_directory=str(this_job))
    node.get_system_configuration = lambda arg: (None, _fake_configuration())

    P = {
        **_extra_input_base(),
        "initial guess": "Specified orbitals",
        "specified orbitals": "job://53/default",
    }
    blocks, files = node.extra_input(P)
    assert "Guess MORead" in blocks
    # Not 'orca.gbw', which ORCA's guess program overwrites before reading it
    assert '%moinp "seamm_guess.gbw"' in blocks
    assert "orca.gbw" not in files
    assert files["seamm_guess.gbw"] == b"other-job-orbitals"


def test_find_previous_wavefunction_skips_nodes_without_one(tmp_path):
    """Walks past preceding nodes that left no 'orca.gbw' (e.g. a non-ORCA
    step) to the nearest one that did."""
    node = orca_step.Energy()
    (tmp_path / "with_gbw").mkdir()
    (tmp_path / "with_gbw" / "orca.gbw").write_bytes(b"data")
    (tmp_path / "without_gbw").mkdir()

    class _Node:
        def __init__(self, directory):
            self.directory = directory

    node.previous_nodes = lambda: [
        _Node(str(tmp_path / "without_gbw")),
        _Node(str(tmp_path / "with_gbw")),
    ]
    found = node._find_previous_wavefunction()
    assert found == tmp_path / "with_gbw" / "orca.gbw"


class _FakeNode:
    """A stand-in for a flowchart node: a directory, the nodes before it, the
    step it belongs to, and optionally a sub-flowchart of its own."""

    def __init__(self, directory=None, previous=(), parent=None, substeps=None):
        self.directory = directory
        self._previous = list(previous)
        self.parent = parent
        if substeps is not None:
            self.subflowchart = SimpleNamespace(get_nodes=lambda: list(substeps))

    def previous_nodes(self):
        return self._previous


def test_find_previous_wavefunction_in_an_earlier_orca_step(tmp_path):
    """From the first sub-step of an ORCA step, 'Previous wavefunction' reaches
    the last sub-step of the ORCA step before it (SEAMM job 6222: 3.1 found
    nothing although 2/1, 2/2 and 2/3 had orbitals)."""
    for name in ("2-1", "2-2", "2-3"):
        (tmp_path / name).mkdir()
        (tmp_path / name / "orca.gbw").write_bytes(name.encode())
    start_2 = _FakeNode(str(tmp_path / "2-0"))
    substeps_2 = [start_2] + [_FakeNode(str(tmp_path / f"2-{i}")) for i in (1, 2, 3)]
    orca_2 = _FakeNode(str(tmp_path / "2"), substeps=substeps_2)
    smiles = _FakeNode(str(tmp_path / "1"))
    orca_3 = _FakeNode(str(tmp_path / "3"), previous=[orca_2, smiles])

    node = orca_step.Energy()
    node.previous_nodes = lambda: [_FakeNode(str(tmp_path / "3-0"))]
    node.parent = orca_3
    assert node._find_previous_wavefunction() == tmp_path / "2-3" / "orca.gbw"

    # The latest sub-step that left orbitals
    (tmp_path / "2-3" / "orca.gbw").unlink()
    assert node._find_previous_wavefunction() == tmp_path / "2-2" / "orca.gbw"


def test_find_previous_wavefunction_prefers_its_own_orca_step(tmp_path):
    """An earlier sub-step of the same ORCA step is nearer than any earlier ORCA
    step."""
    for name in ("2-3", "3-1"):
        (tmp_path / name).mkdir()
        (tmp_path / name / "orca.gbw").write_bytes(name.encode())
    orca_2 = _FakeNode(str(tmp_path / "2"), substeps=[_FakeNode(str(tmp_path / "2-3"))])
    orca_3 = _FakeNode(str(tmp_path / "3"), previous=[orca_2])
    node = orca_step.Energy()
    node.previous_nodes = lambda: [_FakeNode(str(tmp_path / "3-1"))]
    node.parent = orca_3
    assert node._find_previous_wavefunction() == tmp_path / "3-1" / "orca.gbw"


def test_find_previous_wavefunction_none_without_flowchart():
    """A standalone node (no flowchart, as in most of these tests) has no
    graph to walk, so this returns None rather than raising."""
    node = orca_step.Energy()
    assert node._find_previous_wavefunction() is None


def test_extra_input_previous_wavefunction_found(tmp_path):
    """'initial guess' = 'Previous wavefunction' reads the file found by
    '_find_previous_wavefunction', via '%moinp' + 'Guess MORead'."""
    node = orca_step.Energy()
    (tmp_path / "orca.gbw").write_bytes(b"prev-step-orbitals")

    class _PrevNode:
        directory = str(tmp_path)

    node.previous_nodes = lambda: [_PrevNode()]
    P = {**_extra_input_base(), "initial guess": "Previous wavefunction"}
    blocks, files = node.extra_input(P)
    assert '%moinp "seamm_guess.gbw"' in blocks
    assert "Guess MORead" in blocks
    assert files["seamm_guess.gbw"] == b"prev-step-orbitals"


def test_extra_input_previous_wavefunction_missing_raises():
    """The default fallback ('Throw an error') fails loudly when there is
    nothing to read -- an explicit wavefunction request that cannot be
    honored is a configuration problem, not something to paper over."""
    node = orca_step.Energy()
    node.previous_nodes = lambda: []
    P = {**_extra_input_base(), "initial guess": "Previous wavefunction"}
    with pytest.raises(RuntimeError, match="no earlier ORCA step"):
        node.extra_input(P)


def test_extra_input_previous_wavefunction_missing_uses_fallback_guess():
    """Setting 'if wavefunction not found' to a 'Use ... guess' choice makes
    this safe to leave on even when nothing is there yet."""
    node = orca_step.Energy()
    node.previous_nodes = lambda: []
    P = {
        **_extra_input_base(),
        "initial guess": "Previous wavefunction",
        "if wavefunction not found": "Use PModel guess",
    }
    blocks, files = node.extra_input(P)
    assert blocks == "%scf\n  Guess PModel\nend"
    assert "orca.gbw" not in files


def test_extra_input_specified_wavefunction_found(tmp_path):
    """'initial guess' = 'Specified orbitals' reads the file named by
    'specified orbitals'."""
    node = orca_step.Energy()
    node.flowchart = SimpleNamespace(root_directory=str(tmp_path))
    node.get_system_configuration = lambda arg: (None, _fake_configuration())
    checkpoint = tmp_path / "checkpoints" / "Co_q0_m4.gbw"
    checkpoint.parent.mkdir(parents=True)
    checkpoint.write_bytes(b"specified-orbitals-data")

    P = {**_extra_input_base(), "initial guess": "Specified orbitals"}
    blocks, files = node.extra_input(P)
    assert '%moinp "seamm_guess.gbw"' in blocks
    assert "Guess MORead" in blocks
    assert files["seamm_guess.gbw"] == b"specified-orbitals-data"


def test_extra_input_specified_wavefunction_missing_raises(tmp_path):
    node = orca_step.Energy()
    node.flowchart = SimpleNamespace(root_directory=str(tmp_path))
    node.get_system_configuration = lambda arg: (None, _fake_configuration())
    P = {**_extra_input_base(), "initial guess": "Specified orbitals"}
    with pytest.raises(RuntimeError, match="Specified orbitals"):
        node.extra_input(P)


def test_extra_input_specified_wavefunction_missing_uses_fallback_guess(tmp_path):
    node = orca_step.Energy()
    node.flowchart = SimpleNamespace(root_directory=str(tmp_path))
    node.get_system_configuration = lambda arg: (None, _fake_configuration())
    P = {
        **_extra_input_base(),
        "initial guess": "Specified orbitals",
        "if wavefunction not found": "Use default guess",
    }
    blocks, files = node.extra_input(P)
    assert blocks == ""
    assert "orca.gbw" not in files


def test_extra_input_specified_orbitals_custom_name(tmp_path):
    """A named (non-'default') 'specified orbitals' is resolved the same way
    as 'checkpoint name' -- a bare name under this job's 'checkpoints'."""
    node = orca_step.Energy()
    node.flowchart = SimpleNamespace(root_directory=str(tmp_path))
    node.get_system_configuration = lambda arg: (None, _fake_configuration())
    checkpoint = tmp_path / "checkpoints" / "my_seed.gbw"
    checkpoint.parent.mkdir(parents=True)
    checkpoint.write_bytes(b"named-seed-data")

    P = {
        **_extra_input_base(),
        "initial guess": "Specified orbitals",
        "specified orbitals": "my_seed",
    }
    blocks, files = node.extra_input(P)
    assert files["seamm_guess.gbw"] == b"named-seed-data"


def test_checkpoint_save_then_specified_wavefunction_round_trip(tmp_path):
    """A run that saves a checkpoint (via 'save orbital checkpoint') leaves a
    file that a *later run of the same node* -- e.g. the next iteration of a
    Loop over basis sets, which gets its own 'self.directory' -- picks up via
    'initial guess' = 'Specified orbitals'. This is the mechanism that
    'Previous wavefunction' (a graph walk) cannot provide, since it cannot
    reach across loop iterations."""
    node = orca_step.Energy()
    node.flowchart = SimpleNamespace(root_directory=str(tmp_path))
    node.get_system_configuration = lambda arg: (None, _fake_configuration())

    # The first (small-basis) loop iteration's run directory + output.
    node._id = ("iter_1",)
    Path(node.directory).mkdir()
    (Path(node.directory) / "orca.gbw").write_bytes(b"small-basis-orbitals")
    node._save_orbital_checkpoint(
        {**_extra_input_base(), "save orbital checkpoint": "yes"}
    )

    checkpoint = tmp_path / "checkpoints" / "Co_q0_m4.gbw"
    assert checkpoint.read_bytes() == b"small-basis-orbitals"

    # The next (larger-basis) iteration: a different directory, same node.
    node._id = ("iter_2",)
    blocks, files = node.extra_input(
        {**_extra_input_base(), "initial guess": "Specified orbitals"}
    )
    assert files["seamm_guess.gbw"] == b"small-basis-orbitals"
    assert "Guess MORead" in blocks


def test_basis_name_forms():
    """The basis name is extracted whether the value arrives as the dict (run
    pass), its string repr (the pre-run description pass), or a plain name."""
    E = orca_step.Energy
    assert E._basis_name({"name": "$basis", "elements": []}) == "$basis"
    assert E._basis_name("{'name': '$basis', 'elements': []}") == "$basis"
    assert E._basis_name("def2-SVP") == "def2-SVP"


def test_basis_variable_expansion(monkeypatch):
    """A $variable typed into the basis field is expanded against the flowchart
    variables (the basis is a special dict parameter, so SEAMM does not expand
    it the way it does ordinary string parameters)."""
    import seamm
    from seamm.variables import Variables

    monkeypatch.setattr(seamm, "flowchart_variables", Variables(basis="def2-SVP"))
    node = orca_step.Energy()
    assert node._expand_variables("$basis") == "def2-SVP"
    assert node._expand_variables("def2-TZVP") == "def2-TZVP"  # plain name unchanged
    line = node.keyword_line(
        {
            "use model chemistry": "no",
            "method": "HF",
            "basis": {"name": "$basis", "elements": []},
            "basis source": "ORCA internal",
            "auxiliary basis": "none",
            "extra keywords": "",
        }
    )
    assert line == "HF def2-SVP"


def test_parse_gradients_engrad(tmp_path):
    """The gradient is read from orca.engrad as an [n_atoms, 3] array (E_h/bohr)."""
    (tmp_path / "orca.engrad").write_text(
        "#\n# Number of atoms\n#\n 2\n"
        "#\n# The current total energy in Eh\n#\n   -1.5\n"
        "#\n# The current gradient in Eh/bohr\n#\n"
        "   0.1\n   0.2\n   0.3\n  -0.1\n  -0.2\n  -0.3\n"
        "#\n# The atomic numbers and current coordinates in Bohr\n#\n"
        "  1   0.0 0.0 0.0\n  1   0.0 0.0 1.4\n"
    )
    grad = orca_step.Energy._parse_gradients(orca_step.Energy(), tmp_path)
    assert grad == [[0.1, 0.2, 0.3], [-0.1, -0.2, -0.3]]


def test_bse_shorthand_forces_bse():
    """A 'bse:NAME' basis forces the Basis Set Exchange even when the source
    toggle is 'ORCA internal': the name is dropped from the '!' line (embedded
    as a file) and the shorthand strips to the bare basis name."""
    node = orca_step.Energy()
    P = {
        "use model chemistry": "no",
        "method": "HF",
        "basis": "bse:cc-pVDZ",
        "basis source": "ORCA internal",
        "auxiliary basis": "none",
        "extra keywords": "",
    }
    assert node._using_bse(P)
    assert node._strip_bse("bse:cc-pVDZ") == "cc-pVDZ"
    assert node._strip_bse("def2-SVP") == "def2-SVP"
    assert node.keyword_line(P) == "HF"


def test_bse_basis_file():
    """The BSE basis file is ORCA-format ($DATA/$END) for the requested
    elements, with no '!'-comment header."""
    content = orca_step.Energy._bse_basis_file("cc-pVDZ", [1, 8])
    assert "$DATA" in content
    assert not content.lstrip().startswith("!")  # header omitted
    assert "OXYGEN" in content.upper()


def test_get_model_chemistry_options():
    """ORCA advertises ORCA:<type>@<method>/<basis>; nothing for periodic. The
    full list includes methods without an analytic gradient (e.g.
    DLPNO-CCSD(T)); mdi_only keeps only the MDI-drivable subset."""
    opts = orca_step.ORCAStep().get_model_chemistry_options()
    key = "ORCA:QC@DLPNO-CCSD(T)/def2-TZVP"
    assert key in opts
    assert opts[key]["method"] == "DLPNO-CCSD(T)"
    assert opts[key]["basis"] == "def2-TZVP"
    assert opts[key]["type"] == "QC"
    assert orca_step.ORCAStep().get_model_chemistry_options(periodic_only=True) == {}
    # mdi_only now returns the analytic-gradient subset (non-empty), and it is a
    # strict subset of the full list.
    mdi = orca_step.ORCAStep().get_model_chemistry_options(mdi_only=True)
    assert 0 < len(mdi) < len(opts)


def _stub_model_chemistry(node, mc):
    """Make the node read `mc` as the global model chemistry, without needing
    the flowchart-variable store that only exists during a real run.
    """
    node.variable_exists = lambda v: True
    node.get_variable = lambda v: mc


def test_consume_model_chemistry():
    """An ORCA-owned model chemistry yields the right keyword line."""
    node = orca_step.Energy()
    _stub_model_chemistry(
        node,
        {
            "level": "ORCA:DFT@B3LYP/def2-TZVP",
            "owner": "ORCA",
            "type": "DFT",
            "method": "B3LYP",
            "basis": "def2-TZVP",
        },
    )
    line = node.keyword_line(
        {
            "use model chemistry": "yes",
            "method": "IGNORED",
            "basis": "IGNORED",
            "basis source": "ORCA internal",
            "auxiliary basis": "AutoAux",
            "extra keywords": "TightSCF",
        }
    )
    assert line == "B3LYP def2-TZVP AutoAux TightSCF"


def test_consume_model_chemistry_aliased_functional():
    """A '/'-aliased DFT functional from the model chemistry is translated back
    to the real ORCA keyword on the '!' line."""
    node = orca_step.Energy()
    _stub_model_chemistry(
        node,
        {
            "level": "ORCA:DFT@REVDSD-PBEP86-D4_2021/def2-TZVP",
            "owner": "ORCA",
            "type": "DFT",
            "method": "REVDSD-PBEP86-D4_2021",  # aliased ('/' -> '_')
            "basis": "def2-TZVP",
        },
    )
    line = node.keyword_line(
        {
            "use model chemistry": "yes",
            "method": "IGNORED",
            "basis": "IGNORED",
            "basis source": "ORCA internal",
            "auxiliary basis": "AutoAux",
            "extra keywords": "TightSCF",
        }
    )
    assert line == "REVDSD-PBEP86-D4/2021 def2-TZVP AutoAux TightSCF"


def test_consume_rejects_foreign_owner():
    """A model chemistry owned by another program is rejected clearly."""
    node = orca_step.Energy()
    _stub_model_chemistry(
        node,
        {
            "level": "MOPAC:SQM@PM6",
            "owner": "MOPAC",
            "type": "SQM",
            "method": "PM6",
            "basis": "",
        },
    )
    with pytest.raises(RuntimeError, match="MOPAC"):
        node.keyword_line(
            {
                "use model chemistry": "yes",
                "method": "X",
                "basis": "Y",
                "auxiliary basis": "none",
                "extra keywords": "",
            }
        )


def test_model_string_explicit_dft():
    """The explicit (non-model-chemistry) path composes 'type@method/basis'."""
    node = orca_step.Energy()
    P = {
        "use model chemistry": "no",
        "method": "DFT",
        "functional": "B3LYP",
        "basis": "def2-SVP",
        "basis set extrapolation": "none",
    }
    assert node._model_string(P) == "DFT@B3LYP/def2-SVP"


@pytest.mark.parametrize(
    "functional, extra, expected",
    [
        ("PBE0", "D4", "PBE0-D4"),
        ("PBE0", "DEFGRID3 d4", "PBE0-D4"),
        ("B3LYP", "D3BJ", "B3LYP-D3BJ"),
        ("B3LYP", "D3", "B3LYP-D3BJ"),  # ORCA's D3 is D3BJ
        ("B2PLYP", "D3ZERO", "B2PLYP-D3ZERO"),
        ("PBE0", "TightOpt", "PBE0"),
        ("PBE0", "", "PBE0"),
        ("WB97X-D3", "D4", "WB97X-D3"),  # already has its own
        ("WB97X-V", "D4", "WB97X-V"),
        ("REVDSD-PBEP86-D4/2021", "D4", "REVDSD-PBEP86-D4_2021"),
    ],
)
def test_model_string_dispersion_from_extra_keywords(functional, extra, expected):
    """A dispersion correction given in the extra keywords is part of the
    label, as when it comes with the Model Chemistry ("PBE0-D4")."""
    node = orca_step.Energy()
    P = {
        "use model chemistry": "no",
        "method": "DFT",
        "functional": functional,
        "basis": "def2-TZVPP",
        "basis set extrapolation": "none",
        "extra keywords": extra,
    }
    assert node._model_string(P) == f"DFT@{expected}/def2-TZVPP"


def test_model_string_dispersion_not_added_to_non_dft():
    node = orca_step.Energy()
    P = {
        "use model chemistry": "no",
        "method": "HF",
        "basis": "6-31G*",
        "basis set extrapolation": "none",
        "extra keywords": "D3BJ",
    }
    assert node._model_string(P) == "QC@HF/6-31G*"


def test_model_string_explicit_non_dft():
    """A non-DFT method (e.g. HF) is typed from metadata['methods']."""
    node = orca_step.Energy()
    P = {
        "use model chemistry": "no",
        "method": "HF",
        "basis": "6-31G*",
        "basis set extrapolation": "none",
    }
    assert node._model_string(P) == "QC@HF/6-31G*"


def test_model_string_aliases_slash_in_functional():
    """A functional keyword containing '/' (e.g. revDSD-PBEP86-D4/2021) is
    aliased ('/' -> '_') so the composed string carries only the one '/'
    that separates method from basis."""
    node = orca_step.Energy()
    P = {
        "use model chemistry": "no",
        "method": "DFT",
        "functional": "REVDSD-PBEP86-D4/2021",
        "basis": "def2-QZVPP",
        "basis set extrapolation": "none",
    }
    assert node._model_string(P) == "DFT@REVDSD-PBEP86-D4_2021/def2-QZVPP"


def test_model_string_from_model_chemistry():
    """When consuming a global model chemistry, the type comes from the
    advertised model chemistry, not the (ignored) explicit parameters."""
    node = orca_step.Energy()
    _stub_model_chemistry(
        node,
        {
            "level": "ORCA:DFT@B3LYP/def2-TZVP",
            "owner": "ORCA",
            "type": "DFT",
            "method": "B3LYP",
            "basis": "def2-TZVP",
        },
    )
    P = {
        "use model chemistry": "yes",
        "method": "IGNORED",
        "basis": "IGNORED",
        "basis set extrapolation": "none",
    }
    assert node._model_string(P) == "DFT@B3LYP/def2-TZVP"


def test_bibliography_loads_libraries():
    """data/references.bib parses and the support-library + BSE entries load."""
    node = orca_step.Energy()
    assert "libint2" in node._bibliography
    assert "libxc" in node._bibliography
    assert "bse" in node._bibliography  # cited only when BSE supplies the basis


def test_dft_functional_citations():
    """DFT functionals map to citation keys that exist in the bibliography
    (bibtex in references.bib, keys in metadata -- no duplication)."""
    node = orca_step.Energy()
    funcs = orca_step.metadata["dft functionals"]
    assert {"B3LYP", "PBE0", "M062X"} <= set(funcs)
    for fkey in ("B3LYP", "PBE0"):
        assert funcs[fkey]  # has at least one citation key
        for key in funcs[fkey]:
            assert key in node._bibliography


def test_metadata_methods_and_bases():
    """Metadata exposes methods (incl. DLPNO-CCSD(T)) and the basis families."""
    assert "DLPNO-CCSD(T)" in orca_step.metadata["methods"]
    bases = orca_step.metadata["basis sets"]
    assert "def2-TZVP" in bases and "cc-pVTZ" in bases and "6-311++G**" in bases


def test_keyword_line_dft_functional():
    """With method 'DFT' the '!' keyword is the chosen functional, not 'DFT'."""
    node = orca_step.Energy()
    line = node.keyword_line(
        {
            "use model chemistry": "no",
            "method": "DFT",
            "functional type": "global double-hybrid",
            "functional": "REVDSD-PBEP86-D4/2021",
            "basis": "def2-TZVP",
            "basis source": "ORCA internal",
            "auxiliary basis": "AutoAux",
            "extra keywords": "TightSCF",
        }
    )
    assert line == "REVDSD-PBEP86-D4/2021 def2-TZVP AutoAux TightSCF"


def test_gradient_keyword_analytic_vs_numeric():
    """Analytic-gradient functionals get EnGrad; wB97M(2) and (DLPNO-)CCSD(T)
    have no analytic gradient, so they get 'EnGrad NumGrad' -- NumGrad alone
    makes ORCA run a plain single point with no gradient at all."""
    node = orca_step.Energy()
    base = {
        "use model chemistry": "no",
        "basis": "def2-SVP",
        "basis source": "ORCA internal",
        "auxiliary basis": "none",
        "extra keywords": "",
        "results": {"gradients": {}},
    }
    # Analytic double hybrid -> EnGrad.
    analytic = node.keyword_line(
        {
            **base,
            "method": "DFT",
            "functional type": "global double-hybrid",
            "functional": "B2PLYP",
        }
    )
    assert "EnGrad" in analytic and "NumGrad" not in analytic
    # Non-self-consistent wB97M(2) -> NumGrad.
    numeric = node.keyword_line(
        {
            **base,
            "method": "DFT",
            "functional type": "range-separated double-hybrid",
            "functional": "WB97M(2)",
        }
    )
    assert "EnGrad NumGrad" in numeric
    # DLPNO-CCSD(T): no analytic (T) gradient -> NumGrad.
    cc = node.keyword_line({**base, "method": "DLPNO-CCSD(T)"})
    assert "EnGrad NumGrad" in cc


def test_metadata_functionals_catalog():
    """The functional catalog carries category, gradient availability, and
    citation keys, and drives the DFT method (no per-functional method entries)."""
    md = orca_step.metadata
    funcs = md["functionals"]
    # The old JSON is gone; the catalog lives in metadata now.
    assert len(funcs) > 100
    assert {"B3LYP", "REVDSD-PBEP86-D4/2021", "WB97M(2)"} <= set(funcs)
    # Every functional's category is one of the declared categories.
    cats = set(md["functional categories"])
    assert all(rec["category"] in cats for rec in funcs.values())
    # Only the non-self-consistent double hybrids are numeric-gradient.
    # Double hybrids without a (working) analytic gradient in ORCA 6.1.1 are
    # numeric-gradient; every other functional gave an EnGrad gradient.
    numeric = {n for n, r in funcs.items() if r["gradients"] == "numeric"}
    assert numeric == {
        "WB97M(2)",
        "WB97X-2",
        "PWPB95",
        "DSD-PBEB95",
        "KPR2SCAN50",
        "WPR2SCAN50",
    }
    assert "KPR2SCAN" not in funcs  # not an ORCA keyword; KPR2SCAN50 is
    # DFT is now a single method; the functional is chosen separately.
    assert "DFT" in md["methods"]
    assert "B3LYP" not in md["methods"] and "B3LYP" in funcs
    # The citation alias still resolves keys that exist in the bibliography.
    assert funcs["B3LYP"]["citations"] == md["dft functionals"]["B3LYP"]


def test_results_have_registered_properties():
    """Every DB-storable result declares a 'property' whose template is
    registered in data/properties.csv (so store_results can create it)."""
    import csv as _csv
    import importlib.resources

    md = orca_step.metadata
    csv_path = importlib.resources.files("orca_step") / "data" / "properties.csv"
    registered = set()
    with csv_path.open(encoding="utf-8") as fh:
        for record in _csv.DictReader(fh):
            registered.add(record["Property"])

    # Results that must now be storable to the database.
    for key in ("gradients", "dipole moment", "mulliken charges", "energy"):
        assert "property" in md["results"][key], f"{key} is missing a property"

    # Every declared property template must be registered in the CSV.
    for key, entry in md["results"].items():
        if "property" in entry:
            assert entry["property"] in registered, f"{key}: {entry['property']}"


def test_dehumanize_bytes():
    """The memory-string parser handles SI, binary, bare-number, and bad input."""
    from orca_step.orca_base import _dehumanize_bytes

    assert _dehumanize_bytes("1000") == 1000
    assert _dehumanize_bytes("2 GB") == 2_000_000_000
    assert _dehumanize_bytes("512MB") == 512_000_000
    assert _dehumanize_bytes("1Gi") == 1024**3
    import pytest

    with pytest.raises(ValueError):
        _dehumanize_bytes("lots of memory")


def test_model_chemistry_advertises_functionals():
    """DFT functionals are advertised as model chemistries; keywords containing
    '/' are aliased with '_', and the alias round-trips to the real keyword."""
    opts = orca_step.ORCAStep.get_model_chemistry_options()

    # A plain functional is advertised under its own name.
    assert any(k.startswith("ORCA:DFT@B3LYP/") for k in opts)
    # A '/'-containing functional is aliased (no reserved '/' inside the method).
    assert any("REVDSD-PBEP86-D4_2021" in k for k in opts)
    assert not any("@REVDSD-PBEP86-D4/2021/" in k for k in opts)
    # Non-DFT methods are still advertised.
    assert any(k.startswith("ORCA:QC@DLPNO-CCSD(T)/") for k in opts)

    # The alias round-trips; non-aliased methods pass through unchanged.
    assert (
        orca_step.mc_method_unalias("REVDSD-PBEP86-D4_2021") == "REVDSD-PBEP86-D4/2021"
    )
    assert orca_step.mc_method_unalias("B3LYP") == "B3LYP"
    assert orca_step.mc_method_unalias("DLPNO-CCSD(T)") == "DLPNO-CCSD(T)"


def test_library_path_vars():
    """The MPI library path is exported for parallel runs, prepended to any
    existing value, and skipped for serial runs or when unset."""
    from orca_step.orca_base import _library_path_vars

    # Serial or no path -> nothing to set.
    assert _library_path_vars(1, "/opt/openmpi/lib") == []
    assert _library_path_vars(4, "") == []

    # Parallel with a path -> both loader variables, no prior value.
    pairs = dict(_library_path_vars(4, "/opt/openmpi/lib", environ={}))
    assert pairs["DYLD_LIBRARY_PATH"] == "/opt/openmpi/lib"
    assert pairs["LD_LIBRARY_PATH"] == "/opt/openmpi/lib"

    # An existing value is preserved after the new directory.
    pairs = dict(
        _library_path_vars(4, "/opt/openmpi/lib", environ={"DYLD_LIBRARY_PATH": "/x"})
    )
    assert pairs["DYLD_LIBRARY_PATH"] == "/opt/openmpi/lib:/x"


def test_mpi_env_disables_binding_for_parallel_runs(monkeypatch):
    """Concurrent ORCA jobs must not fight over the same one or two cores.

    ORCA spawns its own mpirun internally, so the only way to reach its
    binding policy is via the OMPI_MCA_* environment variable spelling of
    ``--bind-to none``. Without it, OpenMPI's default binding policy has no
    knowledge of other concurrently-running ORCA jobs and every independent
    mpirun invocation binds its ranks starting from the same low-numbered
    cores. Serial runs need no MPI at all, so binding is left untouched.
    Under SLURM a real scheduler already isolates the job's cores (cgroups),
    so the override is skipped there -- same SLURM_JOB_ID check seamm_exec
    uses for its in_situ auto-detection."""
    monkeypatch.delenv("SLURM_JOB_ID", raising=False)
    node = orca_step.Energy()
    config = {"code": "/usr/bin/orca"}

    env, _ = node._mpi_env(4, config)
    assert env["OMPI_MCA_hwloc_base_binding_policy"] == "none"

    env, _ = node._mpi_env(1, config)
    assert "OMPI_MCA_hwloc_base_binding_policy" not in env

    monkeypatch.setenv("SLURM_JOB_ID", "12345")
    env, _ = node._mpi_env(4, config)
    assert "OMPI_MCA_hwloc_base_binding_policy" not in env


def _run_seamm_exec_format_loop(command, **config):
    """Reproduce seamm_exec.local.Local.exec()'s own variable-substitution
    loop (``local.py``, ~line 119): calls ``.format(**config)`` repeatedly
    *until the output stops changing*, to resolve nested ``{...}``
    references. Real regression coverage for the bug this guards against
    needs this exact loop, not a single ``.format()`` call -- a single call
    can't tell the difference between text that survives one pass and text
    that only survives one pass (doubled braces do the latter, and still
    raise ``KeyError`` on the loop's second iteration; confirmed for real
    on TinkerCliffs)."""
    tmp = command
    while True:
        command = tmp.format(**config)
        if tmp == command:
            return command
        tmp = command


def test_mpi_env_lib_prefix_prepends_at_shell_runtime(monkeypatch):
    """``lib_prefix``'s export lines must not bake in a Python-time
    snapshot of LD_LIBRARY_PATH/DYLD_LIBRARY_PATH.

    A code installed via ``installation = modules`` (seamm_exec's
    ``Local.exec()``) runs ``module load ...`` *earlier in the same
    generated shell script* -- something Python's own ``os.environ`` can't
    see yet when ``_mpi_env`` runs. A static ``export VAR=<value>;`` line
    would silently discard whatever that module load just added (this is
    exactly what broke a real parallel ORCA run on TinkerCliffs: ORCA's own
    liborca_tools_*.so vanished from LD_LIBRARY_PATH). The generated line
    must instead expand ``$VAR`` at the point it actually runs, so it
    stacks on top of whatever is set by then.

    Deliberately brace-free (an ``if``/``then``/``else``, not
    ``${VAR:+...}`` parameter expansion): ``seamm_exec.local.Local.exec()``
    runs the whole command through its own ``.format(**config, **ce)``, in
    a loop *until the output stops changing* (for its ``{code}``-style
    placeholders) -- a single-braced ``${VAR:+...}`` survives exactly one
    pass; even doubling the braces only buys one extra pass before the
    same ``KeyError`` on the next iteration (both confirmed for real on
    TinkerCliffs -- this test reproduces that exact loop via
    ``_run_seamm_exec_format_loop``, not a single ``.format()`` call, so it
    would have caught both prior broken attempts)."""
    monkeypatch.delenv("SLURM_JOB_ID", raising=False)
    node = orca_step.Energy()
    config = {"code": "/usr/bin/orca", "library-path": "/opt/openmpi/lib"}

    _, lib_prefix = node._mpi_env(4, config)
    joined = " ".join(lib_prefix)

    assert "export LD_LIBRARY_PATH=" in joined
    assert "export DYLD_LIBRARY_PATH=" in joined
    # No braces at all -- immune to seamm_exec's .format() loop regardless
    # of how many passes it runs.
    assert "{" not in joined
    assert "}" not in joined

    # Survives seamm_exec's real repeat-until-stable .format() loop intact.
    formatted = _run_seamm_exec_format_loop(joined, **config)
    assert 'if [ -n "$LD_LIBRARY_PATH" ]; then' in formatted
    assert "export LD_LIBRARY_PATH=/opt/openmpi/lib:$LD_LIBRARY_PATH;" in formatted
    assert 'if [ -n "$DYLD_LIBRARY_PATH" ]; then' in formatted
    assert "export DYLD_LIBRARY_PATH=/opt/openmpi/lib:$DYLD_LIBRARY_PATH;" in formatted


# --- MDI engine wrapper (data/orca_mdi.py) ---------------------------------


def test_orca_mdi_input():
    """The engine input is a single-point EnGrad job; %pal appears only in
    parallel; the geometry is written in Angstrom."""
    mod = _load_orca_mdi()
    text = mod.orca_input(
        "B3LYP AutoAux",
        "def2-SVP",
        0,
        1,
        ["O", "H", "H"],
        [[0.0, 0.0, 0.0], [0.0, 0.0, 0.96], [0.9, 0.0, -0.3]],
        ncores=1,
    )
    assert text.startswith("! B3LYP AutoAux def2-SVP TIGHTSCF DEFGRID3 EnGrad")
    assert "* xyz 0 1" in text and text.rstrip().endswith("*")
    assert "%pal" not in text
    assert "%pal nprocs 4 end" in mod.orca_input(
        "HF", "def2-SVP", 0, 1, ["H", "H"], [[0, 0, 0], [0, 0, 0.74]], ncores=4
    )


def test_orca_mdi_parse_energy_and_gradient():
    """Parse the final energy (last match) and the engrad gradient array."""
    mod = _load_orca_mdi()
    out = (
        "FINAL SINGLE POINT ENERGY   -76.100000\n"
        "...\nFINAL SINGLE POINT ENERGY   -76.400000\n"
    )
    assert mod.parse_energy(out) == -76.4
    assert mod.parse_energy("nothing here") is None

    engrad = (
        "#\n# Number of atoms\n#\n 2\n"
        "#\n# The current total energy in Eh\n#\n  -1.500000\n"
        "#\n# The current gradient in Eh/bohr\n#\n"
        " 0.1\n 0.2\n 0.3\n -0.1\n -0.2\n -0.3\n"
        "#\n# coordinates in Bohr\n#\n 8 0.0 0.0 0.0\n 1 0.0 0.0 1.4\n"
    )
    grad = mod.parse_engrad(engrad, 2)
    assert grad.tolist() == [[0.1, 0.2, 0.3], [-0.1, -0.2, -0.3]]


def test_orca_mdi_hessian_input():
    """The MDI Hessian input requests an analytic Hessian (AnFreq)."""
    mod = _load_orca_mdi()
    text = mod.orca_hessian_input(
        "HF", "def2-SVP", 0, 1, ["H", "H"], [[0, 0, 0], [0, 0, 0.74]], ncores=1
    )
    assert text.startswith("! HF def2-SVP TIGHTSCF DEFGRID3 AnFreq")
    assert "* xyz 0 1" in text


def test_orca_mdi_parse_hessian():
    """Parse the ORCA .hess $hessian block, including its 5-column blocking."""
    mod = _load_orca_mdi()
    hess = (
        "$orca_hessian_file\n\n$hessian\n6\n"
        "        0      1      2      3      4\n"
        "  0   1.0    0.1    0.0    0.0    0.0\n"
        "  1   0.1    2.0    0.0    0.0    0.0\n"
        "  2   0.0    0.0    3.0    0.0    0.0\n"
        "  3   0.0    0.0    0.0    4.0    0.0\n"
        "  4   0.0    0.0    0.0    0.0    5.0\n"
        "  5   0.0    0.0    0.0    0.0    0.0\n"
        "        5\n"
        "  0   0.0\n  1   0.0\n  2   0.0\n  3   0.0\n  4   0.0\n  5   6.0\n"
        "$end\n"
    )
    H = mod.parse_hessian(hess, 2)  # 2 atoms -> 6x6
    assert H.shape == (6, 6)
    assert H[0, 0] == 1.0 and H[5, 5] == 6.0
    assert H[0, 1] == 0.1 and H[1, 0] == 0.1  # off-diagonal, both blocks


def test_method_has_analytic_hessian():
    """Analytic Hessian: yes for HF and ordinary DFT; no for double hybrids, MP2 and
    RI-MP2 (analytic gradient, no analytic Hessian: ORCA 6.1.1 refuses AnFreq) and
    (DLPNO-)CCSD(T)."""
    from orca_step.orca_step import method_has_analytic_hessian as has

    assert has("HF") is True
    assert has("MP2") is False
    assert has("RI-MP2") is False
    assert has("B3LYP") is True
    assert has("R2SCAN-3C") is True
    assert has("REVDSD-PBEP86-D4/2021") is False  # double hybrid
    assert has("DLPNO-CCSD(T)") is False
    assert has("CCSD(T)-F12D/RI") is False


def test_mdi_engine_command_advertises_hessian(tmp_path):
    """The launcher passes --hessian yes only for analytic-Hessian methods."""
    (tmp_path / "orca.ini").write_text("[local]\ncode = /opt/orca/orca\n")

    def argv(method):
        return orca_step.ORCAStep.get_mdi_engine_command(
            _FakeExecutor("local"),
            {"root": str(tmp_path)},
            method=method,
            basis="def2-TZVP",
            port=8021,
        )

    hf = argv("HF")
    assert hf[hf.index("--hessian") + 1] == "yes"
    mp2 = argv("RI-MP2")
    assert mp2[mp2.index("--hessian") + 1] == "no"
    rev = argv("REVDSD-PBEP86-D4/2021")
    assert rev[rev.index("--hessian") + 1] == "no"


def test_get_mdi_engine_command(tmp_path):
    """The engine command runs orca_mdi.py with the orca binary and the
    method/basis flags, over TCP with the driver's port."""
    (tmp_path / "orca.ini").write_text("[local]\ncode = /opt/orca/orca\n")
    argv = orca_step.ORCAStep.get_mdi_engine_command(
        _FakeExecutor("local"),
        {"root": str(tmp_path)},
        method="B3LYP",
        basis="def2-TZVP",
        port=8021,
        charge=0,
        multiplicity=1,
        ncores=2,
    )
    assert argv[0] == sys.executable
    assert any("orca_mdi.py" in a for a in argv)
    assert argv[argv.index("--orca") + 1] == "/opt/orca/orca"
    assert argv[argv.index("--method") + 1] == "B3LYP"
    assert argv[argv.index("--basis") + 1] == "def2-TZVP"
    assert argv[argv.index("--ncores") + 1] == "2"
    init = argv[argv.index("-mdi") + 1]
    assert "-role ENGINE" in init and "-port 8021" in init


def test_model_chemistry_mdi_only():
    """mdi_only keeps analytic-gradient methods (with the real keyword) and
    drops the ones with no analytic gradient."""
    opts = orca_step.ORCAStep.get_model_chemistry_options(mdi_only=True)
    assert all(o["mdi_capable"] for o in opts.values())
    # An analytic-gradient functional is present.
    assert any(k.startswith("ORCA:DFT@B3LYP/") for k in opts)
    # DLPNO-CCSD(T) has no analytic gradient -> not MDI-capable.
    assert not any("DLPNO-CCSD(T)" in k for k in opts)
    # An aliased '/' functional carries the real keyword for the engine.
    revs = [o for k, o in opts.items() if "REVDSD-PBEP86-D4_2021" in k]
    assert revs and revs[0]["mdi_method_arg"] == "REVDSD-PBEP86-D4/2021"


# --------------------------------------------------------------------------
# BSSE (counterpoise) sub-step
# --------------------------------------------------------------------------
# --------------------------------------------------------------------------
# Explicitly-correlated (F12) methods
# --------------------------------------------------------------------------
def _f12_P(method, basis, extra=""):
    return {
        "use model chemistry": "no",
        "method": method,
        "basis": basis,
        "basis source": "ORCA internal",
        "auxiliary basis": "AutoAux",
        "extra keywords": extra,
    }


def test_f12_methods_and_bases_in_metadata():
    """The F12 methods and their orbital bases are offered, with numeric
    gradients (no analytic gradient in ORCA)."""
    m = orca_step.metadata["methods"]
    # Canonical F12 needs the '/RI' suffix; DLPNO-F12 must not have it.
    assert "CCSD(T)-F12D/RI" in m and "DLPNO-CCSD(T)-F12D" in m
    assert "CCSD(T)-F12D" not in m
    assert m["DLPNO-CCSD(T)-F12D"]["gradients"] == "numeric"
    # MP2-F12 and RI-MP2-F12: MP2 class, numeric gradients, MP2 energy reported
    for method in ("MP2-F12", "RI-MP2-F12"):
        assert m[method]["class"] == "MP2"
        assert m[method]["gradients"] == "numeric"
        assert method in orca_step.metadata["results"]["mp2 energy"]["methods"]
    bases = orca_step.metadata["basis sets"]
    assert {"cc-pVDZ-F12", "cc-pVTZ-F12", "cc-pVQZ-F12"} <= set(bases)


def test_f12_methods_only_with_their_validated_bases():
    """F12 methods need F12-specific bases, so they are never paired with the
    generic advertised bases: only the validated F12 combinations are offered
    (orca_step.F12_MODEL_CHEMISTRIES), each with an F12 orbital basis."""
    opts = orca_step.ORCAStep.get_model_chemistry_options()
    f12 = [k for k in opts if "F12" in k.upper()]
    assert sorted(f12) == sorted(
        [
            "ORCA:QC@CCSD(T)-F12D_RI/cc-pVTZ-F12",
            "ORCA:QC@DLPNO-CCSD(T)-F12D(TightPNO,TCutPNO=1e-8)/cc-pVTZ-F12",
        ]
    )
    assert all(k.endswith("-F12") for k in f12)


def test_cabs_keyword_derivation():
    """The CABS is derived from the F12 basis (tracking DZ/TZ/QZ), skipped for
    non-F12 methods/bases, and not duplicated if the user supplied one."""
    node = orca_step.Energy()
    assert (
        node._cabs_keyword(_f12_P("DLPNO-CCSD(T)-F12D", "cc-pVTZ-F12"))
        == "cc-pVTZ-F12-CABS"
    )
    assert (
        node._cabs_keyword(_f12_P("CCSD(T)-F12D/RI", "cc-pVDZ-F12"))
        == "cc-pVDZ-F12-CABS"
    )
    assert node._cabs_keyword(_f12_P("DLPNO-CCSD(T)", "cc-pVTZ")) == ""  # not F12
    assert (
        node._cabs_keyword(_f12_P("CCSD(T)-F12D/RI", "cc-pVTZ")) == ""
    )  # non-F12 basis
    # Already supplied by the user -> not added twice.
    assert (
        node._cabs_keyword(_f12_P("CCSD(T)-F12D/RI", "cc-pVTZ-F12", "cc-pVTZ-F12-CABS"))
        == ""
    )


def test_keyword_line_f12_adds_cabs():
    """keyword_line puts both the F12 basis and its CABS on the '!' line."""
    line = orca_step.Energy().keyword_line(_f12_P("DLPNO-CCSD(T)-F12D", "cc-pVTZ-F12"))
    assert "cc-pVTZ-F12" in line and "cc-pVTZ-F12-CABS" in line


@pytest.mark.parametrize("method", ["MP2-F12", "RI-MP2-F12"])
def test_keyword_line_mp2_f12(method):
    """MP2-F12 and RI-MP2-F12 go on the '!' line with the F12 basis and its CABS
    (ORCA 6.1.1 runs both, 2026-11-05)."""
    words = orca_step.Energy().keyword_line(_f12_P(method, "cc-pVTZ-F12")).split()
    assert words[0] == method
    assert "cc-pVTZ-F12" in words and "cc-pVTZ-F12-CABS" in words


@pytest.mark.parametrize("method", ["MP2-F12", "RI-MP2-F12"])
def test_no_relaxed_density_for_mp2_f12(method):
    """ORCA has no relaxed MP2-F12 density, so it is neither offered nor run."""
    P = orca_step.EnergyParameters()
    values = P.current_values()
    values.update(method=method, basis="cc-pVTZ-F12")
    values["use model chemistry"] = "no"
    assert not P._has_mp2_part(values)
    with pytest.raises(RuntimeError, match="no relaxed MP2 density"):
        orca_step.Energy()._check_wfx_density(
            {"save wavefunction": "yes", "wfx density": "MP2 relaxed"}, method, 1
        )


def test_check_f12_rejects_non_f12_basis():
    """An F12 method with a non-F12 basis (and no manual CABS) fails early."""
    node = orca_step.Energy()
    with pytest.raises(RuntimeError, match="F12"):
        node._check_f12(_f12_P("CCSD(T)-F12D/RI", "cc-pVTZ"))
    # OK with an F12 basis, or with a hand-supplied CABS.
    node._check_f12(_f12_P("CCSD(T)-F12D/RI", "cc-pVTZ-F12"))
    node._check_f12(_f12_P("CCSD(T)-F12D/RI", "cc-pVQZ", "cc-pVQZ-F12-CABS"))


def test_bsse_compound_input_adds_f12_cabs():
    """The BSSE compound input also injects the CABS for an F12 method."""
    node = orca_step.BSSE()
    P = {
        "use model chemistry": "no",
        "method": "DLPNO-CCSD(T)-F12D",
        "basis": "cc-pVTZ-F12",
        "basis source": "ORCA internal",
        "auxiliary basis": "AutoAux",
        "grid": "default",
        "scf convergence": "default",
        "extra keywords": "TightPNO",
        "optimize monomers": "no",
    }
    block, _, _ = node._compound_input(P, "bsse.xyz", "bssenergy.cmp")
    assert "cc-pVTZ-F12-CABS" in block


def test_max_am_from_bse():
    """Angular momentum is read from the Basis Set Exchange (offline)."""
    assert orca_step.Energy._max_am_from_bse("cc-pVTZ", [8]) == 3  # f
    assert orca_step.Energy._max_am_from_bse("cc-pV5Z", [8]) == 5  # h


def test_auto_grid_threshold():
    """cc-pV5Z (h) reaches the auto-DEFGRID3 threshold; cc-pVTZ (f) does not."""
    from orca_step.energy import _HIGH_ANGULAR_MOMENTUM

    assert orca_step.Energy._max_am_from_bse("cc-pV5Z", [8]) >= _HIGH_ANGULAR_MOMENTUM
    assert orca_step.Energy._max_am_from_bse("cc-pVTZ", [8]) < _HIGH_ANGULAR_MOMENTUM


def test_bsse_compound_input_wavefunction():
    """'save wavefunction' toggles ProduceWavefunction in the Compound block."""
    node = orca_step.BSSE()
    base = {
        "use model chemistry": "no",
        "method": "B3LYP",
        "basis": "def2-SVP",
        "basis source": "ORCA internal",
        "auxiliary basis": "none",
        "grid": "default",
        "scf convergence": "default",
        "extra keywords": "",
        "optimize monomers": "no",
    }
    off, _, _ = node._compound_input({**base, "save wavefunction": "no"}, "b.xyz", "s")
    on, _, _ = node._compound_input({**base, "save wavefunction": "yes"}, "b.xyz", "s")
    assert "ProduceWavefunction = false;" in off
    assert "ProduceWavefunction = true;" in on


def test_bsse_cmp_scripts_support_wavefunction():
    """Both shipped Compound scripts keep the dimer density on request."""
    import importlib.resources

    for name in ("bssenergy.cmp", "bssegradient.cmp"):
        text = (importlib.resources.files("orca_step") / "data" / name).read_text()
        assert "ProduceWavefunction" in text
        assert "KeepDensity" in text


# --------------------------------------------------------------------------
# Frequencies (Hessian / vibrational) sub-step
# --------------------------------------------------------------------------
_FREQ_OUT = """
VIBRATIONAL FREQUENCIES
-----------------------

Scaling factor for frequencies =  1.000000000  (already applied!)

     0:       0.00 cm**-1
     5:       0.00 cm**-1
     6:     -50.00 cm**-1
     7:    1790.72 cm**-1
     8:    4062.03 cm**-1

IR SPECTRUM
-----------

 Mode   freq       eps      Int      T**2
       cm**-1   L/(mol*cm) km/mol    a.u.
------------------------------------------------------------
  7:   1790.72   0.015824   79.97  0.002758  ( 0.0  0.0  0.05)
  8:   4062.03   0.013551   68.48  0.001041  ( 0.0  0.03 0.0)

Zero point energy                ...      0.02238377 Eh      14.05 kcal/mol
Total Enthalpy                    ...    -75.93482201 Eh
Final Gibbs free energy         ...    -75.95623266 Eh
"""


def test_frequencies_factory():
    """The Frequencies sub-step helper."""
    assert orca_step.FrequenciesStep().description()["name"] == "Frequencies"


def test_frequencies_extends_energy():
    """Frequencies is an Energy with the second-derivative + temperature controls."""
    assert issubclass(orca_step.Frequencies, orca_step.Energy)
    node = orca_step.Frequencies()
    assert node._calculation == "frequencies"
    P = orca_step.FrequenciesParameters()
    assert P["second derivatives"].value == "default"
    assert P["second derivatives"].enumeration == ("default", "analytic", "numerical")
    assert P["temperature"].value == "298.15"
    assert P["method"].value == "DLPNO-CCSD(T)"  # inherits the energy params


def test_hessian_kind_forced_analytic_ignores_method():
    """'analytic' forces AnFreq even for a method with no analytic Hessian --
    run() lets ORCA itself reject it, rather than second-guessing the user."""
    node = orca_step.Frequencies()
    P = {
        "second derivatives": "analytic",
        "use model chemistry": "no",
        "method": "DLPNO-CCSD(T)",
        "basis": "def2-TZVP",
    }
    assert node._hessian_kind(P) == "analytic"


def test_hessian_kind_forced_numerical_ignores_method():
    node = orca_step.Frequencies()
    P = {
        "second derivatives": "numerical",
        "use model chemistry": "no",
        "method": "HF",
        "basis": "def2-SVP",
    }
    assert node._hessian_kind(P) == "numerical"


def test_hessian_kind_default_picks_analytic_when_available():
    node = orca_step.Frequencies()
    P = {
        "second derivatives": "default",
        "use model chemistry": "no",
        "method": "DFT",
        "functional": "B3LYP",
        "basis": "def2-SVP",
    }
    assert node._hessian_kind(P) == "analytic"


def test_hessian_kind_default_falls_back_to_numerical_for_double_hybrid():
    node = orca_step.Frequencies()
    P = {
        "second derivatives": "default",
        "use model chemistry": "no",
        "method": "DFT",
        "functional": "REVDSD-PBEP86-D4/2021",
        "basis": "def2-TZVPPD",
    }
    assert node._hessian_kind(P) == "numerical"


def test_hessian_kind_default_falls_back_to_numerical_for_dlpno_ccsdt():
    node = orca_step.Frequencies()
    P = {
        "second derivatives": "default",
        "use model chemistry": "no",
        "method": "DLPNO-CCSD(T)",
        "basis": "def2-TZVP",
    }
    assert node._hessian_kind(P) == "numerical"


def test_frequencies_description_text_shows_resolved_default():
    node = orca_step.Frequencies()
    node._id = ("1",)
    P = {
        "use model chemistry": "no",
        "method": "DFT",
        "functional": "B3LYP",
        "basis": "def2-SVP",
        "basis set extrapolation": "none",
        "second derivatives": "default",
    }
    text = node.description_text(P)
    assert "(analytic Hessian)" in " ".join(text.split())


def test_frequencies_description_text_default_resolves_numerical():
    node = orca_step.Frequencies()
    node._id = ("1",)
    P = {
        "use model chemistry": "no",
        "method": "DLPNO-CCSD(T)",
        "basis": "def2-TZVP",
        "basis set extrapolation": "none",
        "second derivatives": "default",
    }
    text = node.description_text(P)
    assert "(numerical Hessian)" in " ".join(text.split())


def test_frequencies_description_text_default_unresolvable_falls_back_to_generic_text():
    """No preceding Model Chemistry step has set '_model_chemistry' -- the
    method can't be resolved, so the description degrades to describing the
    policy in words instead of raising or guessing."""
    node = orca_step.Frequencies()
    node._id = ("1",)
    P = {
        "use model chemistry": "yes",
        "method": "IGNORED",
        "basis": "IGNORED",
        "basis set extrapolation": "none",
        "second derivatives": "default",
    }
    text = node.description_text(P)
    assert "analytic if available, else numerical" in " ".join(text.split())


def test_frequencies_extra_input_temperature():
    """extra_input adds the '%freq Temp' thermochemistry block."""
    node = orca_step.Frequencies()
    P = {
        "use model chemistry": "no",
        "method": "HF",
        "basis": "def2-SVP",
        "basis source": "ORCA internal",
        "auxiliary basis": "none",
        "grid": "default",
        "scf convergence": "default",
        "extra keywords": "",
        "Hirshfeld charges": "no",
        "polarizability": "no",
        "temperature": 350.0,
    }
    blocks, _ = node.extra_input(P)
    assert "%freq Temp 350.0000 end" in blocks


def test_frequencies_parsers():
    """Frequencies, IR intensities, and thermochemistry parse from ORCA output."""
    node = orca_step.Frequencies()
    # _parse_frequencies returns all 3N modes in order (classification is separate).
    assert node._parse_frequencies(_FREQ_OUT) == [0.0, 0.0, -50.0, 1790.72, 4062.03]
    assert node._parse_ir_intensities(_FREQ_OUT) == [79.97, 68.48]
    # Thermochemistry is converted from E_h to kJ/mol (SEAMM's SI default).
    thermo = node._parse_thermochemistry(_FREQ_OUT)
    assert thermo == pytest.approx(
        {
            "zero point energy": 58.76858,
            "enthalpy": -199366.84781,
            "gibbs energy": -199423.06147,
        }
    )


def test_frequencies_standard_thermochemistry_names():
    """The thermochemistry is also stored under the names the QC plug-ins and the
    Thermochemistry step share: ZPE, H, T and, at 298.15 K, H(298.15 K)."""
    node = orca_step.Frequencies()
    thermo = node._parse_thermochemistry(_FREQ_OUT)
    props = dict(thermo)
    node._standard_thermochemistry_names({"temperature": 298.15}, props)
    assert props["ZPE"] == thermo["zero point energy"]
    assert props["H"] == props["H(298.15 K)"] == thermo["enthalpy"]
    assert props["T"] == 298.15
    props = dict(thermo)
    node._standard_thermochemistry_names({"temperature": 350.0}, props)
    assert props["T"] == 350.0 and "H(298.15 K)" not in props
    for key in ("ZPE", "H", "T", "H(298.15 K)"):
        assert key in orca_step.metadata["results"]


def test_frequencies_classify():
    """The 6 nominally-zero modes (non-linear) are split off; the imaginary mode
    stays, and the largest zero-mode magnitude is reported."""

    class _Atoms:
        def get_coordinates(self, fractionals=False):
            # A bent (non-linear) 3-atom geometry -> 6 zero modes expected.
            return [[0.0, 0.4, 0.0], [-0.8, -0.2, 0.0], [0.8, -0.2, 0.0]]

    class _Config:
        n_atoms = 3
        atoms = _Atoms()

    node = orca_step.Frequencies()
    # 9 modes: an imaginary (-50), 6 near-zero (incl. a 7.3 residual), 2 real.
    all_freqs = [-50.0, -7.3, -0.1, 0.0, 0.0, 0.2, 5.0, 1790.72, 4062.03]
    vibrational, max_zero = node._classify_frequencies(all_freqs, _Config())
    # The 6 smallest-|f| are the trans/rot; -50 (imaginary) and the two real
    # stretches remain as vibrational.
    assert vibrational == [-50.0, 1790.72, 4062.03]
    assert max_zero == pytest.approx(7.3)


_HESS = """
$atoms
1
 X     4.00000      0.000000000000     0.000000000000     0.000000000000

$hessian
3
                    0                  1                  2
    0       1.0000000000E+00   0.0000000000E+00   0.0000000000E+00
    1       0.0000000000E+00   1.0000000000E+00   0.0000000000E+00
    2       0.0000000000E+00   0.0000000000E+00   1.0000000000E+00

$end
"""


def test_level_of_theory_text():
    """The run description shows the explicit method/basis, and (when the model
    chemistry is used but not yet resolved) a generic fallback phrase."""
    node = orca_step.Frequencies()
    explicit = {"use model chemistry": "no", "method": "HF", "basis": "def2-SVP"}
    assert node._level_of_theory_text(explicit) == "HF/def2-SVP"
    # 'use model chemistry' with nothing resolved yet -> generic phrase.
    assert "model chemistry" in node._level_of_theory_text(
        {"use model chemistry": "yes"}
    )


def test_level_of_theory_resolved_basis(monkeypatch):
    """With the model chemistry resolved, the level shows the resolved basis --
    appended when the spec omits it, and not duplicated when it already has it."""
    node = orca_step.Frequencies()
    monkeypatch.setattr(node, "variable_exists", lambda name: True)
    P = {"use model chemistry": "yes"}

    # Spec omits the basis -> the resolved (node) basis is appended.
    monkeypatch.setattr(
        node, "get_variable", lambda name: {"level": "ORCA:QC@DLPNO-CCSD(T)"}
    )
    monkeypatch.setattr(
        node,
        "_method_basis_from_model_chemistry",
        lambda P: ("DLPNO-CCSD(T)", "def2-TZVP"),
    )
    assert node._level_of_theory_text(P) == "ORCA:QC@DLPNO-CCSD(T)/def2-TZVP"

    # Spec already names the basis -> not duplicated.
    monkeypatch.setattr(
        node, "get_variable", lambda name: {"level": "ORCA:DFT@B3LYP/def2-SVP"}
    )
    monkeypatch.setattr(
        node, "_method_basis_from_model_chemistry", lambda P: ("B3LYP", "def2-SVP")
    )
    assert node._level_of_theory_text(P) == "ORCA:DFT@B3LYP/def2-SVP"


def test_frequencies_parse_hess_file(tmp_path):
    """The .hess Cartesian Hessian and atomic masses parse correctly."""
    path = tmp_path / "orca.hess"
    path.write_text(_HESS)
    hessian, masses = orca_step.Frequencies._parse_hess_file(path)
    assert hessian.shape == (3, 3)
    assert masses.tolist() == [4.0]
    assert hessian[0][0] == 1.0 and hessian[1][2] == 0.0


def test_frequencies_zero_mode_residual_from_raw_hessian(tmp_path):
    """The zero-mode residual comes from diagonalizing the raw (un-projected)
    mass-weighted Hessian, not from ORCA's projected (zeroed) frequencies."""
    (tmp_path / "orca.hess").write_text(_HESS)

    class _Atoms:
        def get_coordinates(self, fractionals=False):
            return [[0.0, 0.0, 0.0]]

    class _Config:
        atoms = _Atoms()

    node = orca_step.Frequencies()
    residual = node._zero_mode_residual(tmp_path, _Config())
    # H = I, mass = 4 -> eigenvalue 0.25 -> freq = 0.5 * 5140.49 cm**-1.
    assert residual == pytest.approx(2570.24, abs=0.05)
    # No orca.hess -> no residual (rather than a misleading 0.0).
    assert node._zero_mode_residual(tmp_path / "empty", _Config()) is None


def test_frequencies_ir_spectrum_graph(tmp_path):
    """The IR-spectrum graph has a broadened trace and a stick trace (with gaps
    between the sticks), and skips imaginary modes."""
    node = orca_step.Frequencies()
    node._plot_ir_spectrum(
        tmp_path,
        [-200.0, 1637.79, 3787.97, 3883.27],  # the imaginary mode is skipped
        [0.0, 55.32, 4.77, 26.58],
    )
    path = tmp_path / "IR_spectrum.graph"
    assert path.exists()
    figure = json.loads(path.read_text())
    names = [t["name"] for t in figure["data"]]
    assert names == ["broadened", "sticks"]
    sticks = next(t for t in figure["data"] if t["name"] == "sticks")
    # 3 real modes -> 3 sticks, each "0 -> intensity" plus a None gap => 9 points.
    assert len(sticks["x"]) == 9
    assert None in sticks["x"]


def test_frequencies_is_linear():
    """A diatomic / collinear geometry is detected as linear (5 zero modes)."""

    class _Atoms:
        def __init__(self, xyz):
            self._xyz = xyz

        def get_coordinates(self, fractionals=False):
            return self._xyz

    class _Config:
        def __init__(self, xyz):
            self.atoms = _Atoms(xyz)

    linear = _Config([[0.0, 0.0, 0.0], [0.0, 0.0, 1.1], [0.0, 0.0, 2.2]])
    bent = _Config([[0.0, 0.4, 0.0], [-0.8, -0.2, 0.0], [0.8, -0.2, 0.0]])
    assert orca_step.Frequencies._is_linear(linear) is True
    assert orca_step.Frequencies._is_linear(bent) is False


def test_frequencies_results_in_metadata():
    """The frequency/thermochemistry results are 'frequencies'-only."""
    results = orca_step.metadata["results"]
    for key in ("frequencies", "IR intensities", "zero point energy", "gibbs energy"):
        assert results[key]["calculation"] == ["frequencies"]


def test_bsse_factory():
    """The BSSE sub-step helper."""
    assert orca_step.BSSEStep().description()["name"] == "BSSE"


def test_bsse_extends_energy():
    """BSSE is an Energy with the fragment controls and the 'bsse' calculation."""
    assert issubclass(orca_step.BSSE, orca_step.Energy)
    node = orca_step.BSSE()
    assert node._calculation == "bsse"
    P = orca_step.BSSEParameters()
    assert P["fragments"].value == "auto (molecules)"
    assert P["optimize monomers"].value == "no"
    # Inherits the energy parameters.
    assert P["method"].value == "DLPNO-CCSD(T)"


def test_bsse_never_extrapolates():
    """CBS extrapolation is off for BSSE (an extrapolated energy has no
    gradient)."""
    node = orca_step.BSSE()
    assert not node._extrapolating(
        {"use model chemistry": "no", "basis set extrapolation": "3/4"}
    )


def test_bsse_gradients_result_available():
    """The gradients result is offered for the 'bsse' calculation."""
    assert "bsse" in orca_step.metadata["results"]["gradients"]["calculation"]


def test_bsse_extra_results_registered():
    """The uncorrected energy, BSSE correction, and interaction energies are
    'bsse'-only results with registered property templates."""
    results = orca_step.metadata["results"]
    for key in (
        "uncorrected energy",
        "bsse correction",
        "interaction energy",
        "uncorrected interaction energy",
    ):
        assert results[key]["calculation"] == ["bsse"]
    import importlib.resources

    csv = (
        importlib.resources.files("orca_step") / "data" / "properties.csv"
    ).read_text()
    assert "uncorrected energy#ORCA#{model}" in csv
    assert "BSSE correction#ORCA#{model}" in csv
    assert "interaction energy#ORCA#{model}" in csv
    assert "uncorrected interaction energy#ORCA#{model}" in csv


def test_bsse_analyze_computes_dfe0_from_corrected_energy(tmp_path):
    """BSSE.analyze() must derive DfE0 from the BSSE-*corrected* complex
    energy in data["energy"] -- not the uncorrected energy, and not any of
    the five intermediate Compound sub-calculation energies (those are never
    even passed to analyze())."""
    seamm_thermochemistry = pytest.importorskip("seamm_thermochemistry")
    if not seamm_thermochemistry.DEFAULT_DB_PATH.exists():
        pytest.skip(f"{seamm_thermochemistry.DEFAULT_DB_PATH} not built")

    configuration = SimpleNamespace(
        atoms=SimpleNamespace(atomic_numbers=[8, 1, 1]),
        PC_iupac_name=lambda fallback=None: fallback,
    )
    # PWLDA/def2-TZVP is in the prototype ThermoDB for "orca" (see
    # test_energy_of_formation.py's DFT_P).
    P = {
        "use model chemistry": "no",
        "method": "DFT",
        "functional": "PWLDA",
        "basis": "def2-TZVP",
        "basis source": "ORCA internal",
        "basis set extrapolation": "none",
    }
    uncorrected = -76.0
    corrected = -76.05  # distinct from `uncorrected`, so a wrong energy
    # feeding calculate_energy_of_formation would show up as a mismatch below.

    # Reference: calling the shared helper directly with the corrected energy
    # is exactly what BSSE.analyze() should reproduce.
    reference_data = {"energy": corrected}
    orca_step.Energy().calculate_energy_of_formation(P, reference_data, configuration)
    uncorrected_data = {"energy": uncorrected}
    orca_step.Energy().calculate_energy_of_formation(P, uncorrected_data, configuration)
    assert reference_data["DfE0"] != pytest.approx(uncorrected_data["DfE0"])

    node = orca_step.BSSE()
    node.flowchart = SimpleNamespace(root_directory=str(tmp_path))
    node._id = ("1",)
    (tmp_path / "1").mkdir()
    node.get_system_configuration = lambda arg: (None, configuration)
    captured = {}
    node.store_results = lambda configuration, data: captured.update(data)

    data = {
        "energy": corrected,
        "uncorrected energy": uncorrected,
        "bsse correction": corrected - uncorrected,
    }
    node.analyze(P=P, data=data)

    assert captured["DfE0"] == pytest.approx(reference_data["DfE0"])
    assert captured["E atomization"] == pytest.approx(reference_data["E atomization"])
    assert (tmp_path / "1" / "Thermochemistry.txt").exists()


def test_bsse_parse_compound_energies(tmp_path):
    """The five sub-calculation totals come from each COMPOUND JOB block's LAST
    FINAL SINGLE POINT ENERGY (so an optimized monomer's converged value wins)."""
    (tmp_path / "orca.out").write_text(
        "COMPOUND JOB MainJOB\n"
        "COMPOUND JOB  1\nFINAL SINGLE POINT ENERGY      -76.100000\n"  # fragA(AB)
        "COMPOUND JOB  2\n"  # monomer A -- optimized, two cycles; last wins
        "FINAL SINGLE POINT ENERGY      -76.040000\n"
        "FINAL SINGLE POINT ENERGY      -76.050000\n"
        "COMPOUND JOB  3\nFINAL SINGLE POINT ENERGY      -76.110000\n"  # fragB(AB)
        "COMPOUND JOB  4\nFINAL SINGLE POINT ENERGY      -76.060000\n"  # monomer B
        "COMPOUND JOB  5\nFINAL SINGLE POINT ENERGY     -152.220000\n"  # dimer
        "COMPOUND: System command to be executed: rm ...\n"
    )
    node = orca_step.BSSE()
    e = node._parse_compound_energies(tmp_path)
    assert e == [-76.10, -76.05, -76.11, -76.06, -152.22]
    # E_CP = tot - (fragA - monA) - (fragB - monB); the in-dimer-basis fragments
    # are lower, so the correction raises the energy (BSSE removed).
    corrected = e[4] - (e[0] - e[1]) - (e[2] - e[3])
    assert corrected == pytest.approx(-152.22 + 0.05 + 0.05)

    # Interaction energy relative to the SEPARATED monomers -- a different
    # reference point from `corrected` above (the BSSE-corrected TOTAL
    # complex energy). Uncorrected: monomers in their own basis; corrected:
    # fragments in the full dimer (ghost-augmented) basis -- and the two are
    # related by exactly the BSSE correction.
    e_fragA, e_monA, e_fragB, e_monB, e_total = e
    uncorrected_interaction = e_total - e_monA - e_monB
    corrected_interaction = e_total - e_fragA - e_fragB
    assert uncorrected_interaction == pytest.approx(-152.22 - (-76.05) - (-76.06))
    assert corrected_interaction == pytest.approx(-152.22 - (-76.10) - (-76.11))
    bsse_correction = corrected - e_total
    assert corrected_interaction == pytest.approx(
        uncorrected_interaction + bsse_correction
    )
    # kJ/mol is the reported/stored unit.
    from seamm_util import Q_

    assert Q_(corrected_interaction, "E_h").m_as("kJ/mol") == pytest.approx(
        corrected_interaction * 2625.499639
    )

    # Fewer than five jobs -> None (cannot trust the energy).
    (tmp_path / "short.out").write_text("COMPOUND JOB  1\n")
    assert node._parse_compound_energies(tmp_path.parent / "missing") is None


def test_bsse_parse_indices():
    """1-based index/range lists parse to unique 0-based indices; out-of-range
    is an error."""
    assert orca_step.BSSE._parse_indices("1-3, 5 7", 8) == [0, 1, 2, 4, 6]
    assert orca_step.BSSE._parse_indices("2 2 3", 5) == [1, 2]  # de-duplicated
    with pytest.raises(RuntimeError):
        orca_step.BSSE._parse_indices("9", 8)


def test_bsse_compound_input():
    """The %Compound block injects the level of theory and options via `with`."""
    node = orca_step.BSSE()
    P = {
        "use model chemistry": "no",
        "method": "B3LYP",
        "basis": "def2-SVP",
        "basis source": "ORCA internal",
        "auxiliary basis": "none",
        "grid": "DEFGRID3",
        "scf convergence": "TIGHTSCF",
        "extra keywords": "D3BJ",
        "optimize monomers": "no",
    }
    block, method, basis = node._compound_input(P, "bsse.xyz", "bssegradient.cmp")
    assert method == "B3LYP" and basis == "def2-SVP"
    assert '%Compound "bssegradient.cmp"' in block
    assert "with" in block and block.rstrip().endswith("end")
    assert 'molecule       = "bsse.xyz";' in block
    assert 'method         = "B3LYP";' in block
    assert 'basis          = "def2-SVP";' in block
    # aux 'none' is omitted; grid, scf, and extra flow into restOfInput.
    assert 'restOfInput    = "DEFGRID3 TIGHTSCF D3BJ";' in block
    assert "DoOptimization = false;" in block


def test_bsse_compound_input_optimize():
    """'optimize monomers' maps to DoOptimization = true."""
    node = orca_step.BSSE()
    P = {
        "use model chemistry": "no",
        "method": "HF",
        "basis": "6-31G*",
        "basis source": "ORCA internal",
        "auxiliary basis": "none",
        "grid": "default",
        "scf convergence": "default",
        "extra keywords": "",
        "optimize monomers": "yes",
    }
    block, _, _ = node._compound_input(P, "bsse.xyz", "bssenergy.cmp")
    assert '%Compound "bssenergy.cmp"' in block
    assert "DoOptimization = true;" in block
    assert 'restOfInput    = "";' in block


def test_bsse_energy_only_script_shipped():
    """The gradient-free Compound script is shipped and requests no EnGrad."""
    import importlib.resources

    text = (
        importlib.resources.files("orca_step") / "data" / "bssenergy.cmp"
    ).read_text()
    # Look only at the active directives, not the explanatory comments.
    active = "\n".join(
        ln for ln in text.splitlines() if not ln.lstrip().startswith("#")
    )
    assert "CreateBSSE" in active  # still splits the fragments
    assert "EnGrad" not in active  # but never asks for a gradient
    assert "Nuclear_Gradient" not in active


def _neutral_singlet():
    """A minimal stand-in configuration for _check_supported."""

    class _Cfg:
        charge = 0
        spin_multiplicity = 1

    return _Cfg()


def test_bsse_rejects_numeric_gradient_method():
    """With the gradient requested, (DLPNO-)CCSD(T) is refused (numerical
    gradient only). Double hybrids and MP2 (analytic) are NOT refused."""
    node = orca_step.BSSE()
    P = {
        "use model chemistry": "no",
        "method": "DLPNO-CCSD(T)",
        "basis": "def2-SVP",
        "basis source": "ORCA internal",
        "auxiliary basis": "AutoAux",
        "extra keywords": "",
        "compute gradient": "yes",
    }
    with pytest.raises(RuntimeError, match="analytic gradient"):
        node._check_supported(P, _neutral_singlet())


def test_bsse_energy_only_allows_ccsdt():
    """Energy-only lifts the analytic-gradient requirement, so CCSD(T) is
    accepted (for gold-standard counterpoise interaction energies)."""
    node = orca_step.BSSE()
    P = {
        "use model chemistry": "no",
        "method": "DLPNO-CCSD(T)",
        "basis": "def2-SVP",
        "basis source": "ORCA internal",
        "auxiliary basis": "AutoAux",
        "extra keywords": "",
        "compute gradient": "no",
    }
    # Should not raise.
    node._check_supported(P, _neutral_singlet())


def test_bsse_rejects_bse_basis():
    """BSSE (Phase 1) refuses a Basis Set Exchange basis."""
    node = orca_step.BSSE()
    P = {
        "use model chemistry": "no",
        "method": "HF",
        "basis": "bse:cc-pVDZ",
        "basis source": "ORCA internal",
        "auxiliary basis": "none",
        "extra keywords": "",
    }
    with pytest.raises(RuntimeError, match="Basis Set Exchange"):
        node._check_supported(P, None)


class _FakeAtoms:
    """A minimal stand-in for `configuration.atoms` -- just enough for
    `geometry_block`/`run_orca_job` (symbols + get_coordinates),
    `atomic_numbers` for tests that go through `_fragments`/
    `validate_fragments`, and `formal_charge` (`in`/`[]`, like the real
    molsystem atoms table) for the 'fragment charges' structure-derived
    default."""

    def __init__(
        self, symbols=None, coords=None, atomic_numbers=None, formal_charge=None
    ):
        self.symbols = symbols
        self._coords = coords
        self.atomic_numbers = atomic_numbers
        self._formal_charge = formal_charge

    def get_coordinates(self, fractionals=False, in_cell=True):
        return self._coords

    def __contains__(self, key):
        return key == "formal_charge" and self._formal_charge is not None

    def __getitem__(self, key):
        if key == "formal_charge" and self._formal_charge is not None:
            return self._formal_charge
        raise KeyError(key)


def test_geometry_block_default_is_every_atom_no_ghosts():
    """Unchanged behaviour: no atom_indices/ghost_atoms -> every atom, real."""
    node = orca_step.BSSE()
    configuration = SimpleNamespace(
        atoms=_FakeAtoms(
            ["O", "H", "H"], [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)]
        )
    )
    block = node.geometry_block(configuration, 0, 1)
    lines = block.splitlines()
    assert lines[0] == "* xyz 0 1"
    assert lines[-1] == "*"
    assert len(lines) == 5  # header + 3 atoms + footer
    assert lines[1].startswith("O ")
    assert ":" not in block


def test_geometry_block_atom_subset_and_ghosts():
    """A subset of atoms, in the given order, with a ghost subset flagged --
    what a BSSE fragment-in-cluster-basis job needs (real fragment atoms +
    the other fragments' atoms as ghosts, skipping any atom not in either)."""
    node = orca_step.BSSE()
    configuration = SimpleNamespace(
        atoms=_FakeAtoms(
            ["Na", "Cl", "O", "H", "H"],
            [(0, 0, 0), (5, 0, 0), (2, 2, 2), (2, 3, 2), (3, 2, 2)],
        )
    )
    # Na (real, index 0) + the water (ghost, indices 2,3,4); Cl (index 1)
    # excluded entirely -- exercises both the subset and the ghost flagging.
    block = node.geometry_block(
        configuration, 1, 1, atom_indices=[0, 2, 3, 4], ghost_atoms=[2, 3, 4]
    )
    lines = block.splitlines()
    assert lines[0] == "* xyz 1 1"
    assert len(lines) == 6  # header + 4 atoms + footer
    assert lines[1].startswith("Na ")
    assert lines[2].startswith("O:")
    assert lines[3].startswith("H:")
    assert lines[4].startswith("H:")
    assert "Cl" not in block


def test_run_orca_job_uses_explicit_geometry_charge_and_directory(
    tmp_path, monkeypatch
):
    """run_orca_job must use its OWN charge/multiplicity/atom subset/directory
    arguments -- not the configuration's own charge/multiplicity or
    self.directory -- since a BSSE fragment sub-job differs from the node's
    own system in exactly these ways."""
    node = orca_step.BSSE()
    node._resources = lambda: (1, 2000)
    node._orca_config = lambda: {"code": "/usr/bin/orca"}
    node._mpi_env = lambda n_cores, config: ({}, [])
    node._report_run_location = lambda result, directory: None
    node._parse_output = lambda path: {"energy": -1.0, "success": True}

    captured = {}

    def fake_run_task(task, node=None, directory=None):
        captured["directory"] = task.directory
        captured["orca.inp"] = task.files["orca.inp"]
        return seamm_exec.TaskResult(key=task.key, state="finished", returncode=0)

    monkeypatch.setattr(seamm_exec, "run_task", fake_run_task)

    # The node's own configuration is neutral -- the job charge (1) must win.
    configuration = SimpleNamespace(
        atoms=_FakeAtoms(["Na", "Cl"], [(0, 0, 0), (3, 0, 0)]),
        charge=0,
        spin_multiplicity=1,
    )
    job_dir = tmp_path / "Na-alone"

    result = node.run_orca_job(
        "HF def2-SVP",
        configuration,
        1,
        1,
        atom_indices=[0],
        directory=job_dir,
    )

    record = result.pop("calculation record")
    assert record["program"] == "ORCA"
    assert record["files"] == {"orca.inp": "! DEF2-SVP HF"}
    assert result == {"energy": -1.0, "success": True}
    assert captured["directory"] == job_dir
    assert "* xyz 1 1" in captured["orca.inp"]
    assert "Cl" not in captured["orca.inp"]  # atom subset excluded it
    assert job_dir.exists()  # created even though it isn't self.directory


def test_run_orca_delegates_to_run_orca_job_with_own_system():
    """run_orca is a thin wrapper: the node's own configuration/charge/
    multiplicity, and no explicit directory (so run_orca_job falls back to
    self.directory)."""
    node = orca_step.BSSE()
    configuration = SimpleNamespace(charge=-1, spin_multiplicity=2)
    node.get_system_configuration = lambda arg: (None, configuration)

    captured = {}

    def fake_run_orca_job(keyword_line, config, charge, multiplicity, **kwargs):
        captured.update(
            keyword_line=keyword_line,
            configuration=config,
            charge=charge,
            multiplicity=multiplicity,
            kwargs=kwargs,
        )
        return {"energy": -2.0, "success": True}

    node.run_orca_job = fake_run_orca_job

    result = node.run_orca("HF def2-SVP")

    assert result == {"energy": -2.0, "success": True}
    assert captured["configuration"] is configuration
    assert captured["charge"] == -1
    assert captured["multiplicity"] == 2
    assert "directory" not in captured["kwargs"]  # run_orca_job's own default


def test_bsse_parse_charges():
    assert orca_step.BSSE._parse_charges("") == []
    assert orca_step.BSSE._parse_charges("  ") == []
    assert orca_step.BSSE._parse_charges("1, -1") == [1, -1]
    assert orca_step.BSSE._parse_charges("0 0 0") == [0, 0, 0]


def test_bsse_parse_fragment_groups():
    groups = orca_step.BSSE._parse_fragment_groups("1-3; 4-6", 6)
    assert groups == [[0, 1, 2], [3, 4, 5]]
    groups3 = orca_step.BSSE._parse_fragment_groups("1; 2; 3-4", 4)
    assert groups3 == [[0], [1], [2, 3]]
    with pytest.raises(RuntimeError, match="at least two"):
        orca_step.BSSE._parse_fragment_groups("1-4", 4)


def test_bsse_fragments_auto_neutral_two_molecules():
    """'auto (molecules)', no charges given -> every fragment neutral."""
    node = orca_step.BSSE()
    configuration = SimpleNamespace(
        n_atoms=4,
        charge=0,
        spin_multiplicity=1,
        find_molecules=lambda as_indices=True: [[0, 1], [2, 3]],
        atoms=_FakeAtoms(atomic_numbers=[1, 1, 1, 1]),
    )
    P = {"fragments": "auto (molecules)", "fragment atoms": "", "fragment charges": ""}
    fragments = node._fragments(P, configuration)
    assert [f.label for f in fragments] == ["1", "2"]
    assert [f.atom_indices for f in fragments] == [(0, 1), (2, 3)]
    assert [f.charge for f in fragments] == [0, 0]


def test_bsse_fragments_specified_charged_na_cl():
    """The Na+/Cl- pilot case: 'specified' fragments, per-fragment charge,
    neutral overall complex."""
    node = orca_step.BSSE()
    configuration = SimpleNamespace(
        n_atoms=2,
        charge=0,
        spin_multiplicity=1,
        atoms=_FakeAtoms(atomic_numbers=[11, 17]),
    )
    P = {
        "fragments": "specified",
        "fragment atoms": "1; 2",
        "fragment charges": "1, -1",
    }
    fragments = node._fragments(P, configuration)
    assert [f.atom_indices for f in fragments] == [(0,), (1,)]
    assert [f.charge for f in fragments] == [1, -1]


def test_bsse_fragments_charge_mismatch_raises():
    """A fragment-charges typo that doesn't sum to the complex's own charge is
    caught with a clear error, not silently run."""
    node = orca_step.BSSE()
    configuration = SimpleNamespace(
        n_atoms=2,
        charge=0,
        spin_multiplicity=1,
        atoms=_FakeAtoms(atomic_numbers=[11, 17]),
    )
    P = {
        "fragments": "specified",
        "fragment atoms": "1; 2",
        "fragment charges": "1, 1",  # should be 1, -1 for a neutral complex
    }
    with pytest.raises(RuntimeError, match="sum to"):
        node._fragments(P, configuration)


def test_bsse_fragments_default_charges_from_formal_charge():
    """No 'fragment charges' given, but the structure (e.g. read from an SDF
    with an 'M  CHG' record) carries per-atom formal charges -- the Na+..H2O
    pilot case (job 3859): water (O, H, H) neutral, Na+ +1. Each fragment's
    default charge must be the sum of its own atoms' formal_charge, not 0."""
    node = orca_step.BSSE()
    node._id = ("1",)
    configuration = SimpleNamespace(
        n_atoms=4,
        charge=1,
        spin_multiplicity=1,
        find_molecules=lambda as_indices=True: [[0, 1, 2], [3]],
        atoms=_FakeAtoms(atomic_numbers=[8, 1, 1, 11], formal_charge=[0, 0, 0, 1]),
    )
    P = {"fragments": "auto (molecules)", "fragment atoms": "", "fragment charges": ""}
    fragments = node._fragments(P, configuration)
    assert [f.atom_indices for f in fragments] == [(0, 1, 2), (3,)]
    assert [f.charge for f in fragments] == [0, 1]


def test_bsse_fragments_explicit_charges_override_formal_charge():
    """An explicit 'fragment charges' still wins over the structure's own
    (here, deliberately wrong/absent-looking) formal charges."""
    node = orca_step.BSSE()
    configuration = SimpleNamespace(
        n_atoms=2,
        charge=0,
        spin_multiplicity=1,
        atoms=_FakeAtoms(atomic_numbers=[11, 17], formal_charge=[0, 0]),
    )
    P = {
        "fragments": "specified",
        "fragment atoms": "1; 2",
        "fragment charges": "1, -1",
    }
    fragments = node._fragments(P, configuration)
    assert [f.charge for f in fragments] == [1, -1]


def test_bsse_fragments_wrong_charge_count_raises():
    node = orca_step.BSSE()
    configuration = SimpleNamespace(n_atoms=3, charge=0, spin_multiplicity=1)
    P = {
        "fragments": "specified",
        "fragment atoms": "1; 2-3",
        "fragment charges": "1, -1, 0",  # 3 charges, only 2 fragments
    }
    with pytest.raises(RuntimeError, match="fragment charges.*fragments found"):
        node._fragments(P, configuration)


def test_bsse_fragments_auto_needs_at_least_two_molecules():
    node = orca_step.BSSE()
    configuration = SimpleNamespace(
        n_atoms=3,
        charge=0,
        spin_multiplicity=1,
        find_molecules=lambda as_indices=True: [[0, 1, 2]],
    )
    P = {"fragments": "auto (molecules)", "fragment atoms": "", "fragment charges": ""}
    with pytest.raises(RuntimeError, match="at least two"):
        node._fragments(P, configuration)


def test_bsse_run_wires_charges_ghosts_and_combines_energy(tmp_path, monkeypatch):
    """End-to-end (energy-only, ORCA stubbed) check of run()'s new wiring: the
    Na+/Cl- fragment charges reach the right jobs, the ghost sets are the
    complement of each fragment, and the assembled energy/interaction numbers
    match seamm_bsse.combine()'s algebra for hand-picked energies."""
    import seamm
    from seamm.variables import Variables

    monkeypatch.setattr(seamm, "flowchart_variables", Variables())

    node = orca_step.BSSE()
    node._id = ("1",)
    node.flowchart = SimpleNamespace(root_directory=str(tmp_path))

    configuration = SimpleNamespace(
        n_atoms=2,
        charge=0,
        spin_multiplicity=1,
        atoms=_FakeAtoms(
            ["Na", "Cl"], [(0.0, 0.0, 0.0), (3.0, 0.0, 0.0)], atomic_numbers=[11, 17]
        ),
    )
    node.get_system_configuration = lambda arg: (None, configuration)

    energies = {
        "cluster": -1000.00,
        "1-in-cluster": -500.05,  # Na, in the Na/Cl cluster basis
        "2-in-cluster": -500.10,  # Cl, in the Na/Cl cluster basis
        "1-alone": -500.00,  # Na alone
        "2-alone": -500.02,  # Cl alone
    }
    calls = []

    def fake_orca_job_task(
        keyword_line,
        config,
        charge,
        multiplicity,
        atom_indices=None,
        ghost_atoms=None,
        directory=None,
        extra_blocks="",
        make_wfx=False,
        key="orca",
        sthresh_retry=None,
    ):
        label = Path(directory).name
        assert key == label
        # A failed SCF is retried with SThresh 1e-6 by default
        assert sthresh_retry == 1.0e-06
        calls.append(
            {
                "label": label,
                "keyword_line": keyword_line,
                "charge": charge,
                "multiplicity": multiplicity,
                "atom_indices": tuple(atom_indices),
                "ghost_atoms": frozenset(ghost_atoms or []),
                "extra_blocks": extra_blocks,
            }
        )
        return SimpleNamespace(key=key, directory=directory)

    class FakeTaskSet:
        """All the sub-jobs run together in one TaskSet."""

        instances = []

        def __init__(self, node, directory=None):
            self.tasks = []
            FakeTaskSet.instances.append(self)

        def add(self, task):
            self.tasks.append(task)

        def run(self):
            for task in self.tasks:
                yield SimpleNamespace(key=task.key, ok=True)

    import orca_step.bsse as bsse_module

    monkeypatch.setattr(bsse_module.seamm_exec, "TaskSet", FakeTaskSet)
    node.orca_job_task = fake_orca_job_task
    node._check_task_result = lambda result, directory: None
    node._report_run_location = lambda result, directory: None
    node._parse_output = lambda path: {
        "energy": energies[Path(path).parent.name],
        "success": True,
    }

    captured_analyze = {}
    node.analyze = lambda **kwargs: captured_analyze.update(kwargs)
    node._cite_references = lambda P: None
    node._cite_bsse = lambda: None
    node.next = lambda: None

    P = {
        "use model chemistry": "no",
        "method": "HF",
        "basis": "def2-SVP",
        "basis source": "ORCA internal",
        "auxiliary basis": "none",
        "grid": "default",
        "scf convergence": "default",
        "extra keywords": "",
        "basis set extrapolation": "none",
        "save wavefunction": "no",
        "compute gradient": "no",
        "optimize monomers": "no",
        "fragments": "specified",
        "fragment atoms": "1; 2",
        "fragment charges": "1, -1",
    }
    node.parameters = SimpleNamespace(current_values_to_dict=lambda context=None: P)

    node.run()

    # Per-job charge threading: fragment 1 (Na, +1) and fragment 2 (Cl, -1),
    # the cluster job neutral, each -in-cluster job at its OWN fragment's
    # charge (not the cluster's), each -alone job likewise.
    # One TaskSet held all five sub-jobs
    assert len(FakeTaskSet.instances) == 1
    assert len(FakeTaskSet.instances[0].tasks) == 5
    by_label = {c["label"]: c for c in calls}
    # HF needs no method-specific '%' blocks.
    assert all(c["extra_blocks"] == "" for c in calls)
    # Every job has Na (ghosts included) or is a bare ion, so every job uses
    # exact exchange (orca_step#44).
    for label, c in by_label.items():
        assert "NoCOSX" in c["keyword_line"].split(), label
    assert by_label["cluster"]["charge"] == 0
    assert by_label["1-in-cluster"]["charge"] == 1
    assert by_label["2-in-cluster"]["charge"] == -1
    assert by_label["1-alone"]["charge"] == 1
    assert by_label["2-alone"]["charge"] == -1

    # Ghost sets: each -in-cluster job ghosts exactly the OTHER fragment.
    assert by_label["1-in-cluster"]["ghost_atoms"] == frozenset({1})
    assert by_label["2-in-cluster"]["ghost_atoms"] == frozenset({0})
    assert by_label["1-alone"]["ghost_atoms"] == frozenset()
    assert by_label["1-alone"]["atom_indices"] == (0,)
    assert by_label["2-alone"]["atom_indices"] == (1,)

    # The assembled data matches seamm_bsse.combine()'s algebra by hand:
    #   delta = (in1 - alone1) + (in2 - alone2)
    #         = (-500.05 - -500.00) + (-500.10 - -500.02) = -0.05 + -0.08 = -0.13
    #   energy = cluster - delta = -1000.00 - (-0.13) = -999.87
    data = captured_analyze["data"]
    assert data["energy"] == pytest.approx(-999.87)
    assert data["uncorrected energy"] == pytest.approx(-1000.00)
    assert data["bsse correction"] == pytest.approx(0.13)
    assert "gradients" not in data  # energy-only


def test_read_engrad(tmp_path):
    """The Compound EnGrad file yields (energy, gradient); blank-line separated
    like the script writes it."""
    (tmp_path / "result.engrad").write_text(
        "\n\n\n 2\n\n\n\n   -1.5\n\n\n\n"
        "   0.1\n   0.2\n   0.3\n  -0.1\n  -0.2\n  -0.3\n"
    )
    energy, grad = orca_step.BSSE._read_engrad(tmp_path / "result.engrad")
    assert energy == -1.5
    assert grad == [[0.1, 0.2, 0.3], [-0.1, -0.2, -0.3]]
    # Missing file -> (None, None).
    assert orca_step.BSSE._read_engrad(tmp_path / "missing.engrad") == (None, None)


# ---------------------------------------------------------------------------
# DLPNO double hybrids: the parent functional on the '!' line plus
# '%mp2 DLPNO true end' (ORCA 6.1.1 rejects e.g. 'DLPNO-REVDSD-PBEP86-D4/2021')
# ---------------------------------------------------------------------------
def _dlpno_P(functional="DLPNO-REVDSD-PBEP86-D4/2021", **extra):
    return {
        **_extra_input_base(),
        "method": "DFT",
        "functional type": "global double-hybrid",
        "functional": functional,
        "auxiliary basis": "AutoAux",
        "results": {"gradients": {}},
        **extra,
    }


def test_dlpno_double_hybrid_catalog():
    """Each analytic-gradient ground-state double hybrid has a DLPNO variant
    that names its parent keyword; the broken/excited-state ones do not."""
    funcs = orca_step.metadata["functionals"]
    rec = funcs["DLPNO-REVDSD-PBEP86-D4/2021"]
    assert rec["dlpno_of"] == "REVDSD-PBEP86-D4/2021"
    assert rec["category"] == "global double-hybrid"
    assert rec["gradients"] == "analytic"
    assert "orca_dft_id126" in rec["citations"]
    assert funcs["DLPNO-WB2PLYP"]["category"] == "range-separated double-hybrid"
    for name in (
        "WB97M(2)",
        "WB97X-2",
        "PWPB95",
        "DSD-PBEB95",
        "WPR2SCAN50",
        "KPR2SCAN50",
        "SCS-PBE-QIDH",
        "B3LYP",
    ):
        assert f"DLPNO-{name}" not in funcs
    # Every variant's parent is a real (non-DLPNO) catalog entry.
    for name, rec in funcs.items():
        if "dlpno_of" in rec:
            assert name == f"DLPNO-{rec['dlpno_of']}"
            assert "dlpno_of" not in funcs[rec["dlpno_of"]]


def test_dlpno_double_hybrid_input():
    """The '!' line carries the parent functional (with EnGrad) and the %mp2
    block turns on DLPNO; the canonical functional gets no block."""
    node = orca_step.Energy()
    P = _dlpno_P()
    line = node.keyword_line(P)
    assert line.split()[0] == "REVDSD-PBEP86-D4/2021"
    assert "EnGrad" in line and "DLPNO" not in line
    blocks, _ = node.extra_input(P)
    assert blocks == "%mp2 DLPNO true end"
    # BSSE passes the same block to each of its counterpoise sub-jobs.
    assert orca_step.BSSE().method_blocks(P) == "%mp2 DLPNO true end"

    canonical = _dlpno_P("REVDSD-PBEP86-D4/2021")
    assert node.keyword_line(canonical).split()[0] == "REVDSD-PBEP86-D4/2021"
    assert node.extra_input(canonical)[0] == ""


def test_dlpno_double_hybrid_from_model_chemistry():
    """The aliased DLPNO model chemistry round-trips to the parent keyword +
    %mp2 block, and keeps its own identity in the stored model string."""
    key = "ORCA:DFT@DLPNO-REVDSD-PBEP86-D4_2021/def2-TZVP"
    opts = orca_step.ORCAStep.get_model_chemistry_options(mdi_only=True)
    assert opts[key]["mdi_method_arg"] == "DLPNO-REVDSD-PBEP86-D4/2021"

    node = orca_step.Energy()
    _stub_model_chemistry(
        node,
        {
            "level": key,
            "owner": "ORCA",
            "type": "DFT",
            "method": "DLPNO-REVDSD-PBEP86-D4_2021",
            "basis": "def2-TZVP",
        },
    )
    P = {**_dlpno_P(), "use model chemistry": "yes", "basis set extrapolation": "none"}
    assert node.keyword_line(P).startswith("REVDSD-PBEP86-D4/2021 def2-TZVP AutoAux")
    assert node.method_blocks(P) == "%mp2 DLPNO true end"
    assert node._model_string(P) == "DFT@DLPNO-REVDSD-PBEP86-D4_2021/def2-TZVP"


def test_dlpno_double_hybrid_open_shell_gradient_rejected():
    """ORCA has DLPNO-MP2 gradients only for RHF: open-shell jobs needing a
    gradient stop early; energies (incl. NumGrad) and closed shell are fine."""
    node = orca_step.Energy()
    check = node._check_dlpno_open_shell
    dlpno = "DLPNO-REVDSD-PBEP86-D4/2021"
    for line in (
        "REVDSD-PBEP86-D4/2021 def2-SVP EnGrad",
        "REVDSD-PBEP86-D4/2021 def2-SVP TightOpt",
        "REVDSD-PBEP86-D4/2021 def2-SVP NumFreq",
    ):
        with pytest.raises(RuntimeError, match="closed-shell"):
            check(dlpno, line, 2)
        check(dlpno, line, 1)  # closed shell: fine
        check("REVDSD-PBEP86-D4/2021", line, 2)  # canonical: fine
    check(dlpno, "REVDSD-PBEP86-D4/2021 def2-SVP", 2)
    check(dlpno, "REVDSD-PBEP86-D4/2021 def2-SVP EnGrad NumGrad", 2)


def test_dlpno_double_hybrid_mdi_engine(tmp_path):
    """The MDI engine is launched with the parent keyword and --dlpno (and no
    analytic Hessian); orca_mdi writes the %mp2 block."""
    (tmp_path / "orca.ini").write_text("[local]\ncode = /opt/orca/orca\n")

    def argv(method):
        return orca_step.ORCAStep.get_mdi_engine_command(
            _FakeExecutor("local"),
            {"root": str(tmp_path)},
            method=method,
            basis="def2-TZVP",
            port=8021,
        )

    dlpno = argv("DLPNO-REVDSD-PBEP86-D4/2021")
    # The parent keyword, with VERYTIGHTSCF for the double hybrid's gradient
    assert dlpno[dlpno.index("--method") + 1] == "REVDSD-PBEP86-D4/2021 VERYTIGHTSCF"
    assert "--dlpno" in dlpno
    assert dlpno[dlpno.index("--hessian") + 1] == "no"
    assert "--dlpno" not in argv("REVDSD-PBEP86-D4/2021")

    mod = _load_orca_mdi()
    text = mod.orca_input(
        "REVDSD-PBEP86-D4/2021 AutoAux",
        "def2-SVP",
        0,
        1,
        ["H", "H"],
        [[0, 0, 0], [0, 0, 0.74]],
        ncores=4,
        blocks="%mp2 DLPNO true end",
    )
    lines = text.splitlines()
    assert (
        lines[0] == "! REVDSD-PBEP86-D4/2021 AutoAux def2-SVP TIGHTSCF DEFGRID3 EnGrad"
    )
    assert lines.index("%mp2 DLPNO true end") < lines.index("* xyz 0 1")


def test_dlpno_double_hybrid_frequencies_numerical():
    """Like its parent, a DLPNO double hybrid has no analytic Hessian."""
    assert orca_step.method_has_analytic_hessian("DLPNO-B2PLYP") is False


def test_exact_exchange_keywords():
    """A lone atom or bare ion, or any job with an atom of Na, Mg, Zn, B or P
    (ghosts included), gets NoCOSX: ORCA's default COSX mis-builds the virtuals
    of e.g. Na+/Mg2+/Zn2+ from scratch and gives spurious forces for Na, BF4-
    and PF6- (orca_step#44). Other jobs, or a user-chosen exchange scheme, are
    left alone."""
    kw = orca_step.Energy.exact_exchange_keywords
    line = "REVDSD-PBEP86-D4/2021 def2-TZVPPD AutoAux TIGHTSCF"
    assert kw(line, ["O"]) == "NoCOSX"
    assert kw(line, ["O", "H", "H"]) == ""
    assert kw(line, ["Cl", "O", "H", "H"]) == ""
    for element in ("Na", "Mg", "Zn", "B", "P"):
        assert kw(line, [element, "O", "H", "H"]) == "NoCOSX", element
    # Small or moderate COSX errors, and exact exchange is ~3x dearer
    for element in ("Li", "K", "Ca", "Rb", "Cs", "Sr", "Ba", "F"):
        assert kw(line, [element, "O", "H", "H"]) == "", element
    assert kw(line, ["Li", "O", "H", "H"], elements="Li Na") == "NoCOSX"
    assert kw(line, ["Cl", "Na:"]) == "NoCOSX"  # a ghost Na counts
    assert kw(line, ["Na", "Cl"], elements="none") == ""
    assert kw(line, ["Na"], elements="none") == "NoCOSX"  # still one center
    assert kw(line, ["Cl", "O"], elements="Cl") == "NoCOSX"
    for scheme in ("RIJK", "rijcosx", "NoCOSX", "NORI", "RIJONX"):
        assert kw(f"{line} {scheme}", ["Na"]) == ""
        assert kw(f"{line} {scheme}", ["Na", "Cl"]) == ""


def test_template_leaves_code_to_the_path(tmp_path, monkeypatch):
    """The shipped orca.ini sets no 'code', so ORCA is found on the PATH (by its
    full path) until the user gives one."""
    import configparser
    import importlib.resources

    template = importlib.resources.files("orca_step") / "data" / "orca.ini"
    config = configparser.ConfigParser()
    config.read_string(template.read_text())
    assert config["local"].get("code", "") == ""

    (tmp_path / "orca.ini").write_text(template.read_text())
    monkeypatch.setattr(
        orca_step.orca_step.shutil, "which", lambda name: f"/opt/orca/{name}"
    )
    result = orca_step.ORCAStep.get_executor_config(
        _FakeExecutor("local"), {"root": str(tmp_path)}
    )
    assert result["code"] == "/opt/orca/orca"


def test_bare_orca_name_becomes_the_full_path(monkeypatch):
    from orca_step.orca_step import full_orca_path

    monkeypatch.setattr(
        orca_step.orca_step.shutil, "which", lambda name: f"/opt/orca/{name}"
    )
    assert full_orca_path("orca") == "/opt/orca/orca"
    assert full_orca_path("") == "/opt/orca/orca"
    assert full_orca_path("/Users/me/orca_6_1_1/orca") == "/Users/me/orca_6_1_1/orca"
    monkeypatch.setattr(orca_step.orca_step.shutil, "which", lambda name: None)
    assert full_orca_path("") == ""
    assert full_orca_path("orca") == "orca"


def test_tidy_keyword_line_duplicate_scf():
    """The SCF setting's TIGHTSCF plus 'TightSCF' in the extra keywords: ORCA
    refuses the repeat, so it is dropped (Testing/test.flow, 2026-10-02)."""
    from orca_step.orca_base import tidy_keyword_line

    line, notes = tidy_keyword_line(
        "B3LYP AutoAux TIGHTSCF keepdensity TightSCF NormalOpt"
    )
    assert line == "B3LYP AutoAux TIGHTSCF keepdensity NormalOpt"
    assert notes == []


def test_tidy_keyword_line_extra_preset_wins():
    """A different preset typed in the extra keywords overrides the setting."""
    from orca_step.orca_base import tidy_keyword_line

    line, notes = tidy_keyword_line("B3LYP def2-SVP DEFGRID3 TIGHTSCF VeryTightSCF")
    assert line == "B3LYP def2-SVP DEFGRID3 VeryTightSCF"
    assert len(notes) == 1 and "TIGHTSCF" in notes[0] and "VeryTightSCF" in notes[0]
    line, notes = tidy_keyword_line("B3LYP DEFGRID3 TIGHTSCF defgrid2")
    assert line == "B3LYP TIGHTSCF defgrid2"
    assert len(notes) == 1


def test_tidy_keyword_line_unchanged():
    """A clean line, including parenthesized keywords, is left exactly as is."""
    from orca_step.orca_base import tidy_keyword_line

    text = "DLPNO-CCSD(T) Extrapolate(2/3,cc) AutoAux TIGHTSCF EnGrad"
    assert tidy_keyword_line(text) == (text, [])


def test_fingerprint_ignores_pal_and_maxcore():
    """Restart must not redo a calculation because the machine changed size."""
    from orca_step.orca_base import _fingerprint

    def inp(ncores, maxcore):
        return {
            "orca.inp": f"! B3LYP def2-SVP\n%pal nprocs {ncores} end\n"
            f"%maxcore {maxcore}\n* xyz 0 1\nO 0 0 0\n*\n"
        }

    assert _fingerprint(inp(4, 2000), False) == _fingerprint(inp(16, 6000), False)
    assert _fingerprint(inp(4, 2000), False) != _fingerprint(inp(4, 2000), True)
    other = {"orca.inp": inp(4, 2000)["orca.inp"].replace("O 0 0 0", "O 0 0 1")}
    assert _fingerprint(inp(4, 2000), False) != _fingerprint(other, False)


def test_estimated_seconds_orders_jobs_sensibly():
    from orca_step.orca_base import estimated_seconds

    water = estimated_seconds("B3LYP def2-SVP", 3)
    assert water < 60  # inline-sized
    assert estimated_seconds("B3LYP def2-SVP", 30) > water
    assert estimated_seconds("CCSD(T) def2-SVP", 3) > water
    assert estimated_seconds("B3LYP def2-TZVPPD", 3) > estimated_seconds(
        "B3LYP def2-TZVPP", 3
    )
    assert estimated_seconds("revDSD-PBEP86-D4/2021 def2-QZVPP EnGrad", 12) > 60


def test_orca_2aim_follows_the_code_path():
    from orca_step.orca_base import _orca_2aim

    assert _orca_2aim({"code": "/opt/orca_6/orca"}) == "{code_dir}/orca_2aim"
    assert _orca_2aim({"code": "orca"}) == "orca_2aim"


def test_check_task_result(tmp_path):
    node = orca_step.BSSE()
    node._id = ("1",)  # for its indentation in the output
    TR = seamm_exec.TaskResult
    node._check_task_result(TR(key="orca", state="finished", returncode=0), tmp_path)
    # A failure that ran: noted, then parsed as always
    node._check_task_result(
        TR(key="orca", state="failed", returncode=0, reason="success check: x"),
        tmp_path,
    )
    with pytest.raises(RuntimeError, match="attempts exhausted"):
        node._check_task_result(
            TR(
                key="orca",
                state="failed",
                returncode=0,
                reason="attempts exhausted: 3 attempts",
            ),
            tmp_path,
        )
    with pytest.raises(RuntimeError, match="could not be run"):
        node._check_task_result(
            TR(key="orca", state="failed", reason="the task could not be run"),
            tmp_path,
        )


def test_orca_mdi_bse_basis_goes_to_a_basis_file(tmp_path):
    """A 'bse:NAME' basis is fetched from the Basis Set Exchange into basis.bas
    and named with %basis GTOName; the '!' line then has no basis."""
    mod = _load_orca_mdi()
    basis, block = mod.basis_keyword_and_block("bse:def2-SVP", [8, 1, 1], tmp_path)
    assert basis == ""
    assert block == '%basis GTOName "basis.bas" end'
    text = (tmp_path / "basis.bas").read_text()
    assert "OXYGEN" in text.upper() and "HYDROGEN" in text.upper()
    inp = mod.orca_input(
        "B3LYP AutoAux",
        basis,
        0,
        1,
        ["O", "H", "H"],
        [[0, 0, 0], [0, 0, 1], [0, 1, 0]],
        blocks=block,
    )
    assert inp.splitlines()[0] == "! B3LYP AutoAux TIGHTSCF DEFGRID3 EnGrad"
    assert '%basis GTOName "basis.bas" end' in inp
    # An ORCA basis passes through
    assert mod.basis_keyword_and_block("def2-TZVP", [8], tmp_path) == (
        "def2-TZVP",
        "",
    )


def test_orca_mdi_bse_basis_with_a_real_orca(tmp_path):
    """End to end through the engine's input path with the real binary."""
    import shutil
    import subprocess

    orca = shutil.which("orca")
    if orca is None:
        pytest.skip("ORCA is not installed")
    mod = _load_orca_mdi()
    basis, block = mod.basis_keyword_and_block("bse:def2-SVP", [8, 1, 1], tmp_path)
    inp = mod.orca_input(
        "HF",
        basis,
        0,
        1,
        ["O", "H", "H"],
        [[0.0, 0.0, 0.117], [0.0, 0.757, -0.469], [0.0, -0.757, -0.469]],
        blocks=block,
    )
    (tmp_path / "orca.inp").write_text(inp)
    out = subprocess.run(
        [orca, "orca.inp"], cwd=tmp_path, capture_output=True, text=True
    ).stdout
    e_bse = mod.parse_energy(out)
    (tmp_path / "orca.inp").write_text(
        mod.orca_input(
            "HF",
            "def2-SVP",
            0,
            1,
            ["O", "H", "H"],
            [[0.0, 0.0, 0.117], [0.0, 0.757, -0.469], [0.0, -0.757, -0.469]],
        )
    )
    out = subprocess.run(
        [orca, "orca.inp"], cwd=tmp_path, capture_output=True, text=True
    ).stdout
    e_orca = mod.parse_energy(out)
    assert e_bse is not None and abs(e_bse - e_orca) < 1e-6


def test_mpi_env_single_copy_follows_ptrace_scope(monkeypatch, tmp_path):
    """Where Yama forbids ptrace between the ranks, CMA single-copy cannot work
    and OpenMPI floods orca.err with warnings (ChemAI, 2026-10-08): ask for no
    single-copy mechanism there, and leave it alone where CMA is allowed."""
    from orca_step import orca_base

    scope = tmp_path / "ptrace_scope"
    monkeypatch.setattr(orca_base, "YAMA_PTRACE_SCOPE", str(scope))

    def env_for(value, n_cores=4):
        if value is None:
            scope.unlink(missing_ok=True)
        else:
            scope.write_text(f"{value}\n")
        return orca_base.mpi_env(n_cores, {"installation": "modules"})[0]

    key = "OMPI_MCA_btl_vader_single_copy_mechanism"
    assert env_for(1)[key] == "none"
    assert env_for(2)[key] == "none"
    assert key not in env_for(0)
    assert key not in env_for(None)  # no Yama: macOS
    assert key not in env_for(1, n_cores=1)  # serial: no MPI at all


def test_mpi_env_uses_shared_memory_for_parallel_runs(monkeypatch, tmp_path):
    """A parallel ORCA run is always on one node, so it uses shared memory and
    not InfiniBand: on a busy InfiniBand node UCX runs out of queue pairs and
    runs die at random (Owl, 2026-10-08). Set under SLURM too."""
    from orca_step import orca_base

    for slurm in (False, True):
        if slurm:
            monkeypatch.setenv("SLURM_JOB_ID", "123")
        else:
            monkeypatch.delenv("SLURM_JOB_ID", raising=False)
        env, _ = orca_base.mpi_env(4, {"installation": "modules"})
        assert env["OMPI_MCA_pml"] == "ob1"
        assert env["OMPI_MCA_btl"] == "self,vader"
        assert env["OMPI_MCA_osc"] == "^ucx"
    env, _ = orca_base.mpi_env(1, {"installation": "modules"})
    assert not any(k.startswith("OMPI_MCA_") for k in env)

    # OpenMPI 5 calls the shared-memory transport "sm"
    bindir = tmp_path / "bin"
    bindir.mkdir()
    (bindir / "mpirun").write_text("")
    monkeypatch.setattr(orca_base, "_mpirun_version", lambda m: ("Open MPI", 5))
    env, _ = orca_base.mpi_env(4, {"library-path": str(tmp_path / "lib")})
    assert env["OMPI_MCA_btl"] == "self,sm"
    monkeypatch.setattr(orca_base, "_mpirun_version", lambda m: ("Open MPI", 4))
    env, _ = orca_base.mpi_env(4, {"library-path": str(tmp_path / "lib")})
    assert env["OMPI_MCA_btl"] == "self,vader"


def test_mpi_env_transport_survives_a_module_load(monkeypatch, tmp_path):
    """The shared-memory settings are also exported in the command, which runs
    after 'module load': ARC's OpenMPI module sets OMPI_MCA_pml=ucx, which replaced
    the environment's settings, so ORCA died on a node whose UCX failed (tc128,
    2026-10-19)."""
    import subprocess

    from orca_step import orca_base

    monkeypatch.setattr(orca_base, "_cma_allowed", lambda: True)
    env, lib_prefix = orca_base.mpi_env(4, {"installation": "modules"})
    joined = " ".join(lib_prefix)
    for name in ("OMPI_MCA_pml", "OMPI_MCA_btl", "OMPI_MCA_osc"):
        assert f"export {name}=" in joined
    # A stand-in for the module, then the prefix, as the executor runs them
    script = (
        "export OMPI_MCA_pml=ucx OMPI_MCA_btl='^uct,ofi'\n"
        + joined
        + " echo $OMPI_MCA_pml $OMPI_MCA_btl $OMPI_MCA_osc"
    )
    out = subprocess.run(["bash", "-c", script], capture_output=True, text=True)
    assert out.stdout.split() == ["ob1", env["OMPI_MCA_btl"], "^ucx"]

    _, lib_prefix = orca_base.mpi_env(1, {"installation": "modules"})
    assert "OMPI_MCA" not in " ".join(lib_prefix)


def test_wfx_from_the_relaxed_mp2_density():
    """'MP2 relaxed' adds the natural orbitals of the relaxed MP2 density to the
    %mp2 block (merged with DLPNO's), which orca_2aim then uses for the wfx;
    'SCF', or no wfx, leaves the blocks as they were (science, 2026-10-21)."""
    node = orca_step.Energy()
    relaxed = {"save wavefunction": "yes", "wfx density": "MP2 relaxed"}
    P = _dlpno_P(**relaxed)
    assert node.method_blocks(P) == ("%mp2 DLPNO true Density relaxed NatOrbs true end")
    P = _dlpno_P("REVDSD-PBEP86-D4/2021", **relaxed)
    assert node.method_blocks(P) == "%mp2 Density relaxed NatOrbs true end"
    for other in (
        {"save wavefunction": "yes", "wfx density": "SCF"},
        {"save wavefunction": "no", "wfx density": "MP2 relaxed"},
    ):
        assert node.method_blocks(_dlpno_P(**other)) == "%mp2 DLPNO true end"
        assert node.method_blocks(_dlpno_P("REVDSD-PBEP86-D4/2021", **other)) == ""


def test_relaxed_mp2_density_is_refused_where_unavailable():
    """No MP2 part, or an open-shell DLPNO double hybrid (ORCA: densities only
    for RHF): the step stops before running."""
    node = orca_step.Energy()
    relaxed = {"save wavefunction": "yes", "wfx density": "MP2 relaxed"}
    with pytest.raises(RuntimeError, match="needs an MP2 or double-hybrid"):
        node._check_wfx_density(relaxed, "B3LYP", 1)
    with pytest.raises(RuntimeError, match="only for closed-shell"):
        node._check_wfx_density(relaxed, "DLPNO-REVDSD-PBEP86-D4/2021", 2)
    node._check_wfx_density(relaxed, "REVDSD-PBEP86-D4/2021", 2)  # canonical: fine
    node._check_wfx_density(relaxed, "RI-MP2", 1)
    node._check_wfx_density(
        {"save wavefunction": "yes", "wfx density": "SCF"}, "B3LYP", 1
    )


def test_wfx_density_applies_only_with_an_mp2_part():
    """The choice is offered only when the wfx is written and the method has an
    MP2 part (unknown with the model chemistry, so offered then)."""
    P = orca_step.EnergyParameters()
    base = {"use model chemistry": "no", "save wavefunction": "yes"}
    assert P.applies("wfx density", {**base, "method": "RI-MP2"})
    assert P.applies(
        "wfx density",
        {**base, "method": "DFT", "functional": "REVDSD-PBEP86-D4/2021"},
    )
    assert not P.applies(
        "wfx density", {**base, "method": "DFT", "functional": "B3LYP"}
    )
    assert not P.applies("wfx density", {**base, "method": "HF"})
    assert not P.applies(
        "wfx density", {**base, "method": "RI-MP2", "save wavefunction": "no"}
    )
    assert P.applies("wfx density", {**base, "use model chemistry": "yes"})
    assert not orca_step.FrequenciesParameters().applies(
        "wfx density", {**base, "method": "RI-MP2"}
    )


def test_orca_2aim_log_tells_the_density(tmp_path):
    """orca_2aim's log says whether it used the MP2 natural orbitals; orca.mp2nat
    itself is cleaned up with ORCA's other intermediate files."""
    from orca_step.energy import used_mp2_natural_orbitals

    log = tmp_path / "orca_2aim.out"
    log.write_text("Check for input file     ... (mp2nat file orca.mp2nat) ... done\n")
    assert used_mp2_natural_orbitals(tmp_path)
    log.write_text(
        "Check for input file     ... (mp2nat file orca.mp2nat not available - "
        "using orca.gbw ... done\n"
    )
    assert not used_mp2_natural_orbitals(tmp_path)
    log.unlink()
    assert not used_mp2_natural_orbitals(tmp_path)
    (tmp_path / "orca.mp2nat").write_text("")
    assert used_mp2_natural_orbitals(tmp_path)


def test_wfx_mode_writes_all_natural_orbitals():
    """The relaxed density's wfx is written with every natural orbital (orca_2aim
    -useall); by default orca_2aim keeps only as many as there are occupied SCF
    orbitals, which hold slightly fewer electrons than the molecule, and Chargemol
    refuses the file (Na+ water: 19.95 of 20)."""
    from orca_step.orca_base import _orca_2aim_options

    assert orca_step.Energy.wfx_mode({"save wavefunction": "no"}) is False
    assert orca_step.Energy.wfx_mode({"save wavefunction": "yes"}) is True
    relaxed = {"save wavefunction": "yes", "wfx density": "MP2 relaxed"}
    assert orca_step.Energy.wfx_mode(relaxed) == "all"
    assert _orca_2aim_options("all") == ["-useall"]
    assert _orca_2aim_options(True) == []


def test_engine_parses_spin():
    """The MDI engine's <SPIN values come from ORCA's <S**2> lines (an excerpt of a
    real ORCA 6.1.1 UKS run of the CH3 radical, r2SCAN-3c); a closed-shell output
    has none, and gives NaN."""
    import math

    mdi = _load_orca_mdi()
    text = (
        Path(__file__).parent / "data" / "engine_uks" / "orca_s2_excerpt.out"
    ).read_text()
    assert mdi.parse_spin(text) == pytest.approx((0.755550, 0.75))
    s2, ideal = mdi.parse_spin("FINAL SINGLE POINT ENERGY   -40.5\n")
    assert math.isnan(s2) and math.isnan(ideal)


def test_engine_advertises_spin():
    """<SPIN is registered with the engine's commands and answered."""
    path = importlib.resources.files("orca_step") / "data" / "orca_mdi.py"
    source = path.read_text()
    assert '"<SPIN",' in source
    assert 'command == "<SPIN"' in source


def test_engine_cleans_the_previous_runs_files(tmp_path):
    """Before each ORCA run the MDI engine removes what the previous run left
    (the density container, engrad, hess ...) and keeps only orca.gbw for the
    SCF guess and files that are not ORCA's (6043, 2026-11-25: an AnFreq run
    found the EnGrad run's old DensityContainer and gave a garbage Hessian)."""
    m = _load_orca_mdi()
    for name in (
        "orca.gbw",
        "orca.densities",
        "orca.densitiesinfo",
        "orca.engrad",
        "orca.ges",
        "orca.hess",
        "orca.property.txt",
        "orca.out",
        "basis.bas",
    ):
        (tmp_path / name).write_text("x")
    removed = m.clean_workdir(tmp_path)
    assert sorted(p.name for p in tmp_path.iterdir()) == ["basis.bas", "orca.gbw"]
    assert "orca.densities" in removed and "orca.gbw" not in removed
    # nothing left to remove: nothing reported
    assert m.clean_workdir(tmp_path) == []
