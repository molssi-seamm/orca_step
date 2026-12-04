# -*- coding: utf-8 -*-

"""Stevedore helper for the main ORCA node."""

import configparser
import importlib.resources
import os
from pathlib import Path
import re
import shutil
import sys

import orca_step
from .frozen_core import model_chemistry_capabilities


def full_orca_path(code):
    """The full path of the ORCA executable, which ORCA must be invoked by.

    A bare name such as ``orca`` (from orca.ini, or empty to mean the PATH) is
    looked up on the PATH; anything else is returned unchanged. Returns "" if
    ORCA cannot be found.
    """
    code = (code or "").strip()
    if code == "":
        return shutil.which("orca") or ""
    if os.sep not in code and " " not in code:
        return shutil.which(code) or code
    return code


# Basis sets advertised with each method to the Model Chemistry step. ORCA can
# use any basis it knows; this is a curated, bounded set so the model-chemistry
# list does not explode. A user wanting another basis can set it explicitly in
# the ORCA dialog. (Broadening what the Model Chemistry step offers is a
# model_chemistry_step concern, not ORCA's.)
_ADVERTISED_BASES = ("def2-SVP", "def2-TZVP", "def2-QZVP", "cc-pVTZ")

# Functionals offered with the D4 dispersion correction as "<functional>-D4"
# (written "! <functional> D4"): those without dispersion of their own that the
# D4 model has parameters for (the dftd4 library's table). Double hybrids are
# left out; the ones with D4 have it in their own keyword.
D4_FUNCTIONALS = frozenset(
    (
        # GGA
        "BLYP", "BP86", "GLYP", "MPWLYP", "MPWPW", "OLYP", "PBE", "PW91", "PWP",
        "REVPBE", "RPBE", "RPW86PBE", "XLYP",
        # meta-GGA
        "M06L", "R2SCAN", "REVTPSS", "RSCAN", "SCANFUNC", "TPSS",
        # global hybrid
        "B1LYP", "B1P86", "B3LYP", "B3P86", "B3PW91", "BHANDHLYP", "M06",
        "MPW1LYP", "MPW1PW", "O3LYP", "PBE0", "PW1PW", "PW6B95", "R2SCAN0",
        "R2SCAN50", "R2SCANH", "REVPBE0", "REVPBE38", "TPSS0", "TPSSH", "X3LYP",
        # range-separated hybrid
        "CAM-B3LYP", "LC-BLYP", "WB97", "WB97X", "WR2SCAN",
    )
)  # fmt: skip


# Double hybrids offered with Grimme's D3 correction, as "<functional>-D3ZERO" (the
# original zero damping, Gaussian's GD3, written "! <functional> D3ZERO") and
# "<functional>-D3BJ" (Becke-Johnson damping, "! <functional> D3BJ"): those with D3
# parameters of both kinds. ORCA's plain "D3" means D3BJ, so it is not used.
D3_FUNCTIONALS = frozenset(("B2PLYP", "B2GP-PLYP", "mPW2PLYP", "PWPB95"))

# The dispersion corrections that can be added to a functional, as the suffix of the
# model-chemistry method, the ORCA keyword, and the functionals they are offered for
_DISPERSION_SUFFIXES = (
    ("-D3ZERO", "D3ZERO", D3_FUNCTIONALS),
    ("-D3BJ", "D3BJ", D3_FUNCTIONALS),
    ("-D4", "D4", D4_FUNCTIONALS),
)


def _is_orca_functional(name):
    upper = name.upper()
    return any(k.upper() == upper for k in orca_step.metadata["functionals"])


def split_dispersion(method):
    """``(functional, keyword)`` for a model-chemistry method with a dispersion
    correction -- "<functional>-D4", "<functional>-D3ZERO" or "<functional>-D3BJ" for
    a functional in :data:`D4_FUNCTIONALS` or :data:`D3_FUNCTIONALS` -- otherwise
    ``(method, "")``. Case-insensitive; the functional comes back as ORCA spells it.
    ORCA's own functionals win: WB97X-D4 is ORCA's keyword, not WB97X plus D4."""
    if _is_orca_functional(method):
        return method, ""
    upper = method.upper()
    for suffix, keyword, functionals in _DISPERSION_SUFFIXES:
        if upper.endswith(suffix):
            base = method[: -len(suffix)]
            for name in functionals:
                if name.upper() == base.upper():
                    return name, keyword
    return method, ""


#: ORCA's dispersion keywords, and the suffix each gives a functional in the model
#: chemistry ("D3" is ORCA's spelling of D3BJ)
_DISPERSION_KEYWORDS = {
    "D4": "-D4",
    "D3BJ": "-D3BJ",
    "D3": "-D3BJ",
    "D3ZERO": "-D3ZERO",
    "D2": "-D2",
}


def has_dispersion(method):
    """Whether a method's name already carries a dispersion correction: a
    "-D2/-D3.../-D4" suffix or part (wB97X-D3, revDSD-PBEP86-D4/2021) or
    VV10 ("-V", "-NL")."""
    upper = method.upper()
    return bool(re.search(r"-D\d", upper)) or upper.endswith(("-V", "-NL"))


def dispersion_suffix(extra_keywords):
    """The model-chemistry suffix ("-D4", "-D3BJ", ...) for the dispersion
    correction named in free-text ORCA keywords, or "" if there is none.

    A functional given with its dispersion in the extra keywords ("PBE0" plus
    "D4") is the same calculation as "PBE0-D4", and is labelled so."""
    for word in (extra_keywords or "").split():
        suffix = _DISPERSION_KEYWORDS.get(word.upper())
        if suffix:
            return suffix
    return ""


def mc_method_alias(functional):
    """A model-chemistry-safe spelling of a DFT functional keyword.

    The model-chemistry grammar reserves ``/`` (it separates method from basis),
    so functionals whose ORCA keyword contains ``/`` -- e.g.
    ``REVDSD-PBEP86-D4/2021`` -- cannot appear literally in a model-chemistry
    string. They are advertised with ``/`` replaced by ``_`` (no ORCA functional
    keyword contains ``_``, so this round-trips) and translated back to the real
    keyword when the ORCA step consumes the model chemistry (see
    ``Energy._method_basis_from_model_chemistry``).
    """
    return functional.replace("/", "_")


def method_has_analytic_hessian(method):
    """Whether ORCA has an *analytic* Hessian for `method` (a functional or a QC
    method keyword).

    Double hybrids, MP2 and RI-MP2 have an analytic gradient but NO analytic
    Hessian (they need NumFreq); (DLPNO-)CCSD(T) and the non-self-consistent
    double hybrids have neither. HF and the ordinary DFT functionals have an
    analytic Hessian. Used to decide whether the MDI
    engine should advertise ``<HESSIAN``.
    """
    functionals = orca_step.metadata["functionals"]
    # The D3 and D4 corrections have analytic second derivatives in ORCA; the
    # functional decides.
    method, _ = split_dispersion(method)
    for keyword in (" D4", " D3ZERO", " D3BJ"):
        if method.upper().endswith(keyword):
            method = method[: -len(keyword)]
    rec = functionals.get(method) or next(
        (r for k, r in functionals.items() if k.upper() == method.upper()), None
    )
    if rec is not None:
        category = rec.get("category", "")
        if "double-hybrid" in category or rec.get("gradients") == "numeric":
            return False
        return True
    # A non-DFT QC method: as its "hessians" entry says (MP2 and RI-MP2 have an
    # analytic gradient but no analytic Hessian in ORCA 6), else iff it has an
    # analytic gradient.
    rec = orca_step.metadata["methods"].get(method, {})
    return rec.get("hessians", rec.get("gradients", "analytic")) == "analytic"


def dlpno_parent(method):
    """The canonical double-hybrid ORCA keyword behind a DLPNO pseudo-functional
    (e.g. ``REVDSD-PBEP86-D4/2021`` for ``DLPNO-REVDSD-PBEP86-D4/2021``), or
    None if `method` is not one. See the DLPNO note in ``metadata.py``."""
    return orca_step.metadata["functionals"].get(method, {}).get("dlpno_of")


def orca_method_keyword(method):
    """The keyword to put on ORCA's '!' line for `method`: the parent functional
    for a DLPNO double hybrid (whose DLPNO-ness goes in a '%mp2' block, see
    :func:`orca_method_blocks`), otherwise `method` unchanged."""
    base, dispersion = split_dispersion(method)
    if dispersion:
        return f"{base} {dispersion}"
    return dlpno_parent(method) or method


def orca_method_blocks(method):
    """Any '%' input blocks `method` itself requires ('' if none): a DLPNO
    double hybrid needs ``%mp2 DLPNO true end``."""
    if dlpno_parent(method) is not None:
        return "%mp2 DLPNO true end"
    return ""


def _engine_method_words(method, precision=None):
    """The MDI engine's ``--method``: the ORCA keyword, plus VERYTIGHTSCF for a
    double hybrid, since the engine always computes the gradient (see
    ``orca_base.double_hybrid_scf``), or for ``precision="tight"``, which also
    asks for exact exchange (see :func:`tight_exchange_words`)."""
    from .orca_base import double_hybrid_scf

    keyword = orca_method_keyword(method)
    line, note = double_hybrid_scf(f"{keyword} EnGrad")
    words = keyword if note is None else f"{keyword} {line.split()[-1]}"
    if precision == "tight":
        if not any(w.upper().endswith("SCF") for w in words.split()):
            words += " VERYTIGHTSCF"
        words = tight_exchange_words(words)
    return words


def tight_exchange_words(words):
    """``words`` (ORCA '!' keywords) plus NOCOSX, unless they already choose an
    exchange scheme.

    For ``precision="tight"``, i.e. finite differences of gradients or Hessians:
    COSX evaluates the exchange on a grid that moves with the atoms, and the
    noise it leaves in the gradients (up to 18 meV/Å net force in sound
    double-hybrid gradients) is magnified in the force constants. Exact exchange
    leaves none. It does not change a method without exact exchange (GGAs,
    meta-GGAs), and an exchange scheme already in ``words`` (e.g. RIJCOSX in the
    extra keywords) is kept.
    """
    from .batch import engine_helpers

    schemes = engine_helpers()._EXCHANGE_SCHEME_KEYWORDS
    if any(w.upper() in schemes for w in words.split()):
        return words
    return f"{words} NOCOSX"


def mc_method_unalias(method):
    """Inverse of :func:`mc_method_alias`: the real ORCA functional keyword for a
    (possibly aliased) model-chemistry method, or the method unchanged if it is
    not an aliased functional."""
    known = (orca_step.metadata["functionals"], orca_step.metadata["methods"])
    if any(method in table for table in known):
        return method
    candidate = method.replace("_", "/")
    if any(candidate in table for table in known):
        # e.g. REVDSD-PBEP86-D4/2021, or CCSD(T)-F12D/RI
        return candidate
    return method


#: The explicitly-correlated (F12) model chemistries offered: method -> {F12 orbital
#: basis: its RI fitting basis}. The CABS is always <basis>-CABS. Only combinations
#: validated in production are offered: CCSD(T)-F12D/RI with cc-pVTZ-F12 and
#: cc-pVQZ/C is thermo's canonical F12 (part A, 2026-10-30; the fragment store's
#: rows from jobs 5608-5620 have exactly these settings).
F12_MODEL_CHEMISTRIES = {
    "CCSD(T)-F12D/RI": {
        "method": "CCSD(T)-F12D/RI",
        "words": "",
        "blocks": (),
        "bases": {"cc-pVTZ-F12": "cc-pVQZ/C"},
    },
    # thermo's DLPNO-F12 (part A validation, jobs 5516, 5536, 5560): TightPNO with
    # TCutPNO tightened to 1e-8. The PNO settings are in the name, so that the label
    # says which thresholds were used; ORCA's NormalPNO default is not offered.
    "DLPNO-CCSD(T)-F12D(TightPNO,TCutPNO=1e-8)": {
        "method": "DLPNO-CCSD(T)-F12D",
        "words": "TightPNO",
        "blocks": ("%mdci TCutPNO 1e-8 end",),
        "bases": {"cc-pVTZ-F12": "cc-pVQZ/C"},
    },
}


def f12_variant(method):
    """The F12 model chemistry for a method name (advertised or un-aliased), or
    None: its ORCA keyword, extra '!' words, '%' blocks and bases."""
    variant = F12_MODEL_CHEMISTRIES.get(method)
    if variant is None:
        variant = F12_MODEL_CHEMISTRIES.get(str(method).replace("_", "/"))
    return variant


class ORCAStep(object):
    """Helper class for the stevedore integration of the ORCA step."""

    my_description = {
        "description": "An interface for ORCA",
        "group": "Simulations",
        "name": "ORCA",
    }

    def __init__(self, flowchart=None, gui=None):
        pass

    @classmethod
    def get_model_chemistry_options(cls, periodic_only=False, mdi_only=False):
        """Return the model chemistries ORCA can provide.

        Advertises ``ORCA:<type>@<method>/<basis>`` for each method in the
        metadata paired with a curated set of basis sets. ORCA is molecular, so
        ``periodic_only`` returns nothing. ``mdi_only`` keeps only the methods
        drivable through the ``orca_mdi.py`` engine -- those with an analytic
        gradient (the engine always requests EnGrad); each such option carries
        the real ORCA keyword and basis in ``mdi_method_arg``/``mdi_basis_arg``.
        """
        # ORCA is molecular here, so nothing for a periodic-only request.
        if periodic_only:
            return {}

        options = {}
        for method, info in orca_step.metadata["methods"].items():
            # F12 methods need an F12 orbital basis with its CABS and fitting
            # basis, not the generic advertised bases: only the validated
            # combinations are offered (F12_MODEL_CHEMISTRIES), below.
            if "F12" in method.upper():
                continue
            mtype = info.get("type", "QC")
            # For DFT the specific functional is the "method"; advertise each one
            # (aliasing any '/' in the keyword) with its gradient availability.
            # Other methods are literal.
            if method == "DFT":
                # Not the 3c composites: they are methods of their own (CMP)
                entries = [
                    (
                        mc_method_alias(name),
                        name,
                        rec.get("gradients", "analytic"),
                    )
                    for name, rec in orca_step.metadata["functionals"].items()
                    if name not in orca_step.metadata["composite methods"]
                ]
                # The dispersion-corrected variants, e.g. R2SCAN-D4 -> "! R2SCAN D4"
                # and B2PLYP-D3ZERO -> "! B2PLYP D3ZERO"
                for suffix, keyword, functionals in _DISPERSION_SUFFIXES:
                    entries.extend(
                        (
                            f"{name}{suffix}",
                            f"{name} {keyword}",
                            orca_step.metadata["functionals"][name].get(
                                "gradients", "analytic"
                            ),
                        )
                        for name in sorted(functionals)
                        if name in orca_step.metadata["functionals"]
                        and not _is_orca_functional(f"{name}{suffix}")
                    )
            else:
                entries = [(method, method, info.get("gradients", "analytic"))]
            for adv_method, real, gradients in entries:
                # The MDI engine (orca_mdi.py) always requests EnGrad, so a
                # method is MDI-capable only if ORCA has an analytic gradient for
                # it -- excludes DLPNO-CCSD(T)/CCSD(T) and the non-self-consistent
                # wB97M(2)/wB97X-2. (Those remain available through the ordinary
                # file-based ORCA step, just not as a persistent MDI engine.)
                mdi_capable = gradients == "analytic"
                if mdi_only and not mdi_capable:
                    continue
                # A composite has its own basis, so none is offered with it
                composite = info.get("composite", False)
                for basis in (None,) if composite else _ADVERTISED_BASES:
                    key = (
                        f"ORCA:{mtype}@{adv_method}"
                        if composite
                        else f"ORCA:{mtype}@{adv_method}/{basis}"
                    )
                    options[key] = {
                        "model_chemistry": key,
                        "type": mtype,
                        "method": adv_method,
                        "basis": basis,
                        "description": real if composite else f"{real} / {basis}",
                        "periodic": False,
                        "mdi_capable": mdi_capable,
                        # The real (un-aliased) ORCA keyword + basis the engine
                        # needs, or None when not MDI-capable.
                        "mdi_method_arg": real if mdi_capable else None,
                        "mdi_basis_arg": basis if mdi_capable else None,
                        # The MDI engine runs ORCA once per structure, so many
                        # structures are better run as concurrent tasks.
                        "prefers_batch": True,
                        # A task can use several cores (%pal), so fewer
                        # structures than the job has cores share them out.
                        "parallel_tasks": True,
                        # Whether ORCA has an analytic Hessian for the method,
                        # so a step need not start an engine to ask.
                        "analytic_hessian": bool(
                            mdi_capable and method_has_analytic_hessian(real)
                        ),
                        "capabilities": model_chemistry_capabilities(mtype),
                    }
        for name, variant in F12_MODEL_CHEMISTRIES.items():
            method = variant["method"]
            info = orca_step.metadata["methods"][method]
            if mdi_only or info.get("gradients", "analytic") == "analytic":
                continue  # (no analytic F12 gradient in ORCA: never MDI-capable)
            adv_method = mc_method_alias(name)
            for basis, aux in variant["bases"].items():
                key = f"ORCA:{info.get('type', 'QC')}@{adv_method}/{basis}"
                options[key] = {
                    "model_chemistry": key,
                    "type": info.get("type", "QC"),
                    "method": adv_method,
                    "basis": basis,
                    "description": f"{name} / {basis} + {basis}-CABS, {aux}",
                    "periodic": False,
                    "mdi_capable": False,
                    "mdi_method_arg": None,
                    "mdi_basis_arg": None,
                    "prefers_batch": True,
                    "parallel_tasks": True,
                    "analytic_hessian": False,
                    # The fitting basis is part of the method (validated with it)
                    "aux_basis": aux,
                    "capabilities": model_chemistry_capabilities("QC"),
                }
        return options

    @classmethod
    def get_task(cls, configuration, model_chemistry, **kwargs):
        """A task computing ORCA's energy (and gradient) for one structure: the
        batch half of the Model Chemistry contract. See :mod:`orca_step.batch`."""
        from .batch import get_task

        return get_task(configuration, model_chemistry, **kwargs)

    @classmethod
    def can_run_task(cls, configuration, model_chemistry, **kwargs):
        """Whether :meth:`get_task` can run this structure (molecules only)."""
        from .batch import can_run_task

        return can_run_task(configuration, model_chemistry, **kwargs)

    @classmethod
    def analyze_task(cls, result, model_chemistry, configuration, **kwargs):
        """The energy (kJ/mol) and gradients (kJ/mol/Å) of a finished task from
        :meth:`get_task`. See :mod:`orca_step.batch`."""
        from .batch import analyze_task

        return analyze_task(result, model_chemistry, configuration, **kwargs)

    @classmethod
    def expected_fingerprints(cls, configuration, model_chemistry, **kwargs):
        """The settings fingerprints a calculation of this structure would
        record, without running it (one, or two when ``NoCOSX`` may be moot).
        See :func:`orca_step.batch.expected_fingerprints`."""
        from .batch import expected_fingerprints

        return expected_fingerprints(configuration, model_chemistry, **kwargs)

    @classmethod
    def thermochemistry_reference(cls, model_chemistry):
        """``(code, method, settings)`` under which SEAMM's thermochemistry
        database holds the atomic references for a model chemistry -- the same
        lookup the Energy sub-step's own DfE0 uses, for steps such as the MBE
        step that put ORCA energies on the DfE0 scale.

        A DLPNO double hybrid uses its canonical parent's atoms: DLPNO cannot
        run H at all ("no pairs to be correlated"), the DLPNO effect on an
        isolated atom is under 0.07 kJ/mol, and a molecule's DLPNO error is not
        a sum of atomic ones. The method is in its model-chemistry spelling
        (``/`` as ``_``), as the reference runs were tagged, and the basis
        without a ``bse:`` prefix.
        """
        method = mc_method_unalias(model_chemistry.get("method") or "")
        lookup = mc_method_alias(dlpno_parent(method) or method)
        basis = model_chemistry.get("basis") or ""
        if basis.lower().startswith("bse:"):
            basis = basis[4:]
        return "orca", lookup, basis

    @classmethod
    def get_executor_config(cls, executor, seamm_options):
        """How to launch ORCA (and its MDI engine) on this machine.

        Reads ``<root>/orca.ini`` for the current executor to find the ``orca``
        binary (falling back to the PATH), and adds ``mdi_script`` -- the
        absolute path to the bundled ``data/orca_mdi.py`` engine. That script
        imports only packages present in the SEAMM environment (pymdi, numpy,
        seamm_util) and runs the ``orca`` binary itself, so no separate conda
        environment is needed.
        """
        executor_type = executor.name
        ini_path = Path(seamm_options["root"]).expanduser() / "orca.ini"
        resources = importlib.resources.files("orca_step") / "data"

        full_config = configparser.ConfigParser()
        if ini_path.exists():
            full_config.read(ini_path)

        config = (
            dict(full_config.items(executor_type))
            if executor_type in full_config
            else {}
        )
        code = full_orca_path(config.get("code", ""))
        if code == "":
            raise RuntimeError(
                "Could not find the 'orca' executable for the MDI engine. Set "
                "'code' in the relevant section of orca.ini, or put orca on the "
                "PATH."
            )
        config["code"] = code
        config["version"] = orca_step.__version__
        config["mdi_script"] = str(resources / "orca_mdi.py")
        return config

    @classmethod
    def get_mdi_engine_command(
        cls,
        executor,
        seamm_options,
        *,
        method,
        basis=None,
        port,
        hostname="localhost",
        charge=0,
        multiplicity=1,
        n_atoms=None,
        ncores=1,
        engine_name="ORCA",
        extra_args=None,
        precision=None,
    ):
        """Build the argv that launches the ORCA MDI *engine* over TCP.

        The transport (TCP, ``port``, ``hostname``) is decided by the driver and
        passed in; everything ORCA-specific -- the bundled ``orca_mdi.py``, the
        orca binary, and the method/basis/charge/multiplicity flags -- is
        supplied here so the driver hardwires no ORCA knowledge. ``method``
        should be the real ORCA keyword (the ``mdi_method_arg`` from
        :meth:`get_model_chemistry_options`, not an aliased functional name). A
        DLPNO double hybrid is launched as its parent functional plus the
        engine's ``--dlpno`` flag. ``precision="tight"`` adds VeryTightSCF
        (unless the method words already set the SCF convergence), for finite
        differences of gradients or Hessians: each SCF starts from the previous
        geometry's orbitals, and a loosely converged one leaves noise that
        depends on that geometry (2026-11-05). It also adds NoCOSX, for exact
        exchange without COSX's grid noise (see :func:`tight_exchange_words`).
        """
        config = cls.get_executor_config(executor, seamm_options)
        # A 3c composite is its keyword alone (no basis, no fitting basis; see
        # composite_basis); otherwise def2-SVP by default
        from .orca_base import composite_basis, composite_method

        composite = composite_method(method) is not None
        basis = composite_basis(method, basis) if composite else basis or "def2-SVP"
        mdi_init = (
            f"-role ENGINE -name {engine_name} -method TCP "
            f"-port {port} -hostname {hostname}"
        )
        argv = [
            sys.executable,
            config["mdi_script"],
            "-mdi",
            mdi_init,
            "--orca",
            config["code"],
            "--method",
            _engine_method_words(method, precision),
            *(("--auxiliary-basis", "none") if composite else ("--basis", basis)),
            "--charge",
            str(charge),
            "--multiplicity",
            str(multiplicity),
            "--ncores",
            str(ncores),
            # Advertise <HESSIAN only when ORCA can compute an analytic Hessian
            # for this method, so a driver's capability check is truthful (it
            # finite-differences the forces otherwise). Double hybrids and
            # (DLPNO-)CCSD(T) have an analytic gradient but no analytic Hessian.
            "--hessian",
            "yes" if method_has_analytic_hessian(method) else "no",
        ]
        if dlpno_parent(method) is not None:
            argv.append("--dlpno")
        if extra_args:
            argv.extend(extra_args)
        return argv

    def description(self):
        """Return a description of what this step does."""
        return ORCAStep.my_description

    def create_node(self, flowchart=None, **kwargs):
        """Return a new ORCA node."""
        return orca_step.ORCA(flowchart=flowchart, **kwargs)

    def create_tk_node(self, canvas=None, **kwargs):
        """Return a new graphical ORCA node."""
        return orca_step.TkORCA(canvas=canvas, **kwargs)
