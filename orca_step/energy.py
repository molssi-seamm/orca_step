# -*- coding: utf-8 -*-

"""An ORCA single-point energy sub-step."""

import ast
from collections import Counter
import csv
import json
import logging
from pathlib import Path
import pprint  # noqa: F401
import re
import textwrap

import bibtexparser
from bibtexparser.bwriter import BibTexWriter
from tabulate import tabulate

from molsystem import elements
import orca_step
from . import text_checks
from .orca_base import (
    auxiliary_basis_words,
    composite_basis,
    composite_method,
    method_class,
)
import seamm
from seamm_util import ureg, Q_  # noqa: F401
from seamm_util.fingerprint import geometry_fingerprint
import seamm_util.printing as printing
from seamm_util.printing import FormattedText as __

logger = logging.getLogger(__name__)
job = printing.getPrinter()
printer = printing.getPrinter("ORCA")

#: The classes of method with an MP2 part, whose relaxed density ORCA can give
MP2_DENSITY_CLASSES = ("MP2", "global double-hybrid", "range-separated double-hybrid")
#: The record of the density in the wfx file, beside it, for Atomic Charges
WFX_DENSITY_FILE = "wfx_density.json"


def used_mp2_natural_orbitals(directory):
    """Whether orca_2aim made the wfx in ``directory`` from the natural orbitals of
    the MP2 density (orca.mp2nat) rather than the SCF orbitals.

    Its log says which: "(mp2nat file orca.mp2nat) ... done", or "(mp2nat file
    orca.mp2nat not available - using orca.gbw". The step removes orca.mp2nat
    afterwards with ORCA's other intermediate files, so the log is the evidence.
    """
    log = Path(directory) / "orca_2aim.out"
    try:
        text = log.read_text(errors="replace")
    except OSError:
        return (Path(directory) / "orca.mp2nat").exists()
    for line in text.splitlines():
        if "mp2nat file" in line:
            return "not available" not in line
    return False


# Basis sets whose highest angular momentum is at least this (h functions and
# above, e.g. cc-pV5Z) integrate poorly on ORCA's default grid (DEFGRID2), so
# when the grid is left on 'default' the step bumps it to DEFGRID3.
_HIGH_ANGULAR_MOMENTUM = 5

# 'if wavefunction not found' values (other than "Throw an error") -> the
# ORCA 'Guess' keyword to fall back to ("default" emits no Guess keyword at
# all, leaving ORCA's own default).
_FALLBACK_GUESS = {
    "Use default guess": "default",
    "Use Hueckel guess": "Hueckel",
    "Use HCore guess": "HCore",
    "Use PAtom guess": "PAtom",
    "Use PModel guess": "PModel",
    "Use SAD guess": "SAD",
    "Use SADNO guess": "SADNO",
}

# The 'initial guess' enum entries (energy_parameters.py) that are direct ORCA
# Simple-input keywords that choose how ORCA evaluates exact exchange. If the
# user picked one, the exact-exchange guard (Energy.exact_exchange_keywords)
# leaves it alone.
_EXCHANGE_SCHEME_KEYWORDS = {"RIJCOSX", "COSX", "NOCOSX", "RIJK", "RIJONX", "NORI"}

# 'Guess' keywords, i.e. neither 'default' nor one of the two
# wavefunction-restart choices (which take their own branch in extra_input,
# below). Anything else reaching that branch is not a value the current GUI
# can produce -- typically a stale value from before an enum was renamed --
# and must not be passed through to ORCA unchecked: ORCA rejects an unknown
# '%scf Guess' token with a bare "Invalid assignment in SCF block" error, with
# no indication of which SEAMM control caused it.
# How deep to follow enclosing steps and sub-flowcharts when looking for an earlier
# step's orbitals.
_MAX_DEPTH = 10


def _latest_gbw(node, depth=0):
    """The 'orca.gbw' a step left, or that the last of its sub-steps to run left,
    e.g. the last Energy or Optimization sub-step of an ORCA step; None if none.
    """
    try:
        gbw = Path(node.directory) / "orca.gbw"
    except Exception:
        gbw = None
    if gbw is not None and gbw.exists():
        return gbw
    subflowchart = getattr(node, "subflowchart", None)
    if subflowchart is None or depth >= _MAX_DEPTH:
        return None
    try:
        nodes = subflowchart.get_nodes()
    except Exception:
        return None
    for subnode in reversed(nodes):
        gbw = _latest_gbw(subnode, depth + 1)
        if gbw is not None:
            return gbw
    return None


# The name the starting orbitals are staged under for 'Guess MORead'. It must not be
# the run's own 'orca.gbw': ORCA's guess program writes that file before it reads
# the %moinp file, so it would find no orbitals.
GUESS_GBW = "seamm_guess.gbw"

_ORCA_GUESS_KEYWORDS = {"Hueckel", "HCore", "PAtom", "PModel", "SAD", "SADNO"}


class Energy(orca_step.ORCABase):
    """A single-point energy with ORCA.

    See Also
    --------
    TkEnergy, EnergyParameters, Optimization
    """

    def __init__(self, flowchart=None, title="Energy", extension=None, logger=logger):
        """Initialize the Energy sub-step."""
        logger.debug(f"Creating ORCA Energy {self}")

        super().__init__(
            flowchart=flowchart,
            title=title,
            extension=extension,
            module=__name__,
            logger=logger,
        )

        self._calculation = "energy"
        self._metadata = orca_step.metadata
        self.parameters = orca_step.EnergyParameters()

    def description_text(self, P=None):
        """Describe what this sub-step will do."""
        if not P:
            P = self.parameters.values_to_dict()
        text = f"Single-point energy with ORCA at {self._level_of_theory_text(P)}."
        return self.header + "\n" + __(text, indent=4 * " ").__str__()

    def _level_of_theory_text(self, P):
        """A human-readable level of theory for the run description.

        When the global model chemistry is used, this is the resolved level spec
        (e.g. ``ORCA:DFT@B3LYP/def2-SVP``) once a Model Chemistry step has
        defined it -- so the actual level appears in the output when the step
        runs. Before that (in the flowchart editor, where nothing is resolved
        yet) it falls back to a generic phrase. For an explicit calculation it
        is the chosen ``method/basis`` (or the CBS extrapolation family).
        """
        use_mc = P["use model chemistry"]
        if not isinstance(use_mc, bool):
            use_mc = use_mc == "yes"

        if use_mc:
            # At run time the model chemistry is resolved, so show the actual
            # level spec plus the resolved basis (the spec may omit the basis,
            # in which case this node's basis fills in). In the flowchart editor
            # (or tests) the flowchart variables are not set up, so fall back to
            # a generic phrase.
            try:
                if self.variable_exists("_model_chemistry"):
                    mc = self.get_variable("_model_chemistry")
                    level = (mc.get("level") or "").strip()
                    if level:
                        try:
                            _, basis = self._method_basis_from_model_chemistry(P)
                        except Exception:
                            basis = ""
                        # Append the resolved basis unless the spec already
                        # names it (avoid "…/def2-SVP/def2-SVP").
                        if basis and f"/{basis}" not in level:
                            level = f"{level}/{basis}"
                        return level
            except Exception:
                pass
            return "the model chemistry (from a preceding Model Chemistry step)"

        method, basis = self._resolve_method_basis(P)
        if self._extrapolating(P):
            basis = self._extrapolation_keyword(P)
        return f"{method}/{basis}" if basis else method

    @staticmethod
    def _basis_name(value):
        """The basis name from the 'basis' parameter (from the shared
        BasisSetField, a ``{"name", "elements"}`` dict).

        Depending on the call path the value arrives either as the dict
        (``current_values_to_dict``, at run time) or as its *string repr*
        (``values_to_dict``, used for the pre-run description) -- parse the
        latter so both give the name, not a dict dump. A plain string (older
        flowcharts, or a bare name) passes through.
        """
        if isinstance(value, str) and value.lstrip().startswith("{"):
            try:
                value = ast.literal_eval(value)
            except (ValueError, SyntaxError):
                pass
        if isinstance(value, dict):
            return value.get("name", "") or ""
        return value or ""

    @staticmethod
    def _expand_variables(text):
        """Evaluate a leading ``$variable`` / ``=expression`` against the
        flowchart variables, mirroring ``seamm.Parameter.get``.

        The basis is a 'special' (dict-valued) parameter, so SEAMM does not
        expand a ``$basis`` typed into it the way it does for ordinary string
        parameters -- the literal ``$basis`` would otherwise reach ORCA. Plain
        names pass through unchanged; an unknown/failed expression is returned
        as-is so the caller raises a clear downstream error.
        """
        if isinstance(text, str) and len(text) > 0 and text[0] in ("$", "="):
            if text == "==":
                return text
            try:
                return str(eval(text[1:], dict(seamm.flowchart_variables._data)))
            except Exception:
                return text
        return text

    def _resolve_method_basis(self, P):
        """Resolve (method, basis name) from the model chemistry (if used) or the
        explicit method/basis parameters."""
        use_mc = P["use model chemistry"]
        if not isinstance(use_mc, bool):
            use_mc = use_mc == "yes"
        if use_mc:
            return self._method_basis_from_model_chemistry(P)
        method = P["method"]
        # For DFT the '!' keyword is the chosen functional, not the word "DFT".
        if method == "DFT":
            method = P["functional"]
        # A 3c composite has its own basis; the basis field does not apply.
        if composite_method(method) is not None:
            return method, ""
        # Expand a $variable typed into the basis field (see _expand_variables).
        return method, self._expand_variables(self._basis_name(P["basis"]))

    def _using_bse(self, P):
        """Whether the orbital basis comes from the Basis Set Exchange -- either
        the 'basis source' toggle is set to it, or the basis name uses the
        'bse:NAME' shorthand (which forces the BSE regardless of the toggle).
        Basis-set extrapolation uses a whole family, not one named basis, so it
        is never a BSE case."""
        if self._extrapolating(P):
            return False
        _, basis = self._resolve_method_basis(P)
        if P.get("basis source") == "Basis Set Exchange":
            return True
        return basis.strip().lower().startswith("bse:")

    @staticmethod
    def _strip_bse(basis):
        """The basis name without any 'bse:' shorthand prefix."""
        if basis.strip().lower().startswith("bse:"):
            return basis.split(":", 1)[1].strip()
        return basis

    def keyword_line(self, P):
        """Build the ORCA '!' keyword line.

        Method and basis come from the model chemistry (if used) or the explicit
        parameters. When the basis source is the Basis Set Exchange the basis is
        embedded as a file instead, so its name is omitted from the '!' line. The
        auxiliary basis and extra keywords always come from this node.
        """
        method, basis = self._resolve_method_basis(P)
        # A 3c composite is its keyword alone: its definition fixes the basis,
        # gCP, dispersion and fitting basis (see composite_basis). A basis named
        # by the model chemistry must be its own; the node's basis does not apply.
        composite = composite_method(method)
        if composite is not None and self._use_model_chemistry(P):
            composite_basis(composite, basis)

        # A DLPNO double hybrid is the parent functional on the '!' line plus a
        # '%mp2' block (see method_blocks).
        keywords = [orca_step.orca_method_keyword(method)]
        # Basis-set extrapolation (CBS) replaces a fixed basis with ORCA's
        # Extrapolate(...) keyword, which runs both basis sets in one job. When
        # it is off, the basis name goes on the '!' line -- unless it comes from
        # the Basis Set Exchange, where it is embedded as a file by extra_input
        # and left off the line.
        if composite is not None:
            aux = ""
        else:
            if self._extrapolating(P):
                keywords.append(self._extrapolation_keyword(P))
            elif not self._using_bse(P):
                keywords.append(basis)
            aux = auxiliary_basis_words(
                P["auxiliary basis"],
                orca_step.orca_method_keyword(method),
                basis.get("name") if isinstance(basis, dict) else basis,
            )
        if aux:
            keywords.append(aux)
        # Numerical-integration grid preset (DEFGRID1/2/3); 'default' leaves
        # ORCA's own default (DEFGRID2) by emitting nothing -- except that a
        # high-angular-momentum basis is auto-bumped to DEFGRID3 (see _auto_grid).
        grid = P.get("grid", "default")
        if grid == "default":
            grid = self._auto_grid(P)
        if grid and grid != "default":
            keywords.append(grid)
        # SCF convergence-tolerance preset (TIGHTSCF, etc.); 'default' leaves
        # ORCA's own default (NORMALSCF, or TIGHTSCF for optimizations).
        scf = P.get("scf convergence", "default")
        if scf and scf != "default":
            keywords.append(scf)
        # Compute the Cartesian gradient when the gradients result is requested
        # (e.g. by a driver step such as Reaction Path or Thermochemistry). Use
        # the analytic gradient (EnGrad) when ORCA has one for this method, else
        # fall back to the numerical gradient (EnGrad NumGrad).
        if self._wants_gradients(P):
            if self._extrapolating(P):
                raise RuntimeError(
                    "ORCA cannot compute a gradient for a basis-set-extrapolated "
                    "(CBS) energy. Turn off 'Basis-set extrapolation' to request "
                    "gradients (forces)."
                )
            keywords.append(self._gradient_keyword(P))
        # Retain the density so orca_2aim can write a .wfx for a following
        # Atomic Charges step.
        if P.get("save wavefunction", "no") == "yes":
            keywords.append("keepdensity")
        extra = P["extra keywords"].strip()
        if extra:
            keywords.append(extra)
        # Explicitly-correlated (F12) methods need a complementary auxiliary
        # basis set (CABS); add the one matching the F12 orbital basis.
        cabs = self._cabs_keyword(P)
        if cabs:
            keywords.append(cabs)
        return " ".join(k for k in keywords if k)

    def _cabs_keyword(self, P):
        """The CABS basis keyword to add for an F12 method, or '' if none.

        Explicitly-correlated F12 methods require a complementary auxiliary basis
        set. ORCA's F12-optimized orbital bases (``cc-pVnZ-F12``) each have a
        matching ``<basis>-CABS``; derive it from the chosen basis so it tracks
        DZ/TZ/QZ automatically. Returns '' when the method is not F12, when the
        user already supplied a CABS in the extra keywords, or when the basis is
        not an F12 basis (there is no matching CABS -- ORCA will then refuse, and
        the run-time check below warns about it).
        """
        method, basis = self._resolve_method_basis(P)
        if "F12" not in method.upper():
            return ""
        extra = (P.get("extra keywords", "") or "").upper()
        if "CABS" in extra:
            return ""
        basis = self._basis_name(basis)
        if basis.upper().endswith("-F12"):
            return f"{basis}-CABS"
        return ""

    def _is_f12(self, P):
        """Whether the resolved method is an explicitly-correlated F12 method."""
        method, _ = self._resolve_method_basis(P)
        return "F12" in method.upper()

    def _auto_grid(self, P):
        """Grid to use when the control is on 'default': ``DEFGRID3`` for a
        high-angular-momentum basis (h functions or above, e.g. cc-pV5Z), which
        ORCA's default DEFGRID2 integrates less accurately; otherwise 'default'
        (emit nothing). The angular momentum is read from the Basis Set Exchange,
        which also covers ORCA-internal names; any failure leaves 'default'."""
        try:
            _, basis = self._resolve_method_basis(P)
            basis = self._strip_bse(basis)
            if not basis:
                return "default"
            _, configuration = self.get_system_configuration(None)
            znums = sorted(set(configuration.atoms.atomic_numbers))
            lmax = self._max_am_from_bse(basis, znums)
        except Exception as e:
            logger.debug(f"Could not determine the basis angular momentum: {e}")
            return "default"
        if lmax is not None and lmax >= _HIGH_ANGULAR_MOMENTUM:
            return "DEFGRID3"
        return "default"

    @staticmethod
    def _max_am_from_bse(basis, atomic_numbers):
        """The highest angular momentum (s=0, p=1, ...) in `basis` for the given
        atomic numbers, from the Basis Set Exchange, or None if unavailable."""
        import basis_set_exchange as bse

        bdict = bse.get_basis(basis, elements=list(atomic_numbers), header=False)
        lmax = None
        for element in bdict.get("elements", {}).values():
            for shell in element.get("electron_shells", []):
                for am in shell.get("angular_momentum", []):
                    lmax = am if lmax is None else max(lmax, am)
        return lmax

    def _check_f12(self, P):
        """Fail early (clear message) if an F12 method is chosen without a usable
        CABS: ORCA requires an F12 orbital basis so the matching CABS can be added
        (or an explicit CABS in the extra keywords), and aborts otherwise."""
        if not self._is_f12(P):
            return
        if "CABS" in (P.get("extra keywords", "") or "").upper():
            return  # the user supplied a CABS explicitly
        method, basis = self._resolve_method_basis(P)
        if not self._basis_name(basis).upper().endswith("-F12"):
            raise RuntimeError(
                f"{method} is an explicitly-correlated F12 method and needs an "
                "F12 orbital basis (cc-pVDZ-F12 / cc-pVTZ-F12 / cc-pVQZ-F12) so "
                "the matching '<basis>-CABS' can be added automatically. You "
                f"chose '{self._basis_name(basis)}'. Pick an F12 basis, or add a "
                "CABS basis to the extra keywords."
            )

    @staticmethod
    def _wants_gradients(P):
        """Whether the energy gradient was requested in the results."""
        results = P.get("results") or {}
        return "gradients" in results

    @staticmethod
    def _use_model_chemistry(P):
        use_mc = P["use model chemistry"]
        if not isinstance(use_mc, bool):
            use_mc = use_mc == "yes"
        return use_mc

    def _extrapolating(self, P):
        """Whether basis-set (CBS) extrapolation is requested. Only in the
        explicit path -- with the model chemistry the basis comes from there --
        and not for a composite method, which has its own basis."""
        if self._use_model_chemistry(P):
            return False
        if P.get("method") in orca_step.metadata["composite methods"]:
            return False
        return P.get("basis set extrapolation", "none") not in (None, "", "none")

    def _extrapolation_keyword(self, P):
        """ORCA's ``Extrapolate(n/m,family)`` keyword for the requested CBS
        extrapolation, or '' when none is requested."""
        if not self._extrapolating(P):
            return ""
        steps = P.get("basis set extrapolation", "none")
        family = P.get("extrapolation family", "cc") or "cc"
        return f"Extrapolate({steps},{family})"

    def _gradient_availability(self, P):
        """Whether ORCA has an ANALYTIC nuclear gradient for the resolved
        method/functional ('analytic') or only a numerical one ('numeric').

        For DFT this is a property of the functional (e.g. wB97M(2)/wB97X-2 are
        non-self-consistent -> 'numeric'); for the other methods it comes from
        metadata['methods'] (the (T) in (DLPNO-)CCSD(T) has no analytic
        gradient). Unknown methods default to 'analytic'.
        """
        md = orca_step.metadata
        if self._is_dft(P):
            functional, _ = self._resolve_method_basis(P)
            functional, _ = orca_step.split_dispersion(functional)
            rec = md["functionals"].get(functional)
            if rec is None:
                rec = next(
                    (
                        r
                        for k, r in md["functionals"].items()
                        if k.upper() == functional.upper()
                    ),
                    None,
                )
            return (rec or {}).get("gradients", "analytic")
        method, _ = self._resolve_method_basis(P)
        return md["methods"].get(method, {}).get("gradients", "analytic")

    def _gradient_keyword(self, P):
        """The ORCA keywords requesting the gradient: 'EnGrad' when an analytic
        gradient exists, otherwise 'EnGrad NumGrad' (numerical, much more
        expensive). 'NumGrad' only selects HOW a gradient is computed; on its
        own ORCA 6.1.1 runs a plain single point and writes no gradient."""
        if self._gradient_availability(P) == "analytic":
            return "EnGrad"
        return "EnGrad NumGrad"

    def method_blocks(self, P):
        """The '%' blocks the resolved method itself needs ('' if none) -- e.g.
        ``%mp2 DLPNO true end`` for a DLPNO double hybrid, whose '!' keyword is
        the parent functional (see ``orca_step.orca_method_keyword``)."""
        method, _ = self._resolve_method_basis(P)
        block = orca_step.orca_method_blocks(method)
        if self._relaxed_mp2_density(P):
            # The natural orbitals of the relaxed MP2 density (orca.mp2nat),
            # which orca_2aim then uses for the wfx instead of the SCF orbitals
            options = "Density relaxed NatOrbs true"
            if block.endswith(" end"):  # '%mp2 DLPNO true end'
                block = f"{block[: -len(' end')]} {options} end"
            else:
                block = f"%mp2 {options} end"
        return block

    @classmethod
    def wfx_mode(cls, P):
        """How to make the wfx file: False for none, True from the SCF orbitals,
        "all" from all the natural orbitals of the relaxed MP2 density."""
        if P.get("save wavefunction", "no") != "yes":
            return False
        return "all" if cls._relaxed_mp2_density(P) else True

    @staticmethod
    def _relaxed_mp2_density(P):
        """Whether the wfx is to hold the relaxed MP2 density."""
        return (
            P.get("save wavefunction", "no") == "yes"
            and P.get("wfx density", "SCF") == "MP2 relaxed"
        )

    def _record_wfx_density(self, P, method, directory=None):
        """Check that the wfx holds the density asked for, say which it is, and
        record it beside the wfx (``wfx_density.json``) for Atomic Charges.

        orca_2aim uses ``orca.mp2nat`` when it exists and the SCF orbitals
        otherwise, so a missing ``orca.mp2nat`` would silently give the SCF
        density.
        """
        directory = Path(self.directory if directory is None else directory)
        relaxed = self._relaxed_mp2_density(P)
        if relaxed and not used_mp2_natural_orbitals(directory):
            raise RuntimeError(
                "orca_2aim did not find the natural orbitals of the relaxed MP2 "
                f"density (orca.mp2nat) in {directory}, so the wfx file holds the "
                "SCF density instead. See orca.out and orca_2aim.out there."
            )
        density = "MP2 relaxed" if relaxed else "SCF"
        record = {
            "density": density,
            "orbitals": "MP2 natural orbitals" if relaxed else "SCF orbitals",
            "method": method,
            "model": self.model,
        }
        (directory / WFX_DENSITY_FILE).write_text(json.dumps(record, indent=4))
        text = (
            "The wavefunction file (orca.wfx) holds the relaxed MP2 density, from "
            "its natural orbitals."
            if relaxed
            else "The wavefunction file (orca.wfx) holds the SCF density."
        )
        printer.important(__(text, indent=self.indent + 4 * " "))

    def _check_wfx_density(self, P, method, multiplicity):
        """Stop early when the relaxed MP2 density is asked for but is not
        available: for a method without an MP2 part, or for an open-shell DLPNO
        double hybrid (ORCA 6.1.1: "Density calculations presently only
        implemented for RHF")."""
        if not self._relaxed_mp2_density(P):
            return
        if method_class(method) not in MP2_DENSITY_CLASSES:
            raise RuntimeError(
                f"The relaxed MP2 density for the wfx file needs an MP2 or "
                f"double-hybrid method, not {method}. Use the SCF density."
            )
        if "F12" in (method or "").upper():
            raise RuntimeError(
                f"ORCA has no relaxed MP2 density for the explicitly-correlated "
                f"{method}. Use the SCF density, or MP2 or RI-MP2."
            )
        if multiplicity != 1 and orca_step.dlpno_parent(method) is not None:
            raise RuntimeError(
                f"{method} is open shell here (multiplicity {multiplicity}), and "
                "ORCA computes DLPNO-MP2 densities only for closed-shell (RHF) "
                "systems. Use the canonical (RI-MP2) double hybrid "
                f"{orca_step.dlpno_parent(method)}, or the SCF density."
            )

    @staticmethod
    def exact_exchange_keywords(keyword_line, symbols, elements=None):
        """'NoCOSX' when ORCA's default RIJCOSX is not reliable for a job, else ''.

        That is a one-center job (a lone atom or bare atomic ion), or one with
        any atom, ghosts included, of Na, Mg, Zn, B or P (orca_step#44). ORCA
        6.1.1's RIJCOSX mis-builds the d-type virtual orbitals of some lone
        atoms from scratch (the MP2 part of a double hybrid off by 4.7-13.9
        kJ/mol for Na+, Mg2+ and Zn2+, with no warning), and gives spurious
        forces for Na in molecules (Na-Cl net force 10.8 meV/Å, against 0.06
        with exact exchange) and for BF4- and PF6- (9-11 meV/Å). Exact
        exchange is affordable at these sizes. An exchange scheme the user
        already chose (e.g. 'RIJCOSX' in the extra keywords) is respected,
        which is how to override the guard. The rule is the MDI engine's and
        the batch path's (``exact_exchange_method`` in ``data/orca_mdi.py``).
        """
        from .batch import engine_helpers

        method = engine_helpers().exact_exchange_method(
            keyword_line, list(symbols), elements
        )
        return "NoCOSX" if method != keyword_line else ""

    def _check_dlpno_open_shell(self, method, keyword_line, multiplicity):
        """Stop early when an open-shell DLPNO double hybrid needs a gradient.

        ORCA 6.1.1 implements DLPNO-MP2 densities, and hence gradients, only
        for RHF; an open-shell gradient (EnGrad, Opt, NumFreq, ...) dies in the
        MP2 module after the SCF. The GUI cannot know the multiplicity, so
        this is a run-time check. A numerical gradient (NumGrad) needs only
        energies, so it is fine.
        """
        parent = orca_step.dlpno_parent(method)
        if multiplicity == 1 or parent is None:
            return
        needs_gradient = {"ENGRAD", "FREQ", "NUMFREQ", "ANFREQ"}
        words = {w.upper() for w in keyword_line.split()}
        if "NUMGRAD" in words:
            return
        if words & needs_gradient or any(w.endswith("OPT") for w in words):
            raise RuntimeError(
                f"{method} is open shell here (multiplicity {multiplicity}), "
                "and ORCA can only compute DLPNO-MP2 gradients for closed-shell "
                "(RHF) systems. Use the canonical (RI-MP2) double hybrid "
                f"{parent} instead, or compute "
                "only the energy."
            )

    def sthresh_retry(self, P):
        """The SThresh to rerun a failed SCF with, or None (see 'scf retry')."""
        if P.get("scf retry", "yes") != "yes":
            return None
        return orca_step.sthresh_retry_value(
            P.get("retry sthresh", orca_step.DEFAULT_RETRY_STHRESH),
            (
                None
                if "sthresh" in getattr(self.parameters, "unused", ())
                else P.get("sthresh")
            ),
        )

    def check_text_fields(self):
        """Check the free text written to orca.inp ('extra keywords', 'extra
        blocks') as typed, before SEAMM expands its '${...}': a bare '$name' or a
        variable with units would reach ORCA unnoticed. See ``text_checks``."""
        variables = seamm.flowchart_variables._data
        for field in ("extra keywords", "extra blocks"):
            try:
                text = self.parameters[field].value
            except (KeyError, TypeError, AttributeError):
                continue  # e.g. BSSE has no extra blocks
            text_checks.check_text(
                text, variables, field=f"'{field}'", where=self.header
            )

    def extra_input(self, P):
        """Return ``(extra_blocks, extra_files)`` for the ORCA input: the BSE
        basis block (if used), the SCF guess/convergence block, an optional
        orbital-checkpoint restart, directives for the optional properties
        (Hirshfeld charges, polarizability), and any user-supplied literal
        blocks."""
        blocks = []
        files = {}

        method_blocks = self.method_blocks(P)
        if method_blocks:
            blocks.append(method_blocks)

        if self._using_bse(P):
            _, basis = self._resolve_method_basis(P)
            basis = self._strip_bse(basis)
            _, configuration = self.get_system_configuration(None)
            znums = sorted(set(configuration.atoms.atomic_numbers))
            files["basis.bas"] = self._bse_basis_file(basis, znums)
            blocks.append('%basis GTOName "basis.bas" end')

        # SCF starting guess and convergence threshold ('%scf' block).
        # 'initial guess' is either a plain ORCA guess keyword, or one of two
        # ways to seed from an earlier wavefunction (a graph walk to the
        # previous ORCA step, or a named checkpoint file); 'if wavefunction
        # not found' controls what happens if that wavefunction isn't there.
        scf_lines = []
        guess = P.get("initial guess", "default") or "default"
        if guess in ("Previous wavefunction", "Specified orbitals"):
            if guess == "Previous wavefunction":
                source = self._find_previous_wavefunction()
            else:
                _, configuration = self.get_system_configuration(None)
                candidate = self._resolve_checkpoint_path(
                    P.get("specified orbitals", "default"),
                    configuration,
                    read_only=True,
                )
                source = candidate if candidate.exists() else None

            if source is not None:
                files[GUESS_GBW] = source.read_bytes()
                blocks.append(f'%moinp "{GUESS_GBW}"')
                scf_lines.append("  Guess MORead")
            else:
                fallback = P.get("if wavefunction not found", "Throw an error")
                if fallback == "Throw an error":
                    if guess == "Previous wavefunction":
                        raise RuntimeError(
                            "'Initial guess' is 'Previous wavefunction', but "
                            "no earlier ORCA step in this flowchart left an "
                            "'orca.gbw' to read. Add an ORCA Energy/"
                            "Optimization step before this one, or change 'If "
                            "wavefunction not found' to a fallback guess."
                        )
                    raise RuntimeError(
                        "'Initial guess' is 'Specified orbitals', but the "
                        "file named by 'Specified orbitals' does not exist. "
                        "Check the name (it should match an earlier step's "
                        "'Save orbital checkpoint' / 'Checkpoint name'), or "
                        "change 'If wavefunction not found' to a fallback "
                        "guess."
                    )
                resolved = _FALLBACK_GUESS[fallback]
                if resolved != "default":
                    scf_lines.append(f"  Guess {resolved}")
        elif guess != "default":
            if guess not in _ORCA_GUESS_KEYWORDS:
                raise RuntimeError(
                    f"'Initial guess' is '{guess}', which is not a value ORCA "
                    "understands as a starting guess. Valid choices are "
                    "'default', "
                    + ", ".join(sorted(_ORCA_GUESS_KEYWORDS))
                    + ", 'Previous wavefunction', or 'Specified orbitals'. "
                    "(If this flowchart predates a rename of one of these "
                    "choices, re-select 'Initial guess' in the ORCA Energy "
                    "step.)"
                )
            scf_lines.append(f"  Guess {guess}")

        # SCF convergence threshold (ORCA's '%scf SThresh'). 'default' emits
        # nothing, so the SCF-convergence preset on the '!' line (or ORCA's own
        # default) governs SThresh. Any explicit value is written out and
        # overrides whatever the preset would otherwise set.
        sthresh = P.get("sthresh", "default")
        if isinstance(sthresh, str):
            sthresh = sthresh.strip()
        if sthresh and sthresh != "default":
            try:
                scf_lines.append(f"  SThresh {float(sthresh):.3e}")
            except (TypeError, ValueError):
                raise RuntimeError(
                    f"ORCA SThresh must be 'default' or a number, not '{sthresh}'."
                )

        if scf_lines:
            blocks.append("\n".join(["%scf", *scf_lines, "end"]))

        if P["Hirshfeld charges"] != "no":
            blocks.append("%output Print[ P_Hirshfeld ] 1 end")
        if P["polarizability"] == "yes":
            blocks.append("%elprop Polar 1 end")

        # Any additional literal ORCA input the user typed in -- e.g. a
        # one-off SCF-stabilization block ('Shift', 'DIISBfac', ...) with no
        # dedicated control above. Comes last so it can add to or follow the
        # generated blocks.
        extra = P.get("extra blocks", "")
        if isinstance(extra, str) and extra.strip():
            blocks.append(extra.strip())

        return "\n".join(blocks), files

    @staticmethod
    def _auto_checkpoint_name(configuration):
        """The default 'checkpoint name': a label derived from the system's
        composition, charge, and multiplicity, e.g. ``Co_q0_m4``.

        This is deliberately NOT tied to any node's position in the flowchart
        (unlike walking the execution graph for "the previous step's output",
        which cannot reach across loop iterations -- SEAMM's Loop step gives
        each iteration its own directory, see ``loop_step.loop``). An outer
        loop over atoms therefore gets one checkpoint per atom/electronic
        state for free, shared across an inner loop (e.g. over basis sets or
        methods) for that atom, and the checkpoint changes -- so does not leak
        across atoms -- as soon as the outer loop advances.
        """
        counts = Counter(configuration.atoms.symbols)
        formula = "".join(
            f"{el}{n if n > 1 else ''}" for el, n in sorted(counts.items())
        )
        return f"{formula}_q{configuration.charge}_m{configuration.spin_multiplicity}"

    def _find_previous_wavefunction(self):
        """The path to the 'orca.gbw' left by the nearest earlier step in this
        flowchart, for 'initial guess' = 'Previous wavefunction', or None if
        no earlier step left one.

        Walks the execution graph backward (nearest first, via
        ``previous_nodes``), first within this step's own sub-flowchart, then
        out through the enclosing steps (e.g. from an Energy sub-step to its
        ORCA step, and on to the steps before that). A preceding step with a
        sub-flowchart, such as an earlier ORCA step, is searched from its last
        sub-step back. Any node type is considered -- a non-ORCA predecessor
        simply has no 'orca.gbw' in its directory and is skipped.

        This only reaches *preceding* nodes in the flowchart -- it cannot seed
        across iterations of the same node inside a Loop (which gets a fresh
        directory each iteration; see ``loop_step.loop``). For that, use
        'Specified orbitals' with 'Save orbital checkpoint' instead. Returns
        None (rather than raising) when this node has no flowchart to walk,
        e.g. a node built standalone for testing.
        """
        node = self
        for _ in range(_MAX_DEPTH):
            if node is None:
                break
            try:
                previous_nodes = node.previous_nodes()
            except Exception:
                previous_nodes = []
            for previous in previous_nodes:
                gbw = _latest_gbw(previous)
                if gbw is not None:
                    return gbw
            node = getattr(node, "parent", None)
        return None

    def _resolve_checkpoint_path(self, name, configuration, read_only=False):
        """The orbital-checkpoint file identified by `name` -- shared by
        'checkpoint name' (save) and 'specified orbitals' (read).

        'default' derives a label automatically from the system's
        composition, charge, and multiplicity (e.g. 'Co_q0_m4') -- the usual
        choice, since it naturally gives one checkpoint per atom/electronic
        state, shared across an inner loop (e.g. over basis sets) for that
        atom, and reset automatically when an outer loop moves to a new
        atom. Any other bare name (or relative path) is stored under a
        'checkpoints' directory inside this job; an absolute path (or
        '~/...') is used as-is, e.g. to keep a checkpoint outside this job
        and reuse it across separate flowchart runs.

        A 'job:' reference (see ``seamm.Node.file_path``) names a checkpoint
        in *another* job instead: ``job://<n>/<name>`` -- or
        ``job://<n>/default`` to pick up that job's own auto-derived name
        for this same system, when you do not know what it resolved to.
        Only honored when `read_only` is True, since a job must never write
        into another job's directory (see 'checkpoint name' vs 'specified
        orbitals').
        """
        name = (name or "").strip()

        job_root = self.job_path
        own_job = True
        parsed = self._parse_job_reference(name)
        if parsed is not None:
            job_no, tail = parsed
            if job_no is not None:
                if not read_only:
                    raise ValueError(
                        f"'{name}' refers to another job (job {job_no}); "
                        "only 'Specified orbitals' can reference another "
                        "job -- a job cannot write into another job."
                    )
                job_root = self._other_job_path(job_no)
                own_job = False
            name = tail.strip()

        if not name or name == "default":
            name = self._auto_checkpoint_name(configuration)

        path = Path(name).expanduser()
        if not path.is_absolute():
            safe = "/".join(
                re.sub(r"[^A-Za-z0-9_.-]", "_", part) for part in path.parts
            )
            path = job_root / "checkpoints" / safe
        if path.suffix.lower() != ".gbw":
            path = path.with_name(path.name + ".gbw")
        if read_only and own_job and not path.exists():
            # An iteration of a parallel loop keeps its checkpoints apart, and
            # reads the job's own from before the loop.
            try:
                relative = path.relative_to(job_root)
            except ValueError:
                relative = None
            if relative is not None:
                other = Path(self.flowchart.root_directory) / relative
                if other.exists():
                    return other
        return path

    def _save_orbital_checkpoint(self, P):
        """Copy this run's converged orbitals ('orca.gbw') to the file named
        by 'checkpoint name' (see '_resolve_checkpoint_path'), for a later
        step -- including a later iteration of an enclosing loop -- to read
        back via 'initial guess' = 'Specified orbitals' /
        'specified orbitals'."""
        gbw = Path(self.directory) / "orca.gbw"
        if not gbw.exists():
            return
        _, configuration = self.get_system_configuration(None)
        checkpoint_path = self._resolve_checkpoint_path(
            P.get("checkpoint name", "default"), configuration
        )
        checkpoint_path.parent.mkdir(parents=True, exist_ok=True)
        checkpoint_path.write_bytes(gbw.read_bytes())

    @staticmethod
    def _bse_basis_file(basis_name, atomic_numbers):
        """ORCA-format basis-file contents for `basis_name` and `atomic_numbers`,
        fetched from the Basis Set Exchange (header omitted so ORCA does not read
        the comment lines as keywords)."""
        import basis_set_exchange as bse

        try:
            return bse.get_basis(
                basis_name,
                elements=list(atomic_numbers),
                fmt="orca",
                header=False,
            )
        except Exception as e:
            raise RuntimeError(
                f"Could not get basis set '{basis_name}' from the Basis Set "
                f"Exchange for elements {list(atomic_numbers)}: {e}. Use a basis "
                "available in the BSE, or set the basis source to 'ORCA internal'."
            )

    def _method_basis_from_model_chemistry(self, P):
        """Resolve (method, basis) from the global model chemistry, erroring
        clearly if ORCA cannot provide it.
        """
        if not self.variable_exists("_model_chemistry"):
            raise RuntimeError(
                "'Use the global model chemistry' is selected, but no Model "
                "Chemistry step has defined one (the '_model_chemistry' variable "
                "is not set). Add a Model Chemistry step before this ORCA step, "
                "or turn off 'use model chemistry' and set the method and basis "
                "explicitly."
            )
        mc = self.get_variable("_model_chemistry")
        level = mc.get("level", "") or mc.get("method", "")
        owner = (mc.get("owner") or "").strip()
        mtype = (mc.get("type") or "").strip()
        method = (mc.get("method") or "").strip()
        basis = mc.get("basis") or ""

        # ORCA can evaluate an ORCA-owned or program-agnostic level of theory,
        # but not another program's (e.g. MOPAC/xTB/LAMMPS) or a non-QC type.
        if owner not in ("", "ORCA"):
            raise RuntimeError(
                f"The model chemistry '{level}' is owned by '{owner}', which "
                "ORCA cannot provide. Choose an ORCA (or program-agnostic) model "
                "chemistry, or set the method explicitly in the ORCA step."
            )
        if mtype.upper() in ("SQM", "FF", "REAXFF", "IP", "MLFF"):
            raise RuntimeError(
                f"The model chemistry '{level}' is of type '{mtype}', which ORCA "
                "does not provide. ORCA handles DFT and wavefunction methods (QC: "
                "HF, MP2 and coupled cluster)."
            )
        if method == "":
            raise RuntimeError(
                f"The model chemistry '{level}' does not name a method ORCA can " "use."
            )
        # A DFT functional whose ORCA keyword contains '/' is advertised to the
        # Model Chemistry step with '/' aliased to '_'; translate it back to the
        # real keyword (a no-op for methods that are not aliased functionals).
        method = orca_step.mc_method_unalias(method)
        # If the model chemistry omits a basis, fall back to this node's basis --
        # except for a 3c composite, which has its own (see composite_basis).
        if basis == "" and composite_method(method) is None:
            basis = self._basis_name(P["basis"])
        return method, basis

    def _model_string(self, P):
        """The ``type@method[/basis]`` level of theory, for tagging stored
        properties -- the part of the model-chemistry grammar (see
        ``model_chemistry_step``/``model_chemistry_naming.rst``) appropriate
        here. The full grammar also carries a driver/task/[owner], which say
        *how* the result was produced; ``type@method/basis`` is the model
        chemistry itself in the Pople sense, comparable across codes.
        """
        method, basis = self._resolve_method_basis(P)
        if self._extrapolating(P):
            basis = self._extrapolation_keyword(P)

        use_mc = P["use model chemistry"]
        if not isinstance(use_mc, bool):
            use_mc = use_mc == "yes"
        mtype = ""
        if use_mc and self.variable_exists("_model_chemistry"):
            mtype = (self.get_variable("_model_chemistry").get("type") or "").strip()
        if not mtype:
            raw_method = P["method"]
            if composite_method(method) is not None:
                mtype = "CMP"
            elif raw_method in orca_step.metadata["functionals"]:
                mtype = "DFT"
            else:
                mtype = (
                    orca_step.metadata["methods"].get(raw_method, {}).get("type", "QC")
                )

        # A dispersion correction given in the extra keywords ("PBE0" with "D4")
        # is part of the model chemistry: label it as "PBE0-D4", as the Model
        # Chemistry would, unless the functional already has its own
        if mtype == "DFT" and not orca_step.has_dispersion(method):
            method += orca_step.dispersion_suffix(P.get("extra keywords", ""))

        # The grammar reserves '/' inside a token; alias any that appear in the
        # method or basis the same way the model-chemistry advertising does
        # (see `mc_method_alias`), so the string is unambiguous on its own
        # rather than relying on Node.model's generic '/' collapsing.
        method = orca_step.mc_method_alias(method)
        basis = orca_step.mc_method_alias(basis)
        return f"{mtype}@{method}/{basis}" if basis else f"{mtype}@{method}"

    def run(self, keywords=None):
        """Run the single-point energy.

        Note: this is a sub-step, driven by the main ORCA node, which has already
        set up printing and cited the plug-in. So (like the Gaussian step) it does
        NOT call ``super().run()`` -- doing so would cite the plug-in a second
        time. The working directory is created by ``run_orca``.
        """
        self.check_text_fields()
        P = self.parameters.current_values_to_dict(
            context=seamm.flowchart_variables._data
        )
        self.model = self._model_string(P)

        printer.important(__(self.description_text(P), indent=self.indent))

        self._check_f12(P)

        keyword_line = self.keyword_line(P)
        if keywords:
            keyword_line += " " + " ".join(keywords)

        method, _ = self._resolve_method_basis(P)
        _, configuration = self.get_system_configuration(None)
        self._check_dlpno_open_shell(
            method, keyword_line, configuration.spin_multiplicity
        )
        self._check_wfx_density(P, method, configuration.spin_multiplicity)
        exact = self.exact_exchange_keywords(keyword_line, configuration.atoms.symbols)
        if exact:
            keyword_line += " " + exact
            if self._wants_gradients(P) and method_class(method, keyword_line) in (
                "MP2",
                "global double-hybrid",
                "range-separated double-hybrid",
                "DLPNO-CC",
                "CC",
            ):
                printer.important(
                    __(
                        "Note: a correlated gradient with exact exchange needs enough "
                        "memory per process for ORCA to treat every MO in one batch; "
                        "ORCA 6.1.1 computes the gradient wrongly otherwise, and this "
                        "step then stops with an error. If that happens, use fewer "
                        "ranks with a larger 'memory' per core.",
                        indent=self.indent + 4 * " ",
                    )
                )
            if configuration.n_atoms == 1:
                reason = (
                    "this single atom, because ORCA's default COSX "
                    "approximation can give wrong virtual orbitals, and so "
                    "wrong MP2 energies, for some lone atoms."
                )
            else:
                reason = (
                    "this structure, because ORCA's default COSX approximation "
                    "gives spurious forces for Na, Mg, Zn, B and P."
                )
            printer.important(
                __(
                    f"Note: using exact exchange (NoCOSX) for {reason} Add "
                    "'RIJCOSX' to the extra keywords to use COSX anyway.",
                    indent=self.indent + 4 * " ",
                )
            )

        # Warn when we had to fall back to a numerical gradient -- it is much
        # more costly (a displaced single point per degree of freedom).
        if self._wants_gradients(P) and self._gradient_availability(P) == "numeric":
            method, _ = self._resolve_method_basis(P)
            printer.important(
                __(
                    f"Note: ORCA has no analytic gradient for {method}, so the "
                    "gradient is computed numerically (NumGrad). This is much "
                    "more expensive than an analytic gradient.",
                    indent=self.indent + 4 * " ",
                )
            )

        extra_blocks, extra_files = self.extra_input(P)
        data = self.run_orca(
            keyword_line,
            extra_blocks=extra_blocks,
            extra_files=extra_files,
            make_wfx=self.wfx_mode(P),
            sthresh_retry=self.sthresh_retry(P),
        )
        if P.get("save wavefunction", "no") == "yes":
            self._record_wfx_density(P, method)

        if P.get("save orbital checkpoint", "no") == "yes":
            self._save_orbital_checkpoint(P)

        self._data = data
        self._cite_references(P)
        self.analyze(P=P, data=data)

        return self.next()

    # ------------------------------------------------------------------
    # Citations
    # ------------------------------------------------------------------
    def _cite_references(self, P):
        """Cite ORCA's suggested papers (from orca.bibtex), the supporting
        libraries (libint, libXC), and the basis set (via the Basis Set
        Exchange). Citation problems are logged, never fatal.
        """
        for what, fn in (
            ("ORCA suggested references", self._cite_orca_bibtex),
            ("ORCA support libraries", lambda: self._cite_libraries(P)),
            ("the DFT functional", lambda: self._cite_functional(P)),
            ("the basis set", lambda: self._cite_basis(P)),
        ):
            try:
                fn()
            except Exception as e:
                logger.warning(f"Could not cite {what}: {e}")

    def _essential_dois(self):
        """DOIs ORCA lists under 'List of essential papers' in orca.out -- the
        minimum-necessary (main) ORCA citation(s)."""
        out = Path(self.directory) / "orca.out"
        if not out.exists():
            return set()
        text = out.read_text()
        m = re.search(
            r"List of essential papers.*?(?=List of papers to cite|\Z)",
            text,
            re.DOTALL,
        )
        section = m.group(0) if m else ""
        return {
            d.strip().lower().rstrip(".")
            for d in re.findall(r"doi\.org/(\S+)", section)
        }

    def _cite_orca_bibtex(self):
        """Ingest ORCA's orca.bibtex. The essential (main) paper is cited at
        level 1; the rest at level 2, to keep the primary list short."""
        path = Path(self.directory) / "orca.bibtex"
        if not path.exists():
            return
        essential = self._essential_dois()
        writer = BibTexWriter()
        for key, entry in bibtexparser.loads(path.read_text()).entries_dict.items():
            doi = (entry.get("doi", "") or "").strip().lower().rstrip(".")
            level = 1 if (doi and doi in essential) else 2
            self.references.cite(
                raw=writer._entry_to_bibtex(entry),
                alias=f"orca-{key}",
                module="orca_step",
                level=level,
                note="Suggested by ORCA for this calculation.",
            )

    def _cite_libraries(self, P):
        """Cite the supporting libraries. libint is used for the 2-electron
        integrals in every run; libXC only for DFT."""
        aliases = ["libint2"]
        if self._is_dft(P):
            aliases.append("libxc")
        for alias in aliases:
            if alias in self._bibliography:
                self.references.cite(
                    raw=self._bibliography[alias],
                    alias=alias,
                    module="orca_step",
                    level=2,
                    note=f"ORCA uses the {alias} library.",
                )

    def _cite_functional(self, P):
        """For a DFT run, cite the functional's references (mined from the ORCA
        manual; keys in metadata['dft functionals'], bibtex in references.bib)."""
        if not self._is_dft(P):
            return
        method, _ = self._resolve_method_basis(P)
        method, _ = orca_step.split_dispersion(method)
        funcs = orca_step.metadata.get("dft functionals", {})
        # Case-insensitive match on the ORCA functional keyword.
        keys = funcs.get(method)
        if keys is None:
            keys = next(
                (v for k, v in funcs.items() if k.upper() == method.upper()), None
            )
        for key in keys or []:
            if key in self._bibliography:
                self.references.cite(
                    raw=self._bibliography[key],
                    alias=key,
                    module="orca_step",
                    level=2,
                    note=f"Reference for the {method} density functional.",
                )

    def _is_dft(self, P):
        """Whether the requested method is a DFT functional (so libXC is used)."""
        use_mc = P["use model chemistry"]
        if not isinstance(use_mc, bool):
            use_mc = use_mc == "yes"
        if use_mc:
            if self.variable_exists("_model_chemistry"):
                mc = self.get_variable("_model_chemistry")
                return (mc.get("type", "") or "").upper() == "DFT"
            return False
        method = P["method"]
        if method == "DFT":
            return True
        # Legacy flowcharts (pre-catalog) stored the functional keyword directly
        # as the method; recognize those too.
        if method in orca_step.metadata["functionals"]:
            return True
        return orca_step.metadata["methods"].get(method, {}).get("type") == "DFT"

    def _cite_basis(self, P):
        """Cite the orbital basis set's own references (always -- the basis is
        used regardless of source). The Basis Set Exchange *tool* citation is
        added only when the basis was actually fetched from the BSE."""
        # An extrapolation spans a whole family, not one named basis -- skip.
        if self._extrapolating(P):
            return
        _, basis = self._resolve_method_basis(P)
        using_bse = self._using_bse(P)
        basis = self._strip_bse(basis)
        if not basis:
            return
        _, configuration = self.get_system_configuration(None)
        znums = sorted(set(configuration.atoms.atomic_numbers))

        import basis_set_exchange as bse

        # fmt="json" returns only the basis's own references -- NOT the BSE tool
        # citation (which fmt="bib" would prepend).
        data = json.loads(bse.get_references(basis, elements=znums, fmt="json"))
        seen = set()
        for block in data:
            for info in block.get("reference_info", []):
                for pair in info.get("reference_data", []):
                    key, entry = pair[0], pair[1]
                    if key in seen:
                        continue
                    seen.add(key)
                    self.references.cite(
                        raw=self._json_to_bibtex(key, entry),
                        alias=f"basis-{key}",
                        module="orca_step",
                        level=2,
                        note=f"Reference for the {basis} basis set.",
                    )

        # The BSE tool itself -- only when we actually used the BSE.
        if using_bse and "bse" in self._bibliography:
            self.references.cite(
                raw=self._bibliography["bse"],
                alias="bse",
                module="orca_step",
                level=2,
                note="Basis set obtained from the Basis Set Exchange.",
            )

    @staticmethod
    def _json_to_bibtex(key, e):
        """Build a bibtex entry from a BSE json reference dict."""
        lines = [f"@{e.get('_entry_type', 'article')}{{{key},"]
        if e.get("authors"):
            lines.append(f"    author = {{{' and '.join(e['authors'])}}},")
        for field in ("title", "journal", "volume", "pages", "year", "doi"):
            if e.get(field):
                lines.append(f"    {field} = {{{e[field]}}},")
        return "\n".join(lines).rstrip(",") + "\n}"

    def calculate_energy_of_formation(
        self, P, data, configuration, *, temperature=None
    ):
        """Compute formation-referenced energies via the shared
        ``seamm_thermochemistry`` reference database -- the ORCA counterpart
        of ``gaussian_step.Substep.calculate_energy_of_formation``, extended
        with temperature-dependent enthalpy/Gibbs energy of formation.

        Always computes ``data["E atomization"]`` and ``data["DfE0"]``
        (0 K, electronic-only) when an energy is available -- these need no
        frequency calculation. When `temperature` is given (the Frequencies
        sub-step's requested temperature) and `data` already carries
        "enthalpy"/"gibbs energy" (kJ/mol absolute totals, as written by
        the Frequencies sub-step's thermochemistry parsing), this also
        computes ``data["DfHT"]`` and ``data["DfGT"]`` -- the enthalpy and
        Gibbs energy of formation AT that temperature, via
        `seamm_thermochemistry.formation_enthalpy`/`formation_gibbs_energy`.

        A missing formation energy must never break an ORCA job: if
        ``seamm_thermochemistry`` isn't installed, its database isn't
        built, or the reference data doesn't cover this
        composition/method/basis yet, this returns a short explanatory
        message instead of raising. A missing DfHT/DfGT dependency (most
        commonly: no standard-state entropy yet for one of the elements)
        does not block DfE0 -- it is just left out of `data` and noted in
        the returned report text.

        Parameters
        ----------
        P : dict
            The current parameter values (for the method/basis).
        data : dict
            The parsed results of the calculation; mutated in place.
        configuration : molsystem._Configuration
            The system whose composition defines the reference reaction.
        temperature : float, optional
            Temperature, in K, for DfHT/DfGT. Omit for a plain Energy job
            (no thermochemistry available).

        Returns
        -------
        str
            The detailed, citable report (`seamm_thermochemistry.format_report`)
            -- the DB version, the atomic reference energies/citations used,
            and each computed quantity -- or a short explanatory message if
            nothing could be computed at all.
        """
        method, basis = self._resolve_method_basis(P)
        if self._extrapolating(P):
            basis = self._extrapolation_keyword(P)
        basis = self._strip_bse(basis)
        # The reference database stores functional keywords in their
        # model-chemistry-safe spelling (see orca_step.mc_method_alias),
        # matching how the atom-energy reference runs were tagged. A DLPNO
        # double hybrid uses its canonical parent's atoms: DLPNO cannot run
        # H at all ("no pairs to be correlated"), the DLPNO effect on an
        # isolated atom is <0.07 kJ/mol, and a molecule's DLPNO error is not
        # a sum of atomic ones, so separate DLPNO atoms would buy nothing.
        parent = orca_step.dlpno_parent(method)
        lookup_method = orca_step.mc_method_alias(parent or method)

        counts = Counter(configuration.atoms.atomic_numbers)
        composition = Counter()
        for atno, count in counts.items():
            composition[elements.to_symbols([atno])[0]] += count

        formula = "".join(
            symbol if count == 1 else f"{symbol}{count}"
            for symbol, count in sorted(composition.items())
        )
        name = f"Formula: {formula}"
        try:
            name = configuration.PC_iupac_name(fallback=name)
        except Exception:
            pass
        if name is None:
            name = f"Formula: {formula}"

        level = f"{method}/{basis}" if basis else method

        try:
            from seamm_thermochemistry import (
                ThermoDB,
                atomization_energy,
                formation_energy,
                formation_enthalpy,
                formation_gibbs_energy,
                format_report,
                MissingReferenceData,
            )
        except ImportError:
            return (
                f"Thermochemistry of {name} with {level}\n\n"
                "seamm_thermochemistry is not installed; cannot calculate "
                "an energy of formation."
            )

        try:
            with ThermoDB(read_only=True) as db:
                E = Q_(data["energy"], "E_h").m_as("kJ/mol")
                data["E atomization"] = atomization_energy(
                    composition,
                    E,
                    db,
                    "orca",
                    lookup_method,
                    settings=basis,
                    units="kJ/mol",
                )
                data["DfE0"] = formation_energy(
                    composition,
                    E,
                    db,
                    "orca",
                    lookup_method,
                    settings=basis,
                    anchor=True,
                    anchor_at_0K=True,
                    units="kJ/mol",
                )

                H = data.get("enthalpy")
                if temperature is not None and H is not None:
                    try:
                        data["DfHT"] = formation_enthalpy(
                            composition,
                            H,
                            temperature,
                            db,
                            "orca",
                            lookup_method,
                            settings=basis,
                            units="kJ/mol",
                        )
                    except MissingReferenceData:
                        pass

                G = data.get("gibbs energy")
                if temperature is not None and G is not None:
                    try:
                        data["DfGT"] = formation_gibbs_energy(
                            composition,
                            G,
                            temperature,
                            db,
                            "orca",
                            lookup_method,
                            settings=basis,
                            units="kJ/mol",
                        )
                    except MissingReferenceData:
                        pass

                report = format_report(
                    composition,
                    db,
                    "orca",
                    lookup_method,
                    settings=basis,
                    units="kJ/mol",
                    name=name,
                    level_label=level,
                    system_energy=E,
                    system_enthalpy=H if temperature is not None else None,
                    system_gibbs_energy=G if temperature is not None else None,
                    temperature=temperature,
                )
                if parent is not None:
                    report += (
                        f"\n\nThe atomic reference energies are those of the "
                        f"canonical {parent}; the DLPNO approximation changes "
                        "isolated-atom energies by less than 0.07 kJ/mol."
                    )
        except FileNotFoundError:
            return (
                f"Thermochemistry of {name} with {level}\n\n"
                "The seamm_thermochemistry reference database is not "
                "built; cannot calculate an energy of formation."
            )
        except MissingReferenceData as e:
            return (
                f"Thermochemistry of {name} with {level}\n\n"
                f"Cannot calculate the energy of formation: {e}"
            )

        return report

    def final_coordinates(self, configuration):
        """The Cartesian coordinates (Å) of the geometry the energy belongs to:
        the configuration's, for a single point."""
        return configuration.atoms.get_coordinates(fractionals=False)

    def store_fingerprints(self, configuration, data, kinds=("settings",)):
        """Store the fingerprints of the calculation's settings with its results
        (see :mod:`orca_step.fingerprint`): ``settings fingerprint#ORCA#<model>``
        etc., or the frequency ones for ``kinds`` "frequency"."""
        record = (data or {}).get("calculation record")
        if record is None or configuration is None:
            return
        try:
            record = dict(record)
            record["geometry fingerprint"] = geometry_fingerprint(
                configuration.atoms.atomic_numbers,
                self.final_coordinates(configuration),
            )
            for kind in kinds:
                self.store_calculation_record(configuration, "ORCA", record, kind=kind)
        except Exception as e:  # pragma: no cover - never stop the step
            logger.warning(f"Could not store the fingerprints of the calculation: {e}")

    def analyze(self, indent="", P=None, data=None, **kwargs):
        """Parse the properties, store them, print a summary, write CSV files,
        and optionally apply bond orders / Hirshfeld charges to the structure."""
        if P is None:
            P = self.parameters.current_values_to_dict(
                context=seamm.flowchart_variables._data
            )
        directory = Path(self.directory)
        props = self._parse_properties(directory)
        # Keep the run_orca energy if parsing missed it.
        if "energy" not in props and data and data.get("energy") is not None:
            props["energy"] = data["energy"]

        _, configuration = self.get_system_configuration(None)
        n_atoms = configuration.n_atoms
        try:
            max_print = int(self.parent.options.get("max_atoms_to_print", 25))
        except (TypeError, ValueError):
            max_print = 25

        # Calculate the energy of formation, if possible. 0 K, ZPE-free, via
        # seamm_thermochemistry -- see calculate_energy_of_formation's docstring.
        if "energy" in props:
            formation_text = self.calculate_energy_of_formation(P, props, configuration)
            if formation_text:
                (directory / "Thermochemistry.txt").write_text(formation_text)

        # Store the scalar/array results (writes the storable properties to the
        # configuration and any results the user asked to save).
        try:
            self.store_results(configuration=configuration, data=props)
        except Exception as e:  # pragma: no cover
            logger.warning(f"Could not store results: {e}")
        # Always stored: other steps, e.g. Thermochemistry, look for them
        self.store_properties(configuration, props, ["energy"])
        self.store_fingerprints(configuration, data)

        self._print_scalar_summary(props)
        self._report_gradients(props)
        self._report_charges(props, configuration, directory, n_atoms, max_print)
        self._report_mayer(P, props, configuration, directory, n_atoms, max_print)
        self._report_hirshfeld(P, props, configuration, directory, n_atoms, max_print)

    # ------------------------------------------------------------------
    # Output parsing
    # ------------------------------------------------------------------
    def _parse_properties(self, directory):
        """Parse the available properties from orca.out."""
        path = Path(directory) / "orca.out"
        text = path.read_text() if path.exists() else ""
        p = {}

        def last_float(pattern):
            m = re.findall(pattern, text)
            return float(m[-1]) if m else None

        for key, pat in (
            ("energy", r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)"),
            ("ccsd energy", r"E\(CCSD\)\s*\.*\s*(-?\d+\.\d+)"),
            ("ccsd(t) energy", r"E\(CCSD\(T\)\)\s*\.*\s*(-?\d+\.\d+)"),
            ("mp2 energy", r"MP2 TOTAL ENERGY:?\s*(-?\d+\.\d+)"),
            ("dipole magnitude", r"Magnitude \(Debye\)\s*:\s*(-?\d+\.\d+)"),
            (
                "isotropic polarizability",
                r"Isotropic polarizability\s*:?\s*(-?\d+\.\d+)",
            ),
        ):
            v = last_float(pat)
            if v is not None:
                p[key] = v

        m = re.findall(
            r"TOTAL SCF ENERGY.*?Total Energy\s*:\s*(-?\d+\.\d+)\s*Eh", text, re.DOTALL
        )
        if m:
            p["scf energy"] = float(m[-1])

        m = self._last(r"<S\*\*2>\s*[:=]\s*(-?\d+\.\d+)", text)
        if m:
            p["S^2"] = float(m.group(1))

        m = self._last(
            r"Total Dipole Moment\s*:\s*(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)",
            text,
        )
        if m:  # a.u. -> Debye
            au2d = 2.5417464519
            p["dipole moment"] = [round(float(m.group(i)) * au2d, 6) for i in (1, 2, 3)]

        m = self._last(
            r"Rotational constants in MHz\s*:\s*"
            r"(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)",
            text,
        )
        if m:  # MHz -> GHz
            p["rotational constants"] = [
                round(float(m.group(i)) / 1000, 6) for i in (1, 2, 3)
            ]

        self._parse_orbitals(text, p)
        p["mulliken charges"] = self._parse_atom_charges(
            text, "MULLIKEN ATOMIC CHARGES"
        )
        p["löwdin charges"] = self._parse_atom_charges(text, "LÖWDIN ATOMIC CHARGES")
        p["hirshfeld charges"] = self._parse_hirshfeld(text)
        p["mayer valences"], p["mayer bonds"] = self._parse_mayer(text)
        p["gradients"] = self._parse_gradients(directory, text)
        return {k: v for k, v in p.items() if v not in (None, [], {})}

    def _parse_gradients(self, directory, text=""):
        """The Cartesian energy gradient (E_h/bohr) as ``[n_atoms][3]``.

        Prefer the structured ``orca.engrad`` file (written when ``! EnGrad`` is
        requested); fall back to the ``CARTESIAN GRADIENT`` block in orca.out.
        """
        path = Path(directory) / "orca.engrad"
        if path.exists():
            lines = [
                ln.strip()
                for ln in path.read_text().splitlines()
                if ln.strip() and not ln.strip().startswith("#")
            ]
            try:
                n = int(lines[0])  # number of atoms
                vals = [float(x) for x in lines[2 : 2 + 3 * n]]  # noqa: E203
                if len(vals) == 3 * n:
                    return [vals[3 * i : 3 * i + 3] for i in range(n)]  # noqa: E203
            except (ValueError, IndexError):
                pass

        # Fall back to the orca.out CARTESIAN GRADIENT block.
        m = self._last(r"CARTESIAN GRADIENT\s*\n-+\n(.*?)\n\s*\n", text, re.DOTALL)
        if not m:
            return None
        grad = []
        for row in m.group(1).splitlines():
            nums = re.findall(r"-?\d+\.\d+", row)
            if len(nums) >= 3:
                grad.append([float(x) for x in nums[-3:]])
        return grad or None

    @staticmethod
    def _last(pattern, text, flags=0):
        """The last match of `pattern` in `text` (for optimizations, the property
        blocks are printed per geometry -- we want the final one)."""
        matches = list(re.finditer(pattern, text, flags))
        return matches[-1] if matches else None

    def _parse_orbitals(self, text, p):
        """HOMO/LUMO (and nHOMO/nLUMO) energies + the gap from the orbital list."""
        m = self._last(r"ORBITAL ENERGIES\s*\n-+\n(.*?)\n\s*\n", text, re.DOTALL)
        if not m:
            return
        rows = re.findall(
            r"^\s*\d+\s+(\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$", m.group(1), re.M
        )
        occ = [i for i, r in enumerate(rows) if float(r[0]) > 0.5]
        if not occ or occ[-1] + 1 >= len(rows):
            return
        h, lu = occ[-1], occ[-1] + 1
        # Orbital energies are reported in eV, not E_h: eV is the conventional
        # unit for orbital energies (volts are physically meaningful). ORCA
        # prints both; column 2 (0-based) of the table is the eV value.
        p["HOMO energy"] = float(rows[h][2])
        p["LUMO energy"] = float(rows[lu][2])
        p["HOMO-LUMO gap"] = round(float(rows[lu][2]) - float(rows[h][2]), 4)  # eV
        p["HOMO index"], p["LUMO index"] = h, lu
        if h - 1 >= 0:
            p["nHOMO energy"] = float(rows[h - 1][2])
        if lu + 1 < len(rows):
            p["nLUMO energy"] = float(rows[lu + 1][2])

    def _parse_atom_charges(self, text, header):
        # Block runs from the header to the next blank line. (Mulliken ends with
        # a "Sum of atomic charges" line, Löwdin does not -- so terminate on the
        # blank line and pull out only the per-atom "<i> <El> : <q>" lines.) Use
        # the last block, so an optimization reports the final geometry.
        m = self._last(re.escape(header) + r"\s*\n-+\n(.*?)\n\s*\n", text, re.DOTALL)
        if not m:
            return []
        return [
            float(x)
            for x in re.findall(r"^\s*\d+\s+\w+\s*:\s*(-?\d+\.\d+)", m.group(1), re.M)
        ]

    def _parse_hirshfeld(self, text):
        m = self._last(
            r"HIRSHFELD ANALYSIS.*?CHARGE\s+SPIN\s*\n(.*?)\n\s*\n", text, re.DOTALL
        )
        if not m:
            return []
        return [
            float(r)
            for r in re.findall(r"^\s*\d+\s+\w+\s+(-?\d+\.\d+)", m.group(1), re.M)
        ]

    def _parse_mayer(self, text):
        # Use the LAST occurrence of each block (final geometry of an optimization).
        m = self._last(
            r"ATOM\s+NA\s+ZA\s+QA\s+VA\s+BVA\s+FA\s*\n(.*?)\n\s*\n", text, re.DOTALL
        )
        valences = []
        if m:
            for line in m.group(1).splitlines():
                f = line.split()
                if len(f) >= 7:
                    valences.append(float(f[5]))  # VA column
        bonds = []
        m = self._last(
            r"Mayer bond orders larger than.*?\n(.*?)\n\s*\n", text, re.DOTALL
        )
        if m:
            bonds = [
                (int(i), int(j), float(o))
                for i, j, o in re.findall(
                    r"B\(\s*(\d+)-\w+\s*,\s*(\d+)-\w+\s*\)\s*:\s*(-?\d+\.\d+)",
                    m.group(1),
                )
            ]
        return valences, bonds

    # ------------------------------------------------------------------
    # Reporting
    # ------------------------------------------------------------------
    def _print_scalar_summary(self, p):
        rows = []

        def add(prop, value, units="", fmt="{:.6f}"):
            if value is not None:
                rows.append([prop, fmt.format(value), units])

        # Formation-referenced quantities first -- the headline numbers for
        # a chemist reading this report -- most complete/temperature-aware
        # first, down to the bare electronic quantities.
        temperature = p.get("formation temperature")
        t_label = f" ({temperature:.2f} K)" if temperature is not None else ""
        add(f"Enthalpy of formation{t_label}", p.get("DfHT"), "kJ/mol", "{:.2f}")
        add(f"Gibbs energy of formation{t_label}", p.get("DfGT"), "kJ/mol", "{:.2f}")
        add("Energy of formation (0 K)", p.get("DfE0"), "kJ/mol", "{:.2f}")
        add("Atomization energy", p.get("E atomization"), "kJ/mol", "{:.2f}")
        add("Zero-point energy", p.get("zero point energy"), "kJ/mol", "{:.2f}")

        add("Total energy", p.get("energy"), "E_h", "{:.8f}")
        add("SCF energy", p.get("scf energy"), "E_h", "{:.8f}")
        add("MP2 energy", p.get("mp2 energy"), "E_h", "{:.8f}")
        add("CCSD energy", p.get("ccsd energy"), "E_h", "{:.8f}")
        add("CCSD(T) energy", p.get("ccsd(t) energy"), "E_h", "{:.8f}")
        if "HOMO energy" in p:
            add(f"HOMO energy (MO {p['HOMO index']})", p["HOMO energy"], "eV", "{:.4f}")
            add(f"LUMO energy (MO {p['LUMO index']})", p["LUMO energy"], "eV", "{:.4f}")
        add("HOMO-1 energy", p.get("nHOMO energy"), "eV", "{:.4f}")
        add("LUMO+1 energy", p.get("nLUMO energy"), "eV", "{:.4f}")
        add("HOMO-LUMO gap", p.get("HOMO-LUMO gap"), "eV", "{:.3f}")
        if "dipole moment" in p:  # 3-vector -> one row per component
            for comp, v in zip("XYZ", p["dipole moment"]):
                add(f"Dipole moment {comp}", v, "debye", "{:.4f}")
        add("Dipole magnitude", p.get("dipole magnitude"), "debye", "{:.4f}")
        if "rotational constants" in p:
            for comp, v in zip("ABC", p["rotational constants"]):
                add(f"Rotational constant {comp}", v, "GHz", "{:.4f}")
        add(
            "Isotropic polarizability",
            p.get("isotropic polarizability"),
            "a.u.",
            "{:.4f}",
        )
        add("<S^2>", p.get("S^2"), "", "{:.4f}")

        if rows:
            tmp = tabulate(
                rows,
                headers=["Property", "Value", "Units"],
                tablefmt="rounded_outline",
                colalign=("left", "right", "left"),
                disable_numparse=True,
            )
            printer.normal("")
            printer.normal(textwrap.indent(tmp, self.indent + 7 * " "))

    def _report_gradients(self, p):
        """Note that the gradient was computed and the largest component, which
        is the useful at-a-glance number; the full array goes to Results.json."""
        grad = p.get("gradients")
        if not grad:
            return
        gmax = max(abs(g) for row in grad for g in row)
        printer.normal(
            __(
                f"Computed the energy gradient on {len(grad)} atoms "
                f"(largest component {gmax:.6f} E_h/bohr).",
                indent=self.indent + 4 * " ",
            )
        )

    def _report_charges(self, p, configuration, directory, n_atoms, max_print):
        symbols = list(configuration.atoms.symbols)
        for name, key in (
            ("Mulliken", "mulliken charges"),
            ("Löwdin", "löwdin charges"),
        ):
            charges = p.get(key)
            if not charges or len(charges) != n_atoms:
                continue
            self._write_charge_csv(directory, key.replace(" ", "_"), symbols, charges)
        if n_atoms <= max_print and p.get("mulliken charges"):
            tbl = {"Atom": list(range(1, n_atoms + 1)), "Element": symbols}
            if len(p.get("mulliken charges", [])) == n_atoms:
                tbl["Mulliken"] = [f"{q:.4f}" for q in p["mulliken charges"]]
            if len(p.get("löwdin charges", [])) == n_atoms:
                tbl["Löwdin"] = [f"{q:.4f}" for q in p["löwdin charges"]]
            self._print_table("Atomic charges (e)", tbl)

    @staticmethod
    def _write_charge_csv(directory, name, symbols, charges):
        with open(Path(directory) / f"{name}.csv", "w", newline="") as fd:
            w = csv.writer(fd)
            w.writerow(["Atom", "Element", "Charge"])
            for i, (s, q) in enumerate(zip(symbols, charges), start=1):
                w.writerow([i, s, f"{q:.6f}"])

    def _report_mayer(self, P, p, configuration, directory, n_atoms, max_print):
        control = P["bond orders"]
        if control == "no":
            return
        bonds = p.get("mayer bonds", [])
        # Always write the bond orders (above threshold) to a CSV.
        with open(Path(directory) / "mayer_bond_orders.csv", "w", newline="") as fd:
            w = csv.writer(fd)
            w.writerow(["i", "j", "bond order", "multiplicity"])
            for i, j, order in bonds:
                if order > 0.5:
                    w.writerow(
                        [i + 1, j + 1, f"{order:.4f}", self._multiplicity(order)[1]]
                    )

        names = configuration.atoms.names
        signif = [(i, j, o) for i, j, o in bonds if o > 0.5]
        if n_atoms <= max_print and signif:
            tbl = {
                "i": [names[i] for i, _, _ in signif],
                "j": [names[j] for _, j, _ in signif],
                "bond order": [f"{o:.3f}" for _, _, o in signif],
                "multiplicity": [self._multiplicity(o)[1] for _, _, o in signif],
            }
            self._print_table("Mayer bond orders", tbl)

        if control == "yes, and apply to structure" and signif:
            ids = configuration.atoms.ids
            iatoms = [ids[i] for i, _, _ in signif]
            jatoms = [ids[j] for _, j, _ in signif]
            orders = [self._multiplicity(o)[0] for _, _, o in signif]
            configuration.new_bondset()
            configuration.bonds.append(i=iatoms, j=jatoms, bondorder=orders)
            printer.normal(
                __(
                    "Replaced the bonds in the structure with those from the Mayer "
                    "bond orders.",
                    indent=self.indent + 4 * " ",
                )
            )

    @staticmethod
    def _multiplicity(order):
        """(bondorder code, label) from a bond order, MOPAC-style thresholds."""
        if 1.3 < order < 1.7:
            return 5, "aromatic"
        n = round(order)
        return n, {1: "single", 2: "double", 3: "triple"}.get(n, str(n))

    def _report_hirshfeld(self, P, p, configuration, directory, n_atoms, max_print):
        control = P["Hirshfeld charges"]
        if control == "no":
            return
        charges = p.get("hirshfeld charges", [])
        symbols = list(configuration.atoms.symbols)
        if not charges:
            printer.normal(
                __(
                    "Hirshfeld charges were requested but not found in the output.",
                    indent=self.indent + 4 * " ",
                )
            )
            return
        self._write_charge_csv(directory, "hirshfeld_charges", symbols, charges)
        if n_atoms <= max_print and len(charges) == n_atoms:
            self._print_table(
                "Hirshfeld charges (e)",
                {
                    "Atom": list(range(1, n_atoms + 1)),
                    "Element": symbols,
                    "Charge": [f"{q:.4f}" for q in charges],
                },
            )
        if control == "yes, and apply to structure" and len(charges) == n_atoms:
            atoms = configuration.atoms
            if "charge" not in atoms:
                atoms.add_attribute(
                    "charge", coltype="float", configuration_dependent=True
                )
            atoms["charge"][0:] = list(charges)
            printer.normal(
                __(
                    "Stored the Hirshfeld charges as the atomic charges on the "
                    "structure.",
                    indent=self.indent + 4 * " ",
                )
            )

    def _print_table(self, title, table):
        tmp = tabulate(
            table, headers="keys", tablefmt="rounded_outline", disable_numparse=True
        )
        printer.normal("")
        printer.normal(textwrap.indent(title + "\n" + tmp, self.indent + 7 * " "))

    def cleanup(self):
        """Nothing to clean up for a single point."""
        pass
