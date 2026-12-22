#!/usr/bin/env python3
"""
orca_mdi.py -- MDI engine wrapping ORCA for use as a persistent energy/force
engine behind the SEAMM MDI facility (seamm_mdi.MDIEngine) and any MDI driver.

ORCA has no in-process Python API for single-point energies and gradients, so
this engine runs the ``orca`` binary once per geometry inside a persistent
working directory. Keeping the same directory (and job name ``orca``) lets ORCA
autostart from the previous ``orca.gbw``, so each geometry's SCF starts from the
last geometry's orbitals -- the main saving for a scan of nearby structures. All
structural information (atom count, elements, coordinates) comes from the MDI
handshake; charge and multiplicity come from CLI defaults, optionally overridden
by >TOTCHARGE / >ELEC_MULT.

Note ORCA's per-geometry cost: unlike the semiempirical engines, ORCA is not
dominated by start-up, so the persistent-engine win is smaller (orbital reuse
plus not re-parsing a sub-flowchart each point). It is provided so ORCA is a
first-class MDI engine like MOPAC/xTB -- e.g. for the Dimer Builder's energy
contact search and future driver retrofits.

Usage (TCP; the driver picks the port/host):
    python orca_mdi.py \\
        -mdi "-role ENGINE -name ORCA -method TCP -port 8021 -hostname localhost" \\
        --orca /path/to/orca --method B3LYP --basis def2-SVP \\
        --charge 0 --multiplicity 1

Besides the standard commands the engine answers <FINGERPRINT_LENGTH and
<FINGERPRINT, the fingerprints of the settings of its last energy and Hessian
runs as JSON (see orca_step.fingerprint), the same as the ORCA step stores for
the same calculation; and <SPIN, the <S**2> of the last energy/gradient and its
ideal value S(S+1), two doubles (both NaN for a closed-shell RKS calculation, where
ORCA prints none).

Dependencies (all present in the SEAMM environment): pymdi, numpy, seamm_util,
and the ORCA executable (its full path passed with --orca so it can find its
sub-programs).
"""

import argparse
import json
import logging
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

from seamm_util import Q_, element_data

try:
    from orca_step.fingerprint import orca_calculation_record, orca_version
except ImportError:  # pragma: no cover - run outside a SEAMM environment
    orca_calculation_record = None

logger = logging.getLogger("orca-mdi")

# MDI sends coordinates in bohr; ORCA input geometries are in Angstrom. Energies
# and gradients are already in atomic units (hartree, hartree/bohr) on both
# sides, so only the geometry needs converting.
ANG_PER_BOHR = Q_(1.0, "bohr").m_as("angstrom")

# Atomic number -> element symbol, from seamm_util's element data.
_Z_TO_SYMBOL = {d["atomic number"]: sym for sym, d in element_data.items()}


# ---------------------------------------------------------------------------
# ORCA-specific helpers (pure; unit-testable without a socket or ORCA present)
# ---------------------------------------------------------------------------
#: Added to every calculation: tight SCF convergence and the fine integration
#: grid. These calculations are mostly forces for training data, which need
#: both; ORCA's defaults are NormalSCF and DEFGRID2.
ACCURACY_KEYWORDS = "TIGHTSCF DEFGRID3"

_SCF_PRESETS = {
    "SLOPPYSCF", "LOOSESCF", "NORMALSCF", "STRONGSCF", "TIGHTSCF", "VERYTIGHTSCF",
    "EXTREMESCF",
}  # fmt: skip
_GRIDS = {"DEFGRID1", "DEFGRID2", "DEFGRID3"}


def accuracy_keywords(method):
    """:data:`ACCURACY_KEYWORDS`, less any of the same kind the method words
    already give: ORCA refuses two SCF presets or two grids."""
    given = {w.upper() for w in method.split()}
    words = []
    for word in ACCURACY_KEYWORDS.split():
        for kind in (_SCF_PRESETS, _GRIDS):
            if word in kind and given & kind:
                break
        else:
            words.append(word)
    return " ".join(words)


def orca_input(
    method, basis, charge, multiplicity, symbols, coords_ang, ncores=1, blocks=""
):
    """The ORCA input for a single-point energy + gradient (``EnGrad``).

    ``coords_ang`` is an (n, 3) array in Angstrom. A parallel run adds a
    ``%pal`` block; ``blocks`` is any further '%' input the method needs (e.g.
    ``%mp2 DLPNO true end``). ORCA autostarts from an existing ``orca.gbw`` in
    the run directory, so no explicit guess keyword is needed here.
    """
    lines = [
        " ".join(
            w for w in ("!", method, basis, accuracy_keywords(method), "EnGrad") if w
        )
    ]
    if ncores and ncores > 1:
        lines.append(f"%pal nprocs {ncores} end")
    if blocks:
        lines.append(blocks)
    lines.append(f"* xyz {charge} {multiplicity}")
    for sym, (x, y, z) in zip(symbols, coords_ang):
        lines.append(f"{sym:2s} {x:18.10f} {y:18.10f} {z:18.10f}")
    lines.append("*")
    lines.append("")
    return "\n".join(lines)


# Exchange schemes a user may have chosen; one of them means "leave it alone".
_EXCHANGE_SCHEME_KEYWORDS = {"RIJCOSX", "COSX", "NOCOSX", "RIJK", "RIJONX", "NORI"}


#: Elements whose atoms make ORCA 6.1.1's default RIJCOSX exchange unreliable,
#: so a job containing any of them (ghosts included) uses exact exchange
#: (orca_step#44; science's screen at revDSD-PBEP86-D4/def2-TZVPPD, DEFGRID3):
#: Na, Mg and Zn get wrong virtuals as lone ions (MP2 part off by 4.7-13.9
#: kJ/mol), Na gives spurious forces in molecules (Na-Cl net force 10.8 meV/Å
#: with RIJCOSX, 0.06 without), and B and P (BF4-, PF6-) force errors of
#: 9-11 meV/Å near equilibrium. K, Ca, Rb, Cs, Sr and Ba (3-6.5 meV/Å) and Li,
#: F and Cl (small) keep COSX, which is ~3x cheaper for EC-sized fragments.
EXACT_EXCHANGE_ELEMENTS = frozenset({"Na", "Mg", "Zn", "B", "P"})


def exact_exchange_elements(value=None):
    """The element set for the exact-exchange guard from an option.

    ``None`` (or "default") gives :data:`EXACT_EXCHANGE_ELEMENTS`; "none" or an
    empty value gives no elements, so only one-center jobs get exact exchange;
    otherwise element symbols, as a string separated by spaces or commas, or an
    iterable.
    """
    if value is None:
        return EXACT_EXCHANGE_ELEMENTS
    if isinstance(value, str):
        if value.strip().lower() == "default":
            return EXACT_EXCHANGE_ELEMENTS
        if value.strip().lower() == "none":
            return frozenset()
        value = value.replace(",", " ").split()
    return frozenset(e.strip().capitalize() for e in value if e.strip())


def exact_exchange_method(method, symbols, elements=None):
    """``method`` plus ``NoCOSX`` when ORCA's default RIJCOSX is not reliable.

    That is a one-center job (a lone atom or ion: ORCA 6.1.1 mis-builds the
    d-type virtuals of some lone atoms from scratch, ~5 kJ/mol in the MP2 part
    of a double hybrid for Na, Na+, Mg), or a job with any atom, ghosts
    included, of ``elements`` (see :func:`exact_exchange_elements`; by default
    Na, Mg, Zn, B and P, for which COSX gives wrong lone-ion energies or
    spurious forces). Exact exchange is affordable at these sizes. An exchange
    scheme already in ``method`` is kept.

    Parameters
    ----------
    method : str
        The method words of the '!' line.
    symbols : [str]
        The element symbols of the job's atoms; ghost atoms may carry ORCA's
        trailing ':'.
    elements : str or iterable or None
        The element set; None for the default.
    """
    if {w.upper() for w in method.split()} & _EXCHANGE_SCHEME_KEYWORDS:
        return method
    present = {s.rstrip(":").strip().capitalize() for s in symbols}
    if len(symbols) == 1 or present & exact_exchange_elements(elements):
        return f"{method} NoCOSX"
    return method


def exchange_method(method, symbols, cosx="by-element", elements=None):
    """``method`` with the exchange scheme the ``--cosx`` option asks for.

    "by-element" (the default) is :func:`exact_exchange_method`: NoCOSX for lone
    atoms and the elements where COSX is unreliable. "on" leaves ORCA's default
    (RIJCOSX for hybrids) and "off" uses exact exchange (NoCOSX) for every
    structure, so that a caller can give all the species of a reaction the same
    scheme. An exchange scheme already in ``method`` is kept.
    """
    if cosx == "by-element":
        return exact_exchange_method(method, symbols, elements)
    if {w.upper() for w in method.split()} & _EXCHANGE_SCHEME_KEYWORDS:
        return method
    if cosx == "off":
        return f"{method} NoCOSX"
    if cosx == "on":
        return method
    raise ValueError(f"--cosx must be 'by-element', 'on' or 'off', not '{cosx}'")


def calculation_record(workdir, input_text, atomic_numbers, coords_ang):
    """The fingerprints of the settings of the run just done in ``workdir``
    (see orca_step.fingerprint), or None outside a SEAMM environment."""
    if orca_calculation_record is None:
        return None
    files = {"orca.inp": input_text}
    if "basis.bas" in input_text:
        files["basis.bas"] = (Path(workdir) / "basis.bas").read_text()
    out = Path(workdir) / "orca.out"
    text = out.read_text(errors="replace") if out.exists() else None
    return orca_calculation_record(
        files,
        orca_version(text),
        atomic_numbers=[int(z) for z in atomic_numbers],
        coordinates=np.asarray(coords_ang).tolist(),
        out_text=text,
    )


def basis_keyword_and_block(basis, atomic_numbers, workdir):
    """The basis for the '!' line and any '%basis' block it needs.

    A ``bse:NAME`` basis comes from the Basis Set Exchange, as in the ORCA step:
    its ORCA-format definition for the elements present is written to
    ``basis.bas`` in the work directory and named with ``%basis GTOName``, and
    the '!' line carries no basis.
    """
    if basis and basis.strip().lower().startswith("bse:"):
        name = basis.split(":", 1)[1].strip()
        import basis_set_exchange as bse

        elements = sorted({int(z) for z in atomic_numbers})
        try:
            text = bse.get_basis(name, elements=elements, fmt="orca", header=False)
        except Exception as e:
            raise RuntimeError(
                f"Could not get basis set '{name}' from the Basis Set Exchange for "
                f"elements {elements}: {e}"
            )
        (Path(workdir) / "basis.bas").write_text(text)
        return "", '%basis GTOName "basis.bas" end'
    return basis, ""


#: ORCA files kept between the engine's runs: the orbitals, from which ORCA
#: autostarts the next SCF (its guess). Everything else ORCA left in the work
#: directory is removed before each run.
KEEP_BETWEEN_RUNS = {"orca.gbw"}

#: The orbitals saved by SAVE_GUESS and put back as orca.gbw by RESTORE_GUESS, so
#: every point of a finite difference starts its SCF from the reference
#: structure's orbitals rather than from the previous point's (a chain whose
#: result depends on the path: the warm-engine FD Hessian of 4-hydroxy-TEMPO,
#: SEAMM job 6074, 2026-11-26). Not 'orca.*', so clean_workdir leaves it.
REFERENCE_GUESS = "reference.gbw"


def tight_method_words(method):
    """The method words for precise finite differences (the TIGHT_SCF command),
    as ``precision="tight"`` gives a batch calculation: VERYTIGHTSCF unless the
    words already choose an SCF preset (:func:`accuracy_keywords` then drops the
    engine's TIGHTSCF)."""
    if {w.upper() for w in method.split()} & _SCF_PRESETS:
        return method
    return f"{method} VERYTIGHTSCF"


def clean_workdir(workdir):
    """Remove the files a previous ORCA run left in the work directory, keeping
    ``orca.gbw`` for the SCF guess (and files that are not ORCA's, e.g.
    ``basis.bas``). An analytic Hessian (``AnFreq``) run after an ``EnGrad`` in
    the same directory found the old density container ("WARNING: Old
    DensityContainer found on disk!") and, for 4-hydroxy-TEMPO, gave a Hessian
    with eigenvalues of -3e7 cm^-1 (Thermochemistry job 6043, 2026-11-25).
    Returns the names removed."""
    removed = []
    for path in sorted(Path(workdir).glob("orca.*")):
        if path.name in KEEP_BETWEEN_RUNS or not path.is_file():
            continue
        path.unlink()
        removed.append(path.name)
    return removed


def parse_spin(out_text):
    """(<S**2>, S(S+1)) of the last SCF in ORCA's stdout, or (nan, nan) when it
    printed none (a closed-shell, spin-restricted calculation)."""
    s2 = re.findall(r"Expectation value of <S\*\*2>\s*:\s*(-?\d+\.\d+)", out_text)
    ideal = re.findall(r"Ideal value S\*\(S\+1\)[^:]*:\s*(-?\d+\.\d+)", out_text)
    if not s2 or not ideal:
        return float("nan"), float("nan")
    return float(s2[-1]), float(ideal[-1])


def parse_energy(out_text):
    """The final single-point energy (hartree) from ORCA's stdout, or None."""
    matches = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", out_text)
    return float(matches[-1]) if matches else None


def orca_hessian_input(
    method, basis, charge, multiplicity, symbols, coords_ang, ncores=1, blocks=""
):
    """ORCA input for an analytic Hessian (``! AnFreq``), which writes an
    ``orca.hess`` file. Same geometry/charge/multiplicity handling as the
    energy+gradient input; ``AnFreq`` needs an analytic second derivative for the
    method (HF, most DFT, MP2). Methods without one should fall back to
    finite-differencing the gradient on the driver side."""
    lines = [
        " ".join(
            w for w in ("!", method, basis, accuracy_keywords(method), "AnFreq") if w
        )
    ]
    if ncores and ncores > 1:
        lines.append(f"%pal nprocs {ncores} end")
    if blocks:
        lines.append(blocks)
    lines.append(f"* xyz {charge} {multiplicity}")
    for sym, (x, y, z) in zip(symbols, coords_ang):
        lines.append(f"{sym:2s} {x:18.10f} {y:18.10f} {z:18.10f}")
    lines.append("*")
    lines.append("")
    return "\n".join(lines)


def parse_hessian(hess_text, natoms):
    """The Cartesian Hessian (hartree/bohr^2) as a (3n, 3n) array from an
    ``orca.hess`` file's ``$hessian`` block.

    The block is: the dimension on its own line, then column-blocks (5 columns
    each) -- a header line of column indices followed by one line per row that
    begins with the row index and lists that row's values for those columns."""
    n = 3 * natoms
    lines = hess_text.splitlines()
    start = next((i for i, ln in enumerate(lines) if ln.strip() == "$hessian"), None)
    if start is None:
        raise RuntimeError("no $hessian block in the ORCA .hess file")
    dim = int(lines[start + 1].split()[0])
    if dim != n:
        raise RuntimeError(f".hess dimension {dim} != 3*natoms ({n}).")
    H = np.zeros((n, n))
    j = start + 2
    cols_done = 0
    while cols_done < n:
        col_idx = [int(c) for c in lines[j].split()]
        j += 1
        for _ in range(n):
            parts = lines[j].split()
            row = int(parts[0])
            for k, c in enumerate(col_idx):
                H[row, c] = float(parts[1 + k])
            j += 1
        cols_done += len(col_idx)
    return H


def parse_engrad(engrad_text, natoms):
    """The Cartesian gradient (hartree/bohr) as an (natoms, 3) array from the
    contents of an ``orca.engrad`` file."""
    # The gradient block is 3*natoms floats following the header line; the file
    # interleaves '#'-comment lines, so pull every float and slice out the
    # gradient (which comes right after the single energy value).
    nums = re.findall(r"-?\d+\.\d+(?:[eE][+-]?\d+)?", engrad_text)
    # Layout: [energy, gx1, gy1, gz1, ...]; there may be trailing coordinates.
    grad = [float(x) for x in nums[1 : 1 + 3 * natoms]]
    if len(grad) != 3 * natoms:
        raise RuntimeError(
            f"orca.engrad did not contain {3 * natoms} gradient values "
            f"(found {len(grad)})."
        )
    return np.array(grad).reshape(natoms, 3)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def parse_args():
    p = argparse.ArgumentParser(description="ORCA MDI engine (runs the orca binary)")
    p.add_argument(
        "-mdi", required=True, help="MDI initialization string passed to MDI_Init"
    )
    p.add_argument(
        "--orca",
        required=True,
        help="Full path to the orca executable (ORCA needs its full path to "
        "find its sub-programs).",
    )
    p.add_argument(
        "--method",
        required=True,
        help="The ORCA method keyword (a functional like B3LYP, or HF, MP2, "
        "DLPNO-CCSD(T), ...).",
    )
    p.add_argument(
        "--dlpno",
        action="store_true",
        help="Evaluate the MP2 part of a double-hybrid --method with DLPNO-MP2 "
        "(adds '%%mp2 DLPNO true end'; closed shell only, since ORCA has "
        "DLPNO-MP2 gradients only for RHF).",
    )
    p.add_argument(
        "--basis",
        default=None,
        help="The orbital basis set (default def2-SVP; a 3c composite's own).",
    )
    p.add_argument(
        "--auxiliary-basis",
        default="AutoAux",
        help="Auxiliary/fitting basis, appended to the method (default AutoAux). "
        "'none' omits it.",
    )
    p.add_argument(
        "--exact-exchange-elements",
        default=None,
        help="Elements whose presence makes the engine use exact exchange "
        "(NoCOSX), e.g. 'Li Na'; 'none' for one-center jobs only. Default: the "
        "elements Na, Mg, Zn, B and P.",
    )
    p.add_argument(
        "--cosx",
        choices=["by-element", "on", "off"],
        default="by-element",
        help="The exchange scheme: 'by-element' (default) uses exact exchange "
        "(NoCOSX) for lone atoms and the --exact-exchange-elements; 'on' keeps "
        "ORCA's RIJCOSX and 'off' uses exact exchange for every structure, to "
        "give all the species of a reaction the same scheme.",
    )
    p.add_argument("--charge", type=int, default=0, help="Total charge (default 0).")
    p.add_argument(
        "--multiplicity",
        type=int,
        default=1,
        help="Spin multiplicity 2S+1 (default 1). Overridden by >ELEC_MULT.",
    )
    p.add_argument(
        "--ncores",
        type=int,
        default=1,
        help="Cores/processes for ORCA's %%pal (default 1, serial).",
    )
    p.add_argument(
        "--hessian",
        choices=["yes", "no"],
        default="no",
        help="Advertise the custom <HESSIAN command (analytic Hessian via "
        "AnFreq). Only set 'yes' for a method ORCA has an analytic Hessian for "
        "(HF, MP2, ordinary DFT) -- NOT double hybrids or (DLPNO-)CCSD(T). The "
        "default 'no' is truthful: a driver then finite-differences the forces.",
    )
    p.add_argument(
        "--scratch",
        default=None,
        help="Working directory for the ORCA runs (default: a fresh temp dir). "
        "Reused across geometries so orca.gbw persists for the SCF guess.",
    )
    p.add_argument(
        "--log-level",
        default="INFO",
        choices=["DEBUG", "INFO", "WARNING", "ERROR"],
    )
    return p.parse_args()


# The 3c composites and their own bases, as in orca_step's metadata ("composite
# methods"). A composite is its keyword alone, which fixes its basis, gCP,
# dispersion and fitting basis: with another basis on the '!' line ORCA uses that
# instead, and the result is not the composite (this script runs without
# orca_step, so the table is here too).
COMPOSITE_BASES = {
    "R2SCAN-3C": "def2-mTZVPP",
    "B97-3C": "def2-mTZVP",
    "PBEH-3C": "def2-mSVP",
    "B3LYP-3C": "def2-mSVP",
    "WB97X-3C": "vDZP",
}


def is_composite(method):
    word = str(method or "").split()[0].upper() if method else ""
    return word in COMPOSITE_BASES


def engine_basis(method, basis):
    """The basis words for ``method``: none for a 3c composite (another basis than
    its own is refused), else ``basis``, by default def2-SVP."""
    if not is_composite(method):
        return basis or "def2-SVP"
    word = str(method).split()[0].upper()
    own = COMPOSITE_BASES[word]
    if basis and basis.strip().lower() != own.lower():
        raise SystemExit(
            f"{word} is a composite method with its own basis, {own}; with "
            f"{basis} it would not be {word}."
        )
    return ""


def tcp_nodelay():
    """Set TCP_NODELAY on this process's connected TCP sockets: the engine's
    connection to the SEAMM driver.

    MDI writes each message as a header and then a body, and sets no TCP_NODELAY,
    so the body waits until the header is acknowledged, which the driver delays by
    up to ~40 ms (Nagle's algorithm and delayed ACKs): on Linux a command and its
    reply cost ~82 ms (ARC Owl, 2026-12-21). The driver (seamm_mdi) sets it on its
    end; this sets it on the engine's. Kept self-contained, since engines may run in
    environments without seamm_mdi. Off if SEAMM_MDI_NODELAY is 0, no, false or
    off. Returns the number of sockets set.
    """
    import socket
    import stat

    value = os.environ.get("SEAMM_MDI_NODELAY", "1").strip().lower()
    if value in ("0", "no", "false", "off"):
        return 0
    fd_dir = "/proc/self/fd" if os.path.isdir("/proc/self/fd") else "/dev/fd"
    try:
        fds = [int(name) for name in os.listdir(fd_dir) if name.isdigit()]
    except OSError:
        return 0
    n = 0
    for fd in fds:
        try:
            if not stat.S_ISSOCK(os.fstat(fd).st_mode):
                continue
            s = socket.socket(fileno=fd)
        except OSError:
            continue
        try:
            if (
                s.family in (socket.AF_INET, socket.AF_INET6)
                and s.type == socket.SOCK_STREAM
            ):
                s.getpeername()  # connected sockets only
                s.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
                n += 1
        except OSError:
            pass
        finally:
            s.detach()  # leave the descriptor open
    return n


def main():
    args = parse_args()
    logging.basicConfig(
        level=getattr(logging, args.log_level),
        format="%(levelname)s: %(message)s",
        stream=sys.stdout,
    )

    try:
        import mdi
    except ImportError:
        logger.error("mdi not found. conda install -c conda-forge pymdi")
        sys.exit(1)

    method = args.method
    args.basis = engine_basis(method, args.basis)
    # A composite has its own fitting basis
    aux = "none" if is_composite(method) else args.auxiliary_basis
    if aux and aux.lower() != "none":
        method = f"{method} {aux}"

    workdir = (
        Path(args.scratch)
        if args.scratch
        else Path(tempfile.mkdtemp(prefix="orca_mdi_"))
    )
    workdir.mkdir(parents=True, exist_ok=True)
    logger.debug(f"ORCA MDI engine work dir: {workdir}")

    mdi.MDI_Init(args.mdi)
    comm = mdi.MDI_Accept_Communicator()
    n = tcp_nodelay()
    logger.debug(f"TCP_NODELAY on {n} socket(s)")
    mdi.MDI_Register_node("@DEFAULT")
    # <HESSIAN is advertised only when ORCA can compute an analytic Hessian for
    # this method, so a driver's capability check is truthful: it uses the
    # analytic Hessian if offered, else finite-differences the forces.
    hessian_capable = args.hessian == "yes"
    commands = [
        "<NATOMS",
        ">NATOMS",
        "<NAME",
        ">ELEMENTS",
        ">COORDS",
        ">TOTCHARGE",
        ">ELEC_MULT",
        "SCF",
        "<ENERGY",
        "<FORCES",
        "<FINGERPRINT_LENGTH",
        "<FINGERPRINT",
        "<SPIN",
        "SAVE_GUESS",
        "RESTORE_GUESS",
        "TIGHT_SCF",
        "NORMAL_SCF",
        "EXIT",
    ]
    if hessian_capable:
        commands.insert(commands.index("<FORCES") + 1, "<HESSIAN")
    for _cmd in commands:
        mdi.MDI_Register_command("@DEFAULT", _cmd)

    natoms = None
    atomic_numbers = None
    coords_bohr = None
    charge = args.charge
    multiplicity = args.multiplicity
    have_elements = False
    have_coords = False
    recompute = True
    energy = None
    gradient = None
    hessian = None
    # The fingerprints of the last energy/gradient and Hessian runs
    records = {"energy": None, "hessian": None}
    # <S**2> and S(S+1) of the last energy/gradient (NaN for closed-shell RKS)
    spin = [float("nan"), float("nan")]
    # TIGHT_SCF: VeryTightSCF and exact exchange for every run, until NORMAL_SCF
    tight = [False]

    def run_method_and_cosx():
        """The method words and exchange scheme of the next run."""
        if tight[0]:
            return tight_method_words(method), "off"
        return method, args.cosx

    def run_calculation():
        """Write the ORCA input for the current geometry, run the orca binary
        (autostarting from any orca.gbw already in the work dir), and parse the
        energy and gradient."""
        nonlocal energy, gradient
        if args.dlpno and multiplicity != 1:
            raise RuntimeError(
                f"DLPNO {args.method} needs a closed-shell system (ORCA has "
                f"DLPNO-MP2 gradients only for RHF), not multiplicity {multiplicity}."
            )
        symbols = [_Z_TO_SYMBOL[int(z)] for z in atomic_numbers]
        coords_ang = coords_bohr.reshape(natoms, 3) * ANG_PER_BOHR
        basis, basis_block = basis_keyword_and_block(
            args.basis, atomic_numbers, workdir
        )
        blocks = "\n".join(
            b for b in (basis_block, "%mp2 DLPNO true end" if args.dlpno else "") if b
        )
        words, cosx = run_method_and_cosx()
        text = orca_input(
            exchange_method(words, symbols, cosx, args.exact_exchange_elements),
            basis,
            charge,
            multiplicity,
            symbols,
            coords_ang,
            args.ncores,
            blocks=blocks,
        )
        stale = clean_workdir(workdir)
        if stale:
            logger.debug(f"removed the previous run's files: {', '.join(stale)}")
        (workdir / "orca.inp").write_text(text)
        t0 = time.perf_counter()
        with (workdir / "orca.out").open("w") as out:
            result = subprocess.run(
                [args.orca, "orca.inp"],
                cwd=workdir,
                stdout=out,
                stderr=subprocess.STDOUT,
            )
        elapsed = time.perf_counter() - t0
        if result.returncode != 0:
            raise RuntimeError(
                f"orca exited with code {result.returncode}; see {workdir}/orca.out"
            )
        out_text = (workdir / "orca.out").read_text()
        energy = parse_energy(out_text)
        if energy is None:
            raise RuntimeError(f"Could not parse an energy from {workdir}/orca.out")
        gradient = parse_engrad((workdir / "orca.engrad").read_text(), natoms)
        spin[:] = parse_spin(out_text)
        records["energy"] = calculation_record(
            workdir, text, atomic_numbers, coords_ang
        )
        logger.debug(f"orca run: E = {energy:.8f} Ha in {elapsed:.2f} s")

    def run_hessian():
        """Compute the analytic Hessian for the current geometry (``! AnFreq``)
        and parse orca.hess. Separate from run_calculation because it is much
        more expensive; the result is cached until the geometry changes."""
        nonlocal hessian
        symbols = [_Z_TO_SYMBOL[int(z)] for z in atomic_numbers]
        coords_ang = coords_bohr.reshape(natoms, 3) * ANG_PER_BOHR
        basis, basis_block = basis_keyword_and_block(
            args.basis, atomic_numbers, workdir
        )
        words, cosx = run_method_and_cosx()
        text = orca_hessian_input(
            exchange_method(words, symbols, cosx, args.exact_exchange_elements),
            basis,
            charge,
            multiplicity,
            symbols,
            coords_ang,
            args.ncores,
            blocks=basis_block,
        )
        stale = clean_workdir(workdir)
        if stale:
            logger.debug(f"removed the previous run's files: {', '.join(stale)}")
        (workdir / "orca.inp").write_text(text)
        t0 = time.perf_counter()
        with (workdir / "orca.out").open("w") as out:
            result = subprocess.run(
                [args.orca, "orca.inp"],
                cwd=workdir,
                stdout=out,
                stderr=subprocess.STDOUT,
            )
        elapsed = time.perf_counter() - t0
        if result.returncode != 0:
            raise RuntimeError(
                f"orca (AnFreq) exited with code {result.returncode}; see "
                f"{workdir}/orca.out"
            )
        hessian = parse_hessian((workdir / "orca.hess").read_text(), natoms)
        records["hessian"] = calculation_record(
            workdir, text, atomic_numbers, coords_ang
        )
        logger.debug(f"orca Hessian: {3 * natoms}x{3 * natoms} in {elapsed:.2f} s")

    logger.debug("Entering MDI event loop ...")
    while True:
        command = mdi.MDI_Recv_Command(comm)
        logger.debug(f"command: {command!r}")

        if command == "<NATOMS":
            mdi.MDI_Send(natoms, 1, mdi.MDI_INT, comm)
        elif command == ">NATOMS":
            raw = mdi.MDI_Recv(1, mdi.MDI_INT, comm)
            natoms = int(np.asarray(raw).flat[0])
            atomic_numbers = np.zeros(natoms, dtype=int)
            coords_bohr = np.zeros(3 * natoms)
        elif command == "<NAME":
            mdi.MDI_Send("ORCA", mdi.MDI_NAME_LENGTH, mdi.MDI_CHAR, comm)
        elif command == ">ELEMENTS":
            raw = mdi.MDI_Recv(natoms, mdi.MDI_INT, comm)
            atomic_numbers[:] = np.asarray(raw)
            have_elements = True
            recompute = True
            hessian = None
        elif command == ">COORDS":
            raw = mdi.MDI_Recv(3 * natoms, mdi.MDI_DOUBLE, comm)
            coords_bohr[:] = np.asarray(raw)
            have_coords = True
            recompute = True
            hessian = None
        elif command == ">TOTCHARGE":
            raw = mdi.MDI_Recv(1, mdi.MDI_DOUBLE, comm)
            charge = int(round(float(np.asarray(raw).flat[0])))
            recompute = True
            hessian = None
        elif command == ">ELEC_MULT":
            raw = mdi.MDI_Recv(1, mdi.MDI_INT, comm)
            multiplicity = int(np.asarray(raw).flat[0])
            recompute = True
            hessian = None
        elif command in ("SCF", "<ENERGY", "<FORCES"):
            if recompute:
                if not (have_elements and have_coords):
                    raise RuntimeError(
                        f"{command} requested before >ELEMENTS and >COORDS were "
                        "received."
                    )
                run_calculation()
                recompute = False
            if command == "<ENERGY":
                mdi.MDI_Send(energy, 1, mdi.MDI_DOUBLE, comm)
            elif command == "<FORCES":
                forces = (-gradient).ravel()  # force = -dE/dx, in hartree/bohr
                mdi.MDI_Send(forces, 3 * natoms, mdi.MDI_DOUBLE, comm)
        elif command == "<HESSIAN":
            # The analytic Cartesian Hessian (hartree/bohr^2), 3N x 3N row-major.
            # Custom command, advertised only when hessian_capable; a compliant
            # driver introspects @COMMANDS and uses it when present, else
            # finite-differences <FORCES itself.
            if not hessian_capable:
                raise RuntimeError(
                    "<HESSIAN received but this engine has no analytic Hessian "
                    "for the method (it was not advertised); the driver should "
                    "finite-difference the forces instead."
                )
            if not (have_elements and have_coords):
                raise RuntimeError(
                    "<HESSIAN requested before >ELEMENTS and >COORDS were received."
                )
            if hessian is None:
                run_hessian()
            mdi.MDI_Send(
                np.asarray(hessian).ravel(),
                9 * natoms * natoms,
                mdi.MDI_DOUBLE,
                comm,
            )
        elif command == "<SPIN":
            # <S**2> and S(S+1) of the energy/gradient at the current geometry,
            # computing it first if needed, as for <ENERGY. Custom command.
            if recompute:
                if not (have_elements and have_coords):
                    raise RuntimeError(
                        "<SPIN requested before >ELEMENTS and >COORDS were received."
                    )
                run_calculation()
                recompute = False
            mdi.MDI_Send(np.asarray(spin, dtype=float), 2, mdi.MDI_DOUBLE, comm)
        elif command in ("<FINGERPRINT_LENGTH", "<FINGERPRINT"):
            # The fingerprints of the settings of the last calculations, as JSON:
            # {"energy": record, "hessian": record}, each None until computed
            # (see orca_step.fingerprint). Ask for the length first, then the
            # text, which is that many characters.
            text = json.dumps(records, sort_keys=True)
            if command == "<FINGERPRINT_LENGTH":
                mdi.MDI_Send(len(text), 1, mdi.MDI_INT, comm)
            else:
                mdi.MDI_Send(text, len(text), mdi.MDI_CHAR, comm)
        elif command == "SAVE_GUESS":
            # Keep the orbitals of the last SCF as the reference guess. Custom.
            gbw = workdir / "orca.gbw"
            if not gbw.exists():
                raise RuntimeError(
                    "SAVE_GUESS before any SCF: there are no orbitals to save."
                )
            shutil.copyfile(gbw, workdir / REFERENCE_GUESS)
        elif command == "RESTORE_GUESS":
            # The next SCF starts from the saved reference orbitals. Custom.
            reference = workdir / REFERENCE_GUESS
            if not reference.exists():
                raise RuntimeError("RESTORE_GUESS before SAVE_GUESS.")
            shutil.copyfile(reference, workdir / "orca.gbw")
        elif command in ("TIGHT_SCF", "NORMAL_SCF"):
            # VeryTightSCF and exact exchange for the following runs, or back to
            # the engine's own settings. Custom.
            if tight[0] != (command == "TIGHT_SCF"):
                tight[0] = command == "TIGHT_SCF"
                recompute = True
                hessian = None
        elif command == "EXIT":
            logger.debug("EXIT -- shutting down.")
            break
        else:
            logger.warning(f"unrecognised command {command!r}")

    logger.debug("Done.")


if __name__ == "__main__":
    main()
