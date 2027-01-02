"""Fail-closed comparison of the SAME frozen 6N X and the real Jv(X).

Five Schur variants have a native 4N inverse available. The sixth (PCD)
failed its 4N linear solve and is explicitly marked unavailable rather than
quietly substituting another preconditioner. This is NOT a convergence gate.

Producer contracts: the single ``FPHYS_JFNK_V52`` record emitted by
``steady_incompressible_solver.h`` (exact field order, doubles in C++
scientific ``setprecision(12)`` form, free-text ``reason=`` tail from
``global_physical_newton_v52.h``), the exact
``COUPLED_MATRIX_FINGERPRINT_V40`` record from
``apps/production_solver/main.cpp`` preceding it, and the exact audit JSON
emitted by ``scripts/audit_v52_six_schur.py`` (schema /2; regenerate old
/1 reports from the original capture and execution evidence). Anything else -- duplicate
fields resolved last-wins, missing/reordered/extra fields, coerced numbers
(``033``, ``+33``, ``3_3``, underflow ``1e-999``), a missing fingerprint
field credited as identical because ``None == None``, an acceptance flag
contradicting its reason/merit/alpha, symlinked or aliased evidence --
fails closed instead of being reinterpreted or credited.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import stat
import sys
from pathlib import Path

NAMES = ("block_local", "lsc", "bfbt", "simple", "simplec")
# Producer order of the 4N audit methods (SCHUR_MODELS).
_METHODS_4N = ("pcd", *NAMES)
_CELLS = 152
_ROWS = 4 * _CELLS
_MAX_FILE_BYTES = 64 * 1024 * 1024
_MAX_PATH_CHARS = 4096
_UINT64_MAX = 2**64 - 1
_RECORD_MARKER = "FPHYS_JFNK_V52"
_FINGERPRINT_MARKER = "COUPLED_MATRIX_FINGERPRINT_V40"

# Exact producer field order (steady_incompressible_solver.h).
_FIELDS = (
    "iteration",
    "step",
    "linear_true_relative",
    "arnoldi_relative",
    "jv_linearity",
    "central_jv",
    "merit_before",
    "merit_after",
    "alpha",
    "evaluations",
    "rejected",
    "private_accepted",
    "v57_true_krylov_checks",
    "v57_krylov_consistent",
    "v57_max_arnoldi_gap",
    "v57_max_nonadditivity",
    "v57_hybrid_jv_calls",
    "v57_hybrid_convection_gap",
    "v57_hybrid_nonsmooth_faces",
    "v57_hybrid_consistent",
    "v58_generalized_sou",
    "jv_step",
    "v54_frozen_amat",
    "v54_jacobian_evaluations",
    "v54_centered_columns",
    "v54_one_sided_columns",
    "v54_basis_audits",
    "v54_fidelity",
    "v54_halving",
    "v54_sided_nonsmooth",
    "v54_fidelity_blocks",
    "v54_sided_blocks",
    "v54_flux_sign_flips",
    "v54_flux_asymmetry",
    "v54_fidelity_ok",
    "v61_richardson",
    "v61_column_gate_ok",
    "v61_columns_extrapolated",
    "v61_columns_rejected",
    "v61_worst_column",
    "v61_sided",
    "v61_halving",
    "v62_anchor",
    "v62_anchor_guard",
    "v62_anchor_shift",
    "v62_anchor_physical_shift",
    "v63_sparse_ready",
    "v63_sparse_trusted",
    "v63_colors",
    "v63_nnz",
    "v63_evaluations",
    "v63_rejected_columns",
    "v63_stencil_leak",
    "v63_max_sided",
    "v63_true_fidelity",
    "v63_true_halving",
    "v53_global_block",
    "v53_probes",
    "v53_transport_nnz",
    "v53_locality_error",
    "sst_2x2_ready",
    "native_schur_ready",
    "frozen_prestep",
    "common_state_fingerprint",
    "selected_schur",
    "production_committed",
    "qualified",
    "reason",
)
_FLAG_FIELDS = frozenset(
    {
        "central_jv",
        "private_accepted",
        "v57_krylov_consistent",
        "v57_hybrid_consistent",
        "v58_generalized_sou",
        "v54_frozen_amat",
        "v54_fidelity_ok",
        "v61_richardson",
        "v61_column_gate_ok",
        "v62_anchor",
        "v62_anchor_guard",
        "v63_sparse_ready",
        "v63_sparse_trusted",
        "v53_global_block",
        "sst_2x2_ready",
        "native_schur_ready",
        "frozen_prestep",
        "production_committed",
        "qualified",
    }
)
_INT_FIELDS = frozenset(
    {
        "iteration",
        "step",
        "evaluations",
        "rejected",
        "v57_true_krylov_checks",
        "v57_hybrid_jv_calls",
        "v57_hybrid_nonsmooth_faces",
        "v54_jacobian_evaluations",
        "v54_centered_columns",
        "v54_one_sided_columns",
        "v54_basis_audits",
        "v54_flux_sign_flips",
        "v61_columns_extrapolated",
        "v61_columns_rejected",
        "v61_worst_column",
        "v63_colors",
        "v63_nnz",
        "v63_evaluations",
        "v63_rejected_columns",
        "v53_probes",
        "v53_transport_nnz",
        "common_state_fingerprint",
    }
)
_BLOCK_FIELDS = frozenset({"v54_fidelity_blocks", "v54_sided_blocks"})
_SCI_FIELDS = (
    frozenset(_FIELDS)
    - _FLAG_FIELDS
    - _INT_FIELDS
    - _BLOCK_FIELDS
    - {"selected_schur", "reason"}
)

# Exact producer reasons (global_physical_newton_v52.h).
_ACCEPTED_REASON = "fresh physical merit contracted (private state)"
_REASONS = frozenset(
    {
        _ACCEPTED_REASON,
        "SST 2x2 probe singular or nonfinite: no silent fallback",
        "zero algebraic residual (physical gates not certified)",
        "V63 sparse physical Jacobian: nonlocal or nonsmooth dependencies",
        "V62 active-set anchor changes physical residual beyond unchanged guard",
        "V61/V62 frozen Jacobian has ambiguous or unresolved physical columns",
        "V61 three-scale freshly reassembled momentum/RC/SST additivity failed",
        "V60 freshly reassembled blocks/RC/convection fail Krylov additivity",
        "V57 active-set convection differs from freshly reassembled FV derivative",
        "V57 true residual / Arnoldi mismatch at an intermediate Krylov direction",
        "V54 physical derivative fidelity failed for at least one Krylov direction",
        "V54 frozen Amat fails independent Fphys Krylov basis fidelity",
        "V54 final Newton direction disagrees with independent Fphys derivative",
        "nonadditive matrix-free Jv reconstruction: false Arnoldi contraction",
        "unqualified true Jv-Krylov residual",
        "no candidate satisfies original physical merit decrease",
    }
)

_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
# C++ std::scientific with setprecision(12): one digit, point, twelve
# decimals, signed exponent of at least two digits. No sign (every double
# in this record is non-negative), no inf/nan (handled separately).
_SCIENTIFIC = re.compile(r"[0-9]\.[0-9]{12}e[+-][0-9]{2,}")
_HEX16 = re.compile(r"[0-9a-f]{16}")


def _integer(token: str, field: str) -> int:
    limit = 20 if field == "common_state_fingerprint" else 19
    if len(token) > limit or _INTEGER.fullmatch(token) is None:
        raise ValueError(f"invalid integer evidence: {field}")
    return int(token)


def _scientific(token: str, field: str, *, allow_inf: bool = False) -> float:
    if allow_inf and token == "inf":
        return math.inf
    if _SCIENTIFIC.fullmatch(token) is None:
        raise ValueError(f"invalid numeric evidence: {field}")
    value = float(token)
    mantissa = token.split("e", 1)[0]
    if not math.isfinite(value) or (
        value == 0.0 and any(char in "123456789" for char in mantissa)
    ):
        raise ValueError(f"invalid numeric evidence: {field}")
    return value


def _blocks(token: str, field: str) -> None:
    if not (token.startswith("(") and token.endswith(")")):
        raise ValueError(f"invalid block evidence: {field}")
    parts = token[1:-1].split(",")
    if len(parts) != 6:
        raise ValueError(f"invalid block evidence: {field}")
    for part in parts:
        _scientific(part, field)


def _parse_record(line: str, name: str) -> dict[str, str]:
    tokens = line.split(" ")
    if len(tokens) < len(_FIELDS) + 1 or tokens[0] != _RECORD_MARKER:
        raise ValueError(f"incomplete {_RECORD_MARKER} evidence for {name}")
    fields: dict[str, str] = {}
    for token, key in zip(tokens[1 : len(_FIELDS)], _FIELDS[:-1], strict=True):
        found, separator, value = token.partition("=")
        if separator != "=" or found != key or not value or "=" in value:
            raise ValueError(f"malformed {_RECORD_MARKER} evidence for {name}")
        fields[key] = value
    tail = tokens[len(_FIELDS) :]
    if not tail[0].startswith("reason=") or any("=" in part for part in tail[1:]):
        raise ValueError(f"malformed {_RECORD_MARKER} evidence for {name}")
    fields["reason"] = " ".join([tail[0][len("reason=") :], *tail[1:]])
    return fields


def _parse_fingerprint(line: str, name: str) -> tuple[str, str, str, int]:
    keys = ("A", "b", "x0", "rows", "nnz", "fnv64_not_sha256", "physical_converged")
    tokens = line.split(" ")
    if len(tokens) != len(keys) + 1 or tokens[0] != _FINGERPRINT_MARKER:
        raise ValueError(f"incomplete {_FINGERPRINT_MARKER} evidence for {name}")
    fields: dict[str, str] = {}
    for token, key in zip(tokens[1:], keys, strict=True):
        found, separator, value = token.partition("=")
        if separator != "=" or found != key or not value or "=" in value:
            raise ValueError(f"malformed {_FINGERPRINT_MARKER} evidence for {name}")
        fields[key] = value
    for key in ("A", "b", "x0"):
        if _HEX16.fullmatch(fields[key]) is None:
            raise ValueError(f"invalid fingerprint evidence for {name}: {key}")
    if (
        _integer(fields["rows"], "rows") != _ROWS
        or fields["fnv64_not_sha256"] != "1"
        or fields["physical_converged"] != "0"
    ):
        raise ValueError(f"incoherent {_FINGERPRINT_MARKER} evidence for {name}")
    return (fields["A"], fields["b"], fields["x0"], _integer(fields["nnz"], "nnz"))


def _evidence_lines(log: object, name: str) -> tuple[str, str]:
    if type(log) is not str:
        raise ValueError(f"log for {name} must be text")
    if "\x00" in log or "\r" in log:
        raise ValueError(f"log for {name} contains NUL or CR bytes")
    records: list[tuple[int, str]] = []
    fingerprints: list[tuple[int, str]] = []
    for index, line in enumerate(log.split("\n")):
        if _RECORD_MARKER in line:
            if not line.startswith(_RECORD_MARKER + " "):
                raise ValueError(f"malformed {_RECORD_MARKER} evidence for {name}")
            records.append((index, line))
        if _FINGERPRINT_MARKER in line:
            if not line.startswith(_FINGERPRINT_MARKER + " "):
                raise ValueError(f"malformed {_FINGERPRINT_MARKER} evidence for {name}")
            fingerprints.append((index, line))
    if len(records) != 1 or len(fingerprints) != 1:
        raise ValueError(f"incomplete or duplicate physical JFNK evidence for {name}")
    if fingerprints[0][0] > records[0][0]:
        raise ValueError(f"fingerprint does not precede JFNK record for {name}")
    return records[0][1], fingerprints[0][1]


def _validate_audit_4n(audit_4n: object) -> None:
    if type(audit_4n) is not dict:
        raise ValueError("missing verified common 4N A,b,x0 capture")
    expected = {
        "schema",
        "n_cells",
        "same_physical_HDF5",
        "all_six_same_original_4N_A_b_x0_SHA256",
        "all_six_same_original_4N_A_b_x0_FNV64",
        "matrices_are_6N_Jacobian",
        "globalized_6N_preconditioners_compared",
        "physically_qualified",
        "status",
        "methods",
    }
    if set(audit_4n) != expected:
        raise ValueError("missing verified common 4N A,b,x0 capture")
    if (
        audit_4n["schema"] != "CFDX-V52-SIX-SCHUR-COMMON-4N-AUDIT/2"
        or audit_4n["status"] != "COMPARABLE_4N_ONLY"
        or audit_4n["same_physical_HDF5"] is not True
        or audit_4n["all_six_same_original_4N_A_b_x0_SHA256"] is not True
        or audit_4n["all_six_same_original_4N_A_b_x0_FNV64"] is not True
        or audit_4n["matrices_are_6N_Jacobian"] is not False
        or audit_4n["globalized_6N_preconditioners_compared"] is not False
        or audit_4n["physically_qualified"] is not False
        or type(audit_4n["n_cells"]) is not int
        or audit_4n["n_cells"] != _CELLS
    ):
        raise ValueError("missing verified common 4N A,b,x0 capture")
    methods = audit_4n["methods"]
    row_keys = {
        "schur",
        "execution",
        "first_blocker",
        "wall_seconds",
        "last_4n_true_relative",
        "4n_linear_iterations",
        "4n_linear_solver_converged",
        "nonlinear_convergence_reported",
        "nonlinear_converged",
        "6n_jfnk_preconditioner_qualified",
    }
    if (
        not isinstance(methods, list)
        or len(methods) != len(_METHODS_4N)
        or any(
            not isinstance(row, dict)
            or set(row) != row_keys
            or row["schur"] != method
            or row["6n_jfnk_preconditioner_qualified"] is not False
            or type(row["nonlinear_convergence_reported"]) is not bool
            or type(row["nonlinear_converged"]) is not bool
            or (
                row["nonlinear_converged"]
                and (
                    not row["nonlinear_convergence_reported"]
                    or row["execution"] != "EXIT_ZERO"
                )
            )
            for row, method in zip(methods, _METHODS_4N, strict=True)
        )
    ):
        raise ValueError("missing verified common 4N A,b,x0 capture")


def audit_logs(logs: dict[str, str], audit_4n: dict) -> dict:
    _validate_audit_4n(audit_4n)
    if not isinstance(logs, dict) or set(logs) != set(NAMES):
        raise ValueError("five native 4N Schur logs required, PCD 4N is unavailable")
    entries = []
    iterations = set()
    for name in NAMES:
        record_line, fingerprint_line = _evidence_lines(logs[name], name)
        parts = _parse_record(record_line, name)
        frozen = _parse_fingerprint(fingerprint_line, name)
        integers = {key: _integer(parts[key], key) for key in _INT_FIELDS}
        flags = {key: _integer(parts[key], key) for key in _FLAG_FIELDS}
        if any(value not in (0, 1) for value in flags.values()):
            raise ValueError(f"invalid flag evidence for {name}")
        numbers = {
            key: _scientific(
                parts[key],
                key,
                allow_inf=key
                in ("merit_after", "linear_true_relative", "arnoldi_relative"),
            )
            for key in _SCI_FIELDS
        }
        for key in _BLOCK_FIELDS:
            _blocks(parts[key], key)
        fingerprint = integers["common_state_fingerprint"]
        if (
            parts["selected_schur"] != name
            or flags["frozen_prestep"] != 1
            or flags["native_schur_ready"] != 1
            or flags["production_committed"] != 0
            or flags["qualified"] != 0
            or integers["step"] != 0
            or integers["iteration"] < 1
            or not 1 <= fingerprint <= _UINT64_MAX
            or parts["reason"] not in _REASONS
        ):
            raise ValueError(f"incorrect provenance or false qualification: {name}")
        relative = numbers["linear_true_relative"]
        merit = numbers["merit_before"]
        merit_after = numbers["merit_after"]
        alpha = numbers["alpha"]
        accepted = flags["private_accepted"] == 1
        # Producer acceptance (global_physical_newton_v52.h): alpha is a
        # dyadic backtrack 2^-k, k <= maximum_backtracks=9, merit_after
        # satisfies sufficient decrease, and the reason says so. Without
        # acceptance both stay at their defaults (alpha=0, merit_after=inf).
        if accepted:
            coherent = (
                parts["reason"] == _ACCEPTED_REASON
                and math.isfinite(merit_after)
                and any(alpha == 2.0**-k for k in range(10))
                and merit_after < merit
                and merit_after <= merit * (1.0 - 1e-4 * alpha) * (1.0 + 1e-9)
            )
        else:
            coherent = (
                parts["reason"] != _ACCEPTED_REASON
                and alpha == 0.0
                and merit_after == math.inf
            )
        if not coherent:
            raise ValueError(f"private acceptance contradicts producer record: {name}")
        if not (
            math.isfinite(relative)
            and math.isfinite(merit)
            and integers["evaluations"] >= 2
        ):
            raise ValueError(f"invalid nonfinite JFNK result: {name}")
        iterations.add(integers["iteration"])
        entries.append(
            {
                "schur": name,
                "initial_6N_state_fingerprint": parts["common_state_fingerprint"],
                "jv_true_linear_relative": relative,
                "physical_merit_before": merit,
                "private_trial_accepted": accepted,
                "frozen_matrix_fingerprint": frozen,
                "candidate_evaluations": integers["evaluations"],
            }
        )
    if len(iterations) != 1:
        raise ValueError("frozen prestep iteration differs across Schur methods")
    if len({e["initial_6N_state_fingerprint"] for e in entries}) != 1:
        raise ValueError("six-field initial state differs across Schur methods")
    if len({e["frozen_matrix_fingerprint"] for e in entries}) != 1:
        raise ValueError("coupled operator fingerprints differ across Schur methods")
    if (
        max(e["physical_merit_before"] for e in entries)
        - min(e["physical_merit_before"] for e in entries)
        > 1e-10
    ):
        raise ValueError("physical residual merit disagrees for identical frozen X")
    if any(
        e["private_trial_accepted"] and e["jv_true_linear_relative"] > 0.3
        for e in entries
    ):
        raise ValueError("unqualified Krylov direction accepted")
    for entry in entries:
        entry.pop("frozen_matrix_fingerprint")
    return {
        "schema": "CFDX-V52-FROZEN-COMMON-6N-JFNK/1",
        "same_initial_6N_state": True,
        "common_state_fingerprint": entries[0]["initial_6N_state_fingerprint"],
        "same_original_4N_A_b_x0": True,
        "same_matrix_free_6N_F_definition": True,
        "explicit_6N_Jacobian_matrix_captured": False,
        "PCD_6N_not_testable_due_to_4N_failure": True,
        "all_six_6N_methods_qualified": False,
        "physically_qualified": False,
        "status": "SAME_FROZEN_X_5_METHODS_NO_NEWTON_CONVERGENCE"
        if all(not e["private_trial_accepted"] for e in entries)
        else "SAME_FROZEN_X_EXPERIMENTAL_PRIVATE_STEPS",
        "methods": [{"schur": "pcd", "6n_jfnk": "UNAVAILABLE_PCD_4N_FAIL"}] + entries,
    }


def _clean_path(text: object, label: str) -> Path:
    if not isinstance(text, str) or not text or len(text) > _MAX_PATH_CHARS:
        raise ValueError(f"{label}: invalid path")
    if any(ord(char) < 32 or ord(char) == 127 for char in text):
        raise ValueError(f"{label}: invalid path")
    return Path(text)


def _read_bounded(path: Path, label: str) -> str:
    try:
        info = path.lstat()
    except OSError as exc:
        raise ValueError(f"{label}: missing or unreadable file") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode) or not info.st_size:
        raise ValueError(f"{label}: must be a regular non-symlink file")
    if info.st_size > _MAX_FILE_BYTES:
        raise ValueError(f"{label}: exceeds the {_MAX_FILE_BYTES}-byte bound")
    descriptor = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    chunks: list[bytes] = []
    total = 0
    try:
        opened = os.fstat(descriptor)
        if (
            not stat.S_ISREG(opened.st_mode)
            or opened.st_size > _MAX_FILE_BYTES
            or (opened.st_dev, opened.st_ino) != (info.st_dev, info.st_ino)
        ):
            raise ValueError(f"{label}: must be a bounded regular file")
        while True:
            chunk = os.read(descriptor, min(1024 * 1024, _MAX_FILE_BYTES + 1 - total))
            if not chunk:
                break
            total += len(chunk)
            if total > _MAX_FILE_BYTES:
                raise ValueError(f"{label}: exceeds the size bound")
            chunks.append(chunk)
    finally:
        os.close(descriptor)
    if not total:
        raise ValueError(f"{label}: missing or empty file")
    try:
        return b"".join(chunks).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{label}: not UTF-8 text") from exc


def _check_ancestors(path: Path, label: str) -> None:
    absolute = path if path.is_absolute() else Path.cwd() / path
    current = Path(absolute.anchor)
    for part in absolute.parts[1:-1]:
        current = current / part
        try:
            info = current.lstat()
        except FileNotFoundError:
            return
        except OSError as exc:
            raise ValueError(f"{label}: ancestor is not accessible") from exc
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
            raise ValueError(f"{label}: ancestor must be a real directory")


def _write_output(path: Path, inputs: list[Path], data: str) -> None:
    for input_path in inputs:
        if os.path.abspath(path) == os.path.abspath(input_path):
            raise ValueError("output must not overwrite an input file")
        if (
            os.path.lexists(path)
            and os.path.lexists(input_path)
            and os.path.samefile(path, input_path)
        ):
            raise ValueError("output must not overwrite an input file")
    if os.path.lexists(path):
        raise ValueError("output already exists; refusing to overwrite")
    _check_ancestors(path, "output")
    path.parent.mkdir(parents=True, exist_ok=True)
    _check_ancestors(path, "output")
    if os.path.lexists(path):
        raise ValueError("output already exists; refusing to overwrite")
    temporary = path.parent / f".{path.name}.tmp-{os.getpid()}"
    descriptor = os.open(
        temporary, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o644
    )
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
            stream.write(data)
            stream.flush()
            os.fsync(stream.fileno())
        os.link(temporary, path, follow_symlinks=False)
    finally:
        try:
            temporary.unlink()
        except OSError:
            pass


def _load_audit(text: str) -> dict:
    def no_duplicates(pairs):
        obj = {}
        for key, value in pairs:
            if key in obj:
                raise ValueError(f"duplicate JSON key in audit: {key}")
            obj[key] = value
        return obj

    def no_constants(value):
        raise ValueError(f"non-finite JSON constant in audit: {value}")

    try:
        parsed = json.loads(
            text, object_pairs_hook=no_duplicates, parse_constant=no_constants
        )
    except json.JSONDecodeError as exc:
        raise ValueError(f"audit is not valid JSON: {exc}") from exc
    if type(parsed) is not dict:
        raise ValueError("missing verified common 4N A,b,x0 capture")
    return parsed


class _Parser(argparse.ArgumentParser):
    def error(self, message: str) -> None:
        raise ValueError(message)


def main(argv: list[str] | tuple[str, ...] | None = None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or not all(type(item) is str for item in argv)
    ):
        print(
            "V52 frozen six-field audit failure: invalid argument list", file=sys.stderr
        )
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--directory", required=True)
    parser.add_argument("--audit-4n", required=True)
    parser.add_argument("--output", required=True)
    try:
        seen: set[str] = set()
        for token in tokens:
            name = token.split("=", 1)[0]
            if name.startswith("--"):
                if name in seen:
                    raise ValueError(f"duplicate option {name}")
                seen.add(name)
        opts = parser.parse_args(tokens)
        directory = _clean_path(opts.directory, "directory")
        audit_path = _clean_path(opts.audit_4n, "audit-4n")
        output_path = _clean_path(opts.output, "output")
        try:
            info = directory.lstat()
        except OSError as exc:
            raise ValueError("directory: missing or unreadable") from exc
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
            raise ValueError("directory: must be a real directory")
        log_paths = [directory / f"frozen_{name}.log" for name in NAMES]
        logs = {
            name: _read_bounded(path, f"log {name}")
            for name, path in zip(NAMES, log_paths, strict=True)
        }
        previous = _load_audit(_read_bounded(audit_path, "audit-4n"))
        report = audit_logs(logs, previous)
        payload = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
        _write_output(output_path, [*log_paths, audit_path], payload)
    except SystemExit as exc:  # --help
        return int(exc.code or 0)
    except (ValueError, OSError) as exc:
        print(f"V52 frozen six-field audit failure: {exc}", file=sys.stderr)
        return 2
    print(report["status"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
