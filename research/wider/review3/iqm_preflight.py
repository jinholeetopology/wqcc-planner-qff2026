"""Read-only configuration check for the IQM Resonance calibration-block experiment.

From wqcc-planner:
    .venv-iqm/bin/python research/wider/review3/iqm_preflight.py
    .venv-iqm/bin/python research/wider/review3/iqm_preflight.py --connect
    .venv-iqm/bin/python research/wider/review3/iqm_preflight.py --connect --backend garnet

Add --calibration-set-id UUID to request a specific calibration set. Add
--export-architecture FILE to write the public topology and native operation
loci to a new JSON file for a named backend. Existing files are preserved.

The default inspects configuration offline. --connect uses the official iqm-client
SDK's IQMClient.from_url(...).get_dynamic_quantum_architecture() to read metadata.
There are no circuit jobs, reservations, or shots. A successful probe establishes
metadata access only. The SDK with the from_url API is optional for offline use.

The project .env accepts literal KEY=value assignments, optionally quoted.
Exported variables override the file. Supply IQM_TOKEN, optionally set
IQM_QUANTUM_COMPUTER to a server-issued backend ID/alias (e.g. garnet or
garnet:mock), and use https://resonance.iqm.tech/ for IQM_SERVER_URL.
A blank URL selects that official public endpoint; a blank backend selects
the sole available machine or returns the SDK's available aliases. --backend
overrides the file and environment for this invocation. Match alias case exactly.
IQM_RUN_CREDIT_LIMIT is a project setting and is unused. On success the output
includes calibrated qubit count and calibration-set UUID. On failure it includes
only a sanitized error class and, if exposed by the SDK, HTTP status information.

Sources:
https://docs.iqm.tech/iqm-client/api/iqm.iqm_client.iqm_client.IQMClient.html
https://docs.iqm.tech/4.7/iqm-client/api/iqm.qiskit_iqm.iqm_provider.IQMProvider.html
"""

import argparse
import contextlib
from datetime import datetime, timezone
from importlib import metadata
import json
import logging
import os
from pathlib import Path
import re
from unittest.mock import patch
from uuid import UUID


DEFAULT_ENV = Path(__file__).resolve().parents[3] / ".env"
RESONANCE_URL = "https://resonance.iqm.tech/"
KEYS = ("IQM_TOKEN", "IQM_SERVER_URL", "IQM_QUANTUM_COMPUTER")
ALIAS = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:-]{0,63}")
ALIASES_PREFIX = "Quantum computer not selected. Available quantum computers are: "


def configuration(path):
    values = {}
    if path.is_file():
        for line in path.read_text(encoding="utf-8-sig").splitlines():
            key, sep, value = line.strip().removeprefix("export ").partition("=")
            if sep and key.strip() in KEYS:
                value = value.strip()
                if value[:1] in ('"', "'"):
                    match = re.fullmatch(r"""(["'])(.*?)\1(?:\s+#.*)?""", value)
                    if match is None:
                        raise ValueError("invalid quoted field")
                    value = match[2]
                else:
                    value = re.split(r"\s+#", value, maxsplit=1)[0].strip()
                values[key.strip()] = value
    return [os.environ.get(key, values.get(key, "")).strip() for key in KEYS]


def metadata_error(error, token):
    """Only display structured fields or grammar-checked aliases from the SDK."""
    error_name = type(error).__name__
    details = {"error_class": error_name if re.fullmatch(r"[A-Za-z][A-Za-z0-9_]{0,60}", error_name) else "Error"}
    if error_name == "ClientConfigurationError" and len(error.args) == 1:
        message = error.args[0]
        if isinstance(message, str) and message.startswith(ALIASES_PREFIX):
            names = message[len(ALIASES_PREFIX):].split(", ")
            if all(ALIAS.fullmatch(a) and token not in a for a in names):
                return "select_backend", {**details, "available_backends": names}
    response = getattr(error, "response", None)
    code = getattr(response, "status_code", None)
    if isinstance(code, int) and 100 <= code <= 599:
        details["http_status"] = code
    else:
        # IQM commonly strips the response and raises a typed service error.
        # Distinguish the SDK's class-to-status mapping from an observed HTTP code.
        try:
            from exa.common.errors.iqm_error import IQMError
            from iqm.station_control.interface.errors import map_from_error_to_status_code
        except ImportError:
            pass
        else:
            if isinstance(error, IQMError):
                details["sdk_mapped_status"] = int(map_from_error_to_status_code(error))
    return "metadata_probe_failed", details


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--env-file", type=Path, default=DEFAULT_ENV)
    parser.add_argument("--connect", action="store_true", help="read architecture metadata via IQM SDK")
    parser.add_argument("--backend", help="use this case-sensitive IQM backend alias for this invocation")
    parser.add_argument("--calibration-set-id", type=UUID, help="read this calibration rather than the current default")
    parser.add_argument("--export-architecture", type=Path, help="write public architecture metadata to a new file")
    args = parser.parse_args()
    if (args.export_architecture or args.calibration_set_id) and not args.connect:
        parser.error("architecture options require --connect")
    report = {"mode": "metadata" if args.connect else "offline", "jobs": 0, "shots": 0}
    try:
        token, url, backend = configuration(args.env_file)
        if args.backend is not None:
            backend = args.backend
    except (OSError, ValueError):
        print(json.dumps({**report, "status": "unreadable_configuration"}))
        return 2

    try:
        report["iqm_client"] = metadata.version("iqm-client")
    except metadata.PackageNotFoundError:
        report["iqm_client"] = "missing"
    valid_url = url.casefold() in ("", RESONANCE_URL, RESONANCE_URL.rstrip("/"))
    valid_backend = not backend or bool(ALIAS.fullmatch(backend))
    report.update(token="present" if token else "missing",
                  server=("official_public_default" if not url else "official_public") if valid_url else "unrecognized",
                  backend=("specified" if backend else "server_default") if valid_backend else "invalid")
    status = "configuration_incomplete"
    result = 2
    if args.export_architecture and not backend:
        parser.error("export requires an explicit backend alias")
    if token and valid_url and valid_backend:
        if not args.connect:
            status, result = "configuration_ok_offline", 0
        elif report["iqm_client"] == "missing":
            status = "install_iqm_client_for_metadata_probe"
        else:
            # The SDK can include request details in diagnostics. Emit fixed status codes only.
            logging.disable(logging.CRITICAL)
            try:
                with open(os.devnull, "w") as sink, contextlib.redirect_stderr(sink), contextlib.redirect_stdout(sink):
                    from iqm.iqm_client import IQMClient

                    with patch.dict(os.environ, {"IQM_TOKEN": token, "IQM_TOKENS_FILE": ""}):
                        os.environ.pop("IQM_QUANTUM_COMPUTER", None)
                        client = IQMClient.from_url(RESONANCE_URL, quantum_computer=backend or None)
                        try:
                            architecture = client.get_dynamic_quantum_architecture(args.calibration_set_id)
                            if args.calibration_set_id and architecture.calibration_set_id != args.calibration_set_id:
                                raise ValueError("calibration mismatch")
                            report["calibrated_qubits"] = len(architecture.qubits)
                            report["calibration_set_id"] = str(UUID(str(architecture.calibration_set_id)))
                            if backend and token not in backend:
                                report["backend_alias"] = backend
                            if args.export_architecture:
                                snapshot = {
                                    "backend": backend,
                                    "retrieved_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                                    "calibration_set_id": report["calibration_set_id"],
                                    "qubits": architecture.qubits,
                                    "operations": {name: gate.loci for name, gate in sorted(architecture.gates.items())},
                                }
                                encoded = json.dumps(snapshot, indent=2) + "\n"
                                if token in encoded:
                                    raise ValueError("unexpected credential in metadata")
                                with args.export_architecture.open("x", encoding="utf-8") as output:
                                    output.write(encoded)
                        finally:
                            client.close()
                status, result = "architecture_read", 0
            except (ImportError, AttributeError):
                status = "incompatible_iqm_client"
            except Exception as error:
                status, fields = metadata_error(error, token)
                report.update(fields)
    print(json.dumps({**report, "status": status}))
    return result


if __name__ == "__main__":
    raise SystemExit(main())
