"""Headless CLI using the same Application contracts as the GUI."""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
import time
from pathlib import Path

from ..application.application import Application
from ..execution import ExecutionController
from ..runner import SolverRunner
from ..tui import TuiRenderer


def _application(case: Path, dat: Path | None = None) -> Application:
    app = Application()
    app.open_project(case, with_dat=dat is not None, dat_path=dat)
    return app


def cmd_status(args: argparse.Namespace) -> int:
    app = _application(args.case, args.dat)
    print(TuiRenderer.render(app.session))
    return 0


def cmd_info(args: argparse.Namespace) -> int:
    app = _application(args.case, args.dat)
    state = app.state
    print(
        json.dumps(
            {
                "project_path": state.project.path,
                "simulation_state": state.simulation_state.value,
                "iteration": state.execution.iteration,
                "time": state.execution.time,
                "requires_restart": state.requires_restart,
            },
            indent=2,
            default=str,
            allow_nan=False,
        )
    )
    return 0


def cmd_results(args: argparse.Namespace) -> int:
    app = _application(args.case)
    state = app.open_results(args.directory)
    print(
        json.dumps(
            {
                "directory": str(args.directory),
                "frames": [
                    {
                        "stable_id": frame.stable_id,
                        "path": frame.path,
                        "sequence": frame.sequence,
                        "time": frame.time,
                        "iteration": frame.iteration,
                        "complete": frame.complete,
                        "fields": list(frame.fields),
                    }
                    for frame in state.results.frames
                ],
                "fields": list(state.results.field_names),
            },
            indent=2,
            default=str,
            allow_nan=False,
        )
    )
    return 0


def _controller(app: Application, args: argparse.Namespace) -> ExecutionController:
    command = [str(args.solver), str(args.case)]
    if args.solver_args:
        command.extend(args.solver_args)
    controller = ExecutionController(
        app.session,
        SolverRunner(command, cwd=args.case.parent),
    )
    app.attach_controller(controller)
    return controller


def _wait(controller: ExecutionController, timeout: float | None) -> int:
    if timeout is not None and (
        isinstance(timeout, bool)
        or not isinstance(timeout, (int, float))
        or not math.isfinite(timeout)
        or timeout <= 0
    ):
        raise ValueError("timeout must be a positive finite number of seconds")
    start = time.monotonic()
    while controller.runner.running:
        if timeout is not None and time.monotonic() - start > timeout:
            controller.stop()
            raise TimeoutError(f"solver exceeded timeout of {timeout:g} s")
        time.sleep(0.05)
    return 0 if controller.session.state.value == "CONVERGED" else 1


def cmd_run(args: argparse.Namespace) -> int:
    if str(args.solver) in ("", "."):
        raise ValueError("a solver executable path is required")
    app = _application(args.case, args.dat)
    controller = _controller(app, args)
    if args.dat is not None:
        controller.restart(args.dat)
    else:
        app.run()
    code = _wait(controller, args.timeout)
    print(TuiRenderer.render(app.session))
    if controller.error is not None:
        print(f"CFDX ERROR: solver exited with {controller.error.returncode}")
    return code


_TIMEOUT_RE = re.compile(r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")


def _positive_timeout(value: str) -> float:
    # float() alone would accept "1_0", " +5 ", "nan" and "inf" spellings
    # that no shell user typed as a plain duration.
    if not isinstance(value, str) or not _TIMEOUT_RE.fullmatch(value):
        raise argparse.ArgumentTypeError(
            f"timeout must be a positive finite number of seconds: {value!r}"
        )
    timeout = float(value)
    if not math.isfinite(timeout) or timeout <= 0:
        raise argparse.ArgumentTypeError(
            f"timeout must be a positive finite number of seconds: {value!r}"
        )
    return timeout


class _UniqueStoreAction(argparse.Action):
    """Store an option once; a repeated option is a usage error, not
    a silent last-wins override of the earlier value."""

    def __init__(
        self,
        option_strings,
        dest,
        default=None,
        required=False,
        help=None,
        type=None,
        metavar=None,
        choices=None,
    ):
        super().__init__(
            option_strings=option_strings,
            dest=dest,
            nargs=None,
            const=None,
            default=default,
            required=required,
            help=help,
            type=type,
            metavar=metavar,
            choices=choices,
        )

    def __call__(self, parser, namespace, values, option_string=None):
        if getattr(namespace, self.dest, None) is not None:
            raise argparse.ArgumentError(
                self, f"option {option_string} given more than once"
            )
        setattr(namespace, self.dest, values)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="cfdx", description="CFDX application CLI")
    sub = parser.add_subparsers(dest="command", required=True)

    for name, func in (("status", cmd_status), ("info", cmd_info)):
        command = sub.add_parser(name)
        command.add_argument("case", type=Path)
        command.add_argument("--dat", type=Path, action=_UniqueStoreAction)
        command.set_defaults(func=func)

    results = sub.add_parser("results")
    results.add_argument("case", type=Path)
    results.add_argument("directory", type=Path)
    results.set_defaults(func=cmd_results)

    run = sub.add_parser("run")
    run.add_argument("case", type=Path)
    run.add_argument("--solver", type=Path, required=True, action=_UniqueStoreAction)
    run.add_argument("--dat", type=Path, action=_UniqueStoreAction)
    run.add_argument("--timeout", type=_positive_timeout, action=_UniqueStoreAction)
    run.add_argument("solver_args", nargs=argparse.REMAINDER)
    run.set_defaults(func=cmd_run)
    return parser


def main(argv: list[str] | None = None) -> int:
    if argv is not None and (
        isinstance(argv, (str, bytes))
        or not isinstance(argv, (list, tuple))
        or any(not isinstance(arg, str) for arg in argv)
    ):
        print("CFDX ERROR: argv must be a list of text arguments", file=sys.stderr)
        return 2
    args = build_parser().parse_args(argv)
    try:
        return int(args.func(args))
    except (OSError, RuntimeError, TimeoutError, ValueError) as exc:
        message = str(exc).encode("utf-8", "backslashreplace").decode("utf-8")
        print(f"CFDX ERROR: {message}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
