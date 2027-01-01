"""Basic workflow topology and YAML safety checks (not a GitHub Actions emulator).

Run before a PR to catch accidental duplicate keys, duplicate N9 triggers,
missing total-validation partition gates, and missing long-test scheduling.
Requires PyYAML; authoritative GitHub execution still happens on runners.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import stat
import sys
from pathlib import Path

import yaml

MAX_WORKFLOW_BYTES = 1024 * 1024
MAX_CATALOG_BYTES = 1024 * 1024
MAX_YAML_NODES = 100_000
MAX_YAML_DEPTH = 100
_ALLOWED_YAML_TAGS = {
    "tag:yaml.org,2002:str",
    "tag:yaml.org,2002:map",
    "tag:yaml.org,2002:seq",
}


class UniqueKeysLoader(yaml.BaseLoader):
    """YAML 1.2-like scalar behavior for the GitHub `on` trigger key."""


def unique_mapping(loader: yaml.BaseLoader, node: yaml.MappingNode) -> dict:
    result = {}
    for k_node, v_node in node.value:
        key = loader.construct_object(k_node, deep=True)
        if not isinstance(key, str):
            raise ValueError(  # noqa: TRY004 - uniform fail-closed contract
                f"non-string YAML key: {key!r} at line {k_node.start_mark.line + 1}"
            )
        if key in result:
            raise ValueError(
                f"duplicate YAML key: {key!r} at line {k_node.start_mark.line + 1}"
            )
        result[key] = loader.construct_object(v_node, deep=True)
    return result


UniqueKeysLoader.add_constructor(
    yaml.resolver.BaseResolver.DEFAULT_MAPPING_TAG, unique_mapping
)


def _read_regular_file(path: Path, max_bytes: int, label: str) -> str:
    """Read a bounded regular file without following symlinks or blocking."""
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise ValueError(f"cannot read {label} {path}: {exc}") from exc
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"{label} is not a regular file: {path}")
        if info.st_size > max_bytes:
            raise ValueError(f"{label} exceeds {max_bytes} bytes: {path}")
        chunks = []
        remaining = max_bytes + 1
        while remaining > 0:
            chunk = os.read(fd, min(remaining, 65536))
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
        data = b"".join(chunks)
    except OSError as exc:
        raise ValueError(f"cannot read {label} {path}: {exc}") from exc
    finally:
        os.close(fd)
    if len(data) > max_bytes:
        raise ValueError(f"{label} exceeds {max_bytes} bytes: {path}")
    try:
        return data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{label} is not valid UTF-8: {path}") from exc


def _validate_node_tree(root: yaml.Node, path: Path) -> None:
    """Reject YAML features GitHub Actions does not honor (tags/aliases/merge)."""
    seen: set[int] = set()
    stack: list[tuple[yaml.Node, int, bool]] = [(root, 0, False)]
    count = 0
    while stack:
        node, depth, is_key = stack.pop()
        count += 1
        if count > MAX_YAML_NODES or depth > MAX_YAML_DEPTH:
            raise ValueError(f"YAML structure too large or deep: {path}")
        if id(node) in seen:
            raise ValueError(
                f"YAML aliases are not supported by GitHub Actions: {path}"
            )
        seen.add(id(node))
        if node.tag not in _ALLOWED_YAML_TAGS:
            raise ValueError(f"unsupported YAML tag {node.tag!r}: {path}")
        if is_key and isinstance(node, yaml.ScalarNode) and node.value == "<<":
            raise ValueError(f"YAML merge keys are not supported: {path}")
        if isinstance(node, yaml.MappingNode):
            for key_node, value_node in node.value:
                stack.append((key_node, depth + 1, True))
                stack.append((value_node, depth + 1, False))
        elif isinstance(node, yaml.SequenceNode):
            for item in node.value:
                stack.append((item, depth + 1, False))


def load(path: Path) -> dict:
    text = _read_regular_file(path, MAX_WORKFLOW_BYTES, "workflow")
    loader = UniqueKeysLoader(text)
    try:
        node = loader.get_single_node()
        if node is None:
            raise ValueError(f"invalid GitHub workflow structure: {path}")
        _validate_node_tree(node, path)
        result = loader.construct_document(node)
    except yaml.YAMLError as exc:
        raise ValueError(f"invalid YAML {path}: {exc}") from exc
    except RecursionError as exc:
        raise ValueError(f"YAML structure too deep: {path}") from exc
    finally:
        loader.dispose()
    if not isinstance(result, dict) or not isinstance(result.get("jobs"), dict):
        raise ValueError(f"invalid GitHub workflow structure: {path}")  # noqa: TRY004
    if not isinstance(result.get("on"), dict) or not result["on"]:
        raise ValueError(f"missing workflow event map: {path}")
    if not result["jobs"]:
        raise ValueError(f"workflow has no jobs: {path}")
    for job_id, job in result["jobs"].items():
        if not job_id or not isinstance(job, dict):
            raise ValueError(f"invalid job definition {job_id!r}: {path}")
    for event, config in result["on"].items():
        if event == "schedule":
            if (
                not isinstance(config, list)
                or not config
                or not all(isinstance(item, dict) for item in config)
            ):
                raise ValueError(f"invalid schedule trigger: {path}")
        elif not isinstance(config, dict) and config != "":
            raise ValueError(f"invalid {event!r} trigger configuration: {path}")
    return result


def _mapping(value: object, label: str) -> dict:
    if value == "":
        return {}
    if not isinstance(value, dict):
        raise ValueError(f"{label} must be a mapping")  # noqa: TRY004
    return value


def _needs(value: object, label: str) -> list[str]:
    if isinstance(value, str):
        needs = [value]
    elif isinstance(value, list):
        needs = value
    else:
        raise ValueError(f"{label} needs must be a job name or list of job names")  # noqa: TRY004
    if (
        not needs
        or not all(isinstance(item, str) and item for item in needs)
        or len(needs) != len(set(needs))
    ):
        raise ValueError(f"{label} needs must be unique non-empty job names")
    return needs


def _reject_disabled(definition: dict, label: str) -> None:
    if definition.get("continue-on-error") in ("true", True):
        raise ValueError(f"{label} must not continue on error")
    condition = definition.get("if")
    if isinstance(condition, str) and condition.strip() in ("false", "${{ false }}"):
        raise ValueError(f"{label} must not be disabled with if: false")


def _runs_qualification(steps: list, verb: str) -> bool:
    command = re.compile(
        r'^(?:python3?|"?\$VENV_DIR/bin/python"?|[\w./-]*python3?)'
        rf"\s+scripts/ci/qualification\.py\s+{verb}(?:\s|\\|$)"
    )
    for step in steps:
        if not isinstance(step, dict):
            raise ValueError("targeted qualification steps must be mappings")  # noqa: TRY004
        run = step.get("run", "")
        if not isinstance(run, str):
            raise ValueError("targeted qualification step run must be text")  # noqa: TRY004
        try:
            _reject_disabled(step, "targeted qualification step")
        except ValueError:
            continue
        if any(command.match(line.strip()) for line in run.splitlines()):
            return True
    return False


def audit(workflows: Path) -> dict:
    if workflows.is_symlink() or not workflows.is_dir():
        raise ValueError(f"workflows directory not found: {workflows}")
    definitions = {}
    for path in sorted(workflows.iterdir(), key=lambda entry: entry.name):
        if path.suffix.lower() not in (".yml", ".yaml"):
            continue
        if path.suffix not in (".yml", ".yaml"):
            raise ValueError(f"unsupported workflow file extension: {path.name}")
        definitions[path.name] = load(path)
    required = {
        "cfdx-ci.yml",
        "cfdx-numerical.yml",
        "cfdx-validation.yml",
        "n9-campaign.yml",
        "n9-physical-validation.yml",
        "precommit.yml",
        "cfdx-qualification.yml",
    }
    if not required.issubset(definitions):
        raise ValueError(
            f"missing mandatory workflow definitions: {sorted(required - set(definitions))}"
        )
    full = definitions["cfdx-validation.yml"]
    jobs = full["jobs"]
    partitions = {
        "prepare",
        "fast-tests",
        "long-tests",
        "wall-distance",
        "wall-distance-fine",
        "thermal-radiation",
        "application-e2e",
        "validation-report",
    }
    if not partitions.issubset(jobs):
        raise ValueError(
            f"missing total-validation jobs: {sorted(partitions - set(jobs))}"
        )
    for partition in partitions:
        _reject_disabled(jobs[partition], f"total-validation job {partition!r}")
    if "final-gate" not in jobs:
        raise ValueError("final-gate must depend on every total-validation partition")
    final = jobs["final-gate"]
    _reject_disabled(final, "final-gate")
    final_needs = _needs(final.get("needs"), "final-gate")
    if set(final_needs) != partitions or len(final_needs) != len(partitions):
        raise ValueError("final-gate must depend on every total-validation partition")
    if (
        "schedule" not in full["on"]
        or "workflow_dispatch" not in full["on"]
        or "workflow_call" not in full["on"]
    ):
        raise ValueError("missing weekly/manual/reusable total-validation triggers")
    long = jobs["long-tests"]
    strategy = _mapping(long.get("strategy"), "long-tests strategy")
    matrix = _mapping(strategy.get("matrix"), "long-tests matrix")
    if (
        matrix.get("shard") != ["0", "1", "2", "3"]
        or strategy.get("fail-fast") != "false"
    ):
        raise ValueError(
            "long validation must have 4 independent, non-fail-fast shards"
        )
    if "long-tests" not in _needs(
        jobs["validation-report"].get("needs"), "validation-report"
    ):
        raise ValueError("report must wait for all long-test evidence")
    for name in ("n9-campaign.yml", "n9-physical-validation.yml"):
        triggers = set(definitions[name]["on"])
        if triggers != {"workflow_dispatch"}:
            raise ValueError(
                f"{name} repeats a N9 PR/scheduled campaign: {sorted(triggers)}"
            )
    if "pull_request" not in definitions["cfdx-ci.yml"]["on"]:
        raise ValueError("mandatory fast PR workflow is not triggered on PRs")
    catalog_path = Path(__file__).with_name("qualification_profiles.json")
    catalog_text = _read_regular_file(
        catalog_path, MAX_CATALOG_BYTES, "qualification catalog"
    )
    try:
        catalog = json.loads(catalog_text)
    except ValueError as exc:
        raise ValueError(f"invalid qualification catalog: {exc}") from exc
    if not isinstance(catalog, dict) or not isinstance(catalog.get("profiles"), list):
        raise ValueError("qualification catalog profiles must be a list")  # noqa: TRY004
    if not catalog["profiles"]:
        raise ValueError("qualification catalog has no profiles")
    profiles = []
    for profile in catalog["profiles"]:
        if not isinstance(profile, dict) or not isinstance(profile.get("id"), str):
            raise ValueError("qualification catalog profile id must be text")  # noqa: TRY004
        if not profile["id"]:
            raise ValueError("qualification catalog profile id must not be empty")
        profiles.append(profile["id"])
    if len(profiles) != len(set(profiles)):
        raise ValueError("qualification profile IDs are not unique")
    selector = definitions["cfdx-qualification.yml"]
    events = selector["on"]
    if "workflow_dispatch" not in events or "pull_request" not in events:
        raise ValueError("qualification needs manual and PR-label activation")
    dispatch = _mapping(events["workflow_dispatch"], "qualification workflow_dispatch")
    inputs = _mapping(dispatch.get("inputs", {}), "qualification inputs")
    actual_profiles = _mapping(inputs.get("profile", {}), "profile input").get(
        "options"
    )
    actual_scopes = _mapping(inputs.get("scope", {}), "scope input").get("options")
    if actual_profiles != [*profiles, "total"]:
        raise ValueError(
            "manual qualification profile dropdown is out of sync with catalog"
        )
    if actual_scopes != ["quick", "extended"]:
        raise ValueError("manual qualification scope dropdown has drifted")
    if "total" not in selector["jobs"] or "targeted" not in selector["jobs"]:
        raise ValueError("qualification selector is missing targeted/total jobs")
    total = selector["jobs"]["total"]
    _reject_disabled(total, "total qualification")
    if total.get("uses") != "./.github/workflows/cfdx-validation.yml":
        raise ValueError("total qualification must reuse the canonical full workflow")
    selected = selector["jobs"]["targeted"]
    _reject_disabled(selected, "targeted qualification")
    if _needs(selected.get("needs"), "targeted qualification") != ["select"]:
        raise ValueError("targeted qualification must consume the validated selector")
    steps = selected.get("steps", [])
    if not isinstance(steps, list):
        raise ValueError("targeted qualification steps must be a list")  # noqa: TRY004
    if not _runs_qualification(steps, "plan"):
        raise ValueError("targeted qualification is missing fail-closed test planning")
    if not _runs_qualification(steps, "run"):
        raise ValueError(
            "targeted qualification is missing JUnit coverage verification"
        )
    return {
        "workflows_checked": len(definitions),
        "mandatory_partitions": len(partitions),
        "qualification_profiles": len(profiles),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(allow_abbrev=False)
    parser.add_argument("--workflows", type=Path, default=Path(".github/workflows"))
    args_list = list(sys.argv[1:] if argv is None else argv)
    option_tokens = (
        args_list[: args_list.index("--")] if "--" in args_list else args_list
    )
    if (
        sum(
            token == "--workflows" or token.startswith("--workflows=")
            for token in option_tokens
        )
        > 1
    ):
        parser.error("--workflows may be given only once")
    args = parser.parse_args(args_list)
    try:
        summary = audit(args.workflows)
    except (ValueError, OSError) as exc:
        print(f"CFDX CI topology FAILED: {exc}", file=sys.stderr)
        return 2
    print(
        f"CI topology PASS: {summary['workflows_checked']} workflows; "
        f"{summary['mandatory_partitions']} gated full-validation partitions"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
