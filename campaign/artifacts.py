"""Local preparation runner and existing stage receipts. Preserves the campaign format."""

from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
from typing import Callable, Mapping, Sequence
import yaml


class Inputs(dict):
    def __getattr__(self, k):
        try:
            return self[k]
        except KeyError:
            raise AttributeError(k) from None


def resolve_inputs(root: Path, declared: Sequence[tuple[str, str, bool]]) -> Inputs:
    out, missing = (Inputs(), [])
    for name, rel, required in declared:
        path = Path(root) / rel
        out[name] = path
        if required and (not path.exists()):
            missing.append(rel)
    if missing:
        raise SystemExit(
            f"{Path(root).resolve()} is missing {len(missing)} required input(s):\n  "
            + "\n  ".join(missing)
            + f"\n\nA campaign reads these {len(declared)} paths and nothing here falls back to a default."
        )
    return out


def validate_sections(
    path: Path, raw: Mapping, schema: Mapping, free: Sequence[str] = ()
) -> None:
    unknown = set(raw) - set(schema) - set(free)
    if unknown:
        raise SystemExit(
            f"{path} declares unknown section(s) {sorted(unknown)}; known: {sorted(set(schema) | set(free))}"
        )
    for section, keys in schema.items():
        got = raw.get(section) or {}
        extra = set(got) - set(keys)
        if extra:
            raise SystemExit(
                f"{path}: section {section!r} has unknown key(s) {sorted(extra)}; known: {sorted(keys)}"
            )
        absent = set(keys) - set(got)
        if absent:
            raise SystemExit(
                f"{path}: section {section!r} is missing {sorted(absent)}. Nothing here has a default."
            )


def sha256_file(path: Path | str) -> str:
    path = Path(path)
    if path.is_dir():
        return sha256_dir(path)
    return hashlib.sha256(path.read_bytes()).hexdigest()[:16]


def sha256_dir(path: Path | str) -> str:
    path = Path(path)
    h = hashlib.sha256()
    for p in sorted((x for x in path.rglob("*") if x.is_file())):
        h.update(str(p.relative_to(path)).encode())
        h.update(hashlib.sha256(p.read_bytes()).digest())
    return h.hexdigest()[:16]


def sha256_array(a) -> str:
    import numpy as np

    return hashlib.sha256(
        np.ascontiguousarray(np.asarray(a, dtype=float)).tobytes()
    ).hexdigest()[:16]


def sha256_config(cfg, section: str, keys: "Sequence[str] | None" = None) -> str:
    raw = getattr(cfg, "raw", {}) or {}
    if section not in raw:
        return "<absent>"
    got = raw[section]
    if keys is not None:
        missing = sorted(set(keys) - set(got or {}))
        if missing:
            raise KeyError(
                f"section {section!r} has no {missing}, which a stage says it reads. A hash over the rest would equal the one from before the key existed."
            )
        got = {k: got[k] for k in keys}
    return hashlib.sha256(
        json.dumps(got, sort_keys=True, default=str).encode()
    ).hexdigest()[:16]


def stage_dir(cfg, stage: str) -> Path:
    d = cfg.out / stage
    d.mkdir(parents=True, exist_ok=True)
    return d


def write_meta(cfg, stage: str, meta: dict) -> Path:
    path = stage_dir(cfg, stage) / "meta.json"
    path.write_text(json.dumps({"stage": stage, **meta}, indent=2, default=str))
    return path


def read_meta(cfg, stage: str) -> dict:
    path = cfg.out / stage / "meta.json"
    if not path.exists():
        raise SystemExit(
            f"stage {stage!r} has not run: no {path}. Run it first, or point `out` at the directory where it did run."
        )
    return json.loads(path.read_text())


def _split_config_dep(rest: str):
    section, bracket, inner = rest.partition("[")
    if not bracket:
        return (section, None)
    return (section, tuple((k for k in inner.rstrip("]").split(",") if k)))


def _now(cfg, key: str):
    kind, _, rest = key.partition(":")
    if kind == "stage":
        meta = cfg.out / rest / "meta.json"
        return (
            json.loads(meta.read_text()).get("fingerprint") if meta.exists() else None
        )
    if kind == "file":
        path = cfg.inputs.get(rest)
        return sha256_file(path) if path and Path(path).exists() else None
    if kind == "config":
        section, keys = _split_config_dep(rest)
        return sha256_config(cfg, section, keys)
    raise SystemExit(
        f"a stage recorded the un-namespaced dependency {key!r}. Every entry in a meta.json 'reads' has to be 'stage:<rung>', 'file:<input>' or 'config:<section>'."
    )


def _is_current(cfg, name: str) -> tuple[bool, str]:
    meta_path = cfg.out / name / "meta.json"
    if not meta_path.exists():
        return (False, "no artifact")
    meta = json.loads(meta_path.read_text())
    for key, was in (meta.get("reads") or {}).items():
        now = _now(cfg, key)
        if now is not None and now != was:
            return (False, f"{key} changed ({was} -> {now})")
    return (True, "current")


class Barrier(RuntimeError):
    pass


def plan(
    cfg, ladder: Sequence[tuple[str, str, str]], target: str, *, force: bool
) -> list[tuple[str, str]]:
    names = [n for n, _, _ in ladder]
    if target not in names:
        raise SystemExit(
            f"unknown stage {target!r}. The ladder is: " + " -> ".join(names)
        )
    out = []
    for name in names[: names.index(target) + 1]:
        if force and name == target:
            out.append((name, "forced"))
            continue
        current, why = _is_current(cfg, name)
        out.append((name, "skip: current" if current else f"run: {why}"))
    return out


def main(
    argv,
    *,
    ladder: Sequence[tuple[str, str, str]],
    barriers: Mapping[str, Callable],
    load_config: Callable,
    default_config: Path,
    module: Callable,
    doc: str,
    owner_legend: str = "",
) -> int:
    ap = argparse.ArgumentParser(
        description=doc.splitlines()[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=owner_legend
        + "\n".join((f"  {n:<10} {o:<5} {d}" for n, o, d in ladder)),
    )
    ap.add_argument("stage", help="run up to and including this rung")
    ap.add_argument("--config", default=default_config, type=Path)
    ap.add_argument(
        "--force",
        action="store_true",
        help="rerun the target rung even if its artifact is current",
    )
    ap.add_argument(
        "--replan", action="store_true", help="print what would run, and do nothing"
    )
    args = ap.parse_args(argv)
    cfg = load_config(args.config)
    steps = plan(cfg, ladder, args.stage, force=args.force)
    print(f"campaign       {args.config}")
    print(f"  root         {cfg.root}")
    print(f"  out          {cfg.out}")
    owner = {n: o for n, o, _ in ladder}
    for name, why in steps:
        print(f"  {name:<10} {owner[name]:<5} {why}")
    print()
    if args.replan:
        return 0
    for name, why in steps:
        if why.startswith("skip"):
            continue
        try:
            if name in barriers:
                barriers[name](cfg)
            else:
                module(name).run(cfg)
        except Barrier as stop:
            print(f"-- {name} ".ljust(72, "-"))
            print(stop)
            print("\nRun that, then climb again; the ladder picks up here.")
            return 2
    return 0


def load_yaml(path: Path) -> dict:
    return yaml.safe_load(Path(path).read_text()) or {}
