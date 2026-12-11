#!/usr/bin/env python3
"""Generate the host configuration from the canonical 0-D graph."""

from __future__ import annotations

import argparse
import copy
import difflib
from pathlib import Path

import yaml


ROOT = Path(__file__).resolve().parents[1]
TESTCASES = ROOT / "testcases"
OVERLAYS = TESTCASES / "config"
SPECS = {
    "fabm.yaml": ("full.yaml",),
    "gotm/fabm.yaml": ("full.yaml", "gotm.yaml"),
    "fabm_tmm.yaml": ("full.yaml", "daily_mean_light.yaml", "tmm.yaml"),
    "fabm_tmm_uvic.yaml": ("full.yaml", "daily_mean_light.yaml", "tmm.yaml", "uvic.yaml"),
    "fabm_tmm_noriver.yaml": ("full.yaml", "daily_mean_light.yaml", "tmm.yaml", "uvic.yaml", "noriver.yaml"),
    "fabm_tmm_closed.yaml": ("full.yaml", "daily_mean_light.yaml", "tmm.yaml", "uvic.yaml", "noriver.yaml", "closed.yaml"),
    "fabm_tmm_tom6_legacy.yaml": ("full.yaml", "daily_mean_light.yaml", "tmm.yaml", "tom6_legacy.yaml"),
}


def merge(target: dict, overlay: dict) -> None:
    for key, value in overlay.items():
        if value is None:
            target.pop(key, None)
        elif isinstance(value, dict) and isinstance(target.get(key), dict):
            merge(target[key], value)
        else:
            target[key] = copy.deepcopy(value)


def render(overlays: tuple[str, ...]) -> str:
    with (TESTCASES / "fabm_0d.yaml").open() as stream:
        config = yaml.safe_load(stream)
    for name in overlays:
        with (OVERLAYS / name).open() as stream:
            overlay = yaml.safe_load(stream)
        extra = {
            key: value
            for key, value in overlay.get("instances", {}).items()
            if key not in config["instances"]
        }
        config["instances"] = {**extra, **config["instances"]}
        merge(config, overlay)
    return yaml.safe_dump(config, sort_keys=False, width=100)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="fail if generated files are stale")
    args = parser.parse_args()
    stale = False
    for target_name, overlays in SPECS.items():
        target = TESTCASES / target_name
        generated = render(overlays)
        if args.check:
            current = target.read_text()
            if current != generated:
                stale = True
                print(
                    "".join(
                        difflib.unified_diff(
                            current.splitlines(True),
                            generated.splitlines(True),
                            fromfile=str(target),
                            tofile=f"generated:{target_name}",
                            n=2,
                        )
                    ),
                    end="",
                )
        else:
            target.write_text(generated)
            print(f"wrote {target.relative_to(ROOT)}")
    return int(stale)


if __name__ == "__main__":
    raise SystemExit(main())
