#!/usr/bin/env python3
from __future__ import annotations

import argparse
import os
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage project-level institutional artifacts")
    parser.add_argument("--workspace", required=True)
    parser.add_argument("--file", action="append", required=True)
    parser.add_argument("--marker", required=True)
    args = parser.parse_args()
    workspace = Path(args.workspace)
    workspace.mkdir(parents=True, exist_ok=True)
    for value in args.file:
        source = Path(value).resolve(strict=True)
        destination = workspace / source.name
        if destination.exists():
            if destination.samefile(source):
                continue
            raise FileExistsError(f"Refusing to replace staged project artifact: {destination}")
        os.link(source, destination)
    Path(args.marker).write_text("project artifacts staged\n", encoding="utf-8")


if __name__ == "__main__":
    main()
