#!/usr/bin/env python3
from __future__ import annotations

import argparse
import os
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage a non-destructive legacy report view")
    parser.add_argument("--sample", required=True)
    parser.add_argument("--workspace", required=True)
    parser.add_argument("--file", action="append", default=[])
    parser.add_argument("--marker", required=True)
    args = parser.parse_args()

    sample_dir = Path(args.workspace) / f"Sample_{args.sample}"
    sample_dir.mkdir(parents=True, exist_ok=True)
    for item in args.file:
        source_text, legacy_name = item.split("=", 1)
        source = Path(source_text).resolve(strict=True)
        destination = sample_dir / legacy_name
        if destination.is_symlink() or destination.exists():
            if destination.exists() and destination.samefile(source):
                continue
            raise FileExistsError(f"Refusing to replace existing staged path: {destination}")
        # Hard links keep large BAMs zero-copy while presenting regular files to
        # institutional report/DME tools. Work and results are expected on the
        # same project filesystem; fail rather than silently archive symlinks.
        os.link(source, destination)
    Path(args.marker).write_text(f"sample\t{args.sample}\n", encoding="utf-8")


if __name__ == "__main__":
    main()
