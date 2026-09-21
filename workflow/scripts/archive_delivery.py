#!/usr/bin/env python3
from __future__ import annotations

import argparse
import shutil
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description="Copy declared delivery artifacts without replacing files")
    parser.add_argument("--archive-dir", required=True)
    parser.add_argument("--file", action="append", required=True)
    parser.add_argument("--marker", required=True)
    args = parser.parse_args()

    destination = Path(args.archive_dir)
    destination.mkdir(parents=True, exist_ok=True)
    copied = []
    for value in args.file:
        source = Path(value).resolve(strict=True)
        target = destination / source.name
        if target.exists():
            raise FileExistsError(f"Refusing to overwrite archived artifact: {target}")
        shutil.copy2(source, target)
        copied.append(f"{source}\t{target}")
    Path(args.marker).parent.mkdir(parents=True, exist_ok=True)
    Path(args.marker).write_text("\n".join(copied) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
