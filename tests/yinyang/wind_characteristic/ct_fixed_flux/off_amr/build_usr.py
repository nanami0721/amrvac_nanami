#!/usr/bin/env python3
"""Write the instrumented mod_usr.t to an external test build directory."""
import argparse
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path, help="Existing external build directory")
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    source = here.parents[4]
    build = args.build.resolve(strict=True)
    if build == source or source in build.parents:
        parser.error("Use an external build directory")
    base = (here.parent / "mod_usr.t").read_text()
    base = base.replace("module mod_usr\n", "module mod_wind_case\n")
    fixture = (here / "wall_fixture.t").read_text()
    with (build / "mod_usr.t").open("x") as out:
        out.write(base + "\n" + fixture)


if __name__ == "__main__":
    main()
