"""Compare first-step patch energies from three runs of the same shell."""
import argparse
from pathlib import Path


def first_step(directory, patch):
    with (directory / f"shell_{patch}.log").open() as log:
        columns = next(log).split()
        initial = next(log).split()
        step = next(log).split()
    if int(initial[0]) != 0 or int(step[0]) != 1:
        raise ValueError(f"expected a fresh run in {directory}")
    energy = columns.index("e")
    return float(step[columns.index("global_time")]), float(initial[energy]), float(step[energy])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("ideal", "cool", "coupled"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    for patch in ("yin", "yang"):
        ideal, cool, coupled = [first_step(path, patch) for path in (args.ideal, args.cool, args.coupled)]
        if not (ideal[:2] == cool[:2] == coupled[:2] and cool[2] < coupled[2] < ideal[2]):
            raise ValueError(f"{patch} inconsistent time, initial state or cooling: {ideal}, {cool}, {coupled}")
        print(f"{patch}: t={ideal[0]:.8e}, E_ideal-E_cool={ideal[2]-cool[2]:.8e}, "
              f"E_ideal-E_LTRAC={ideal[2]-coupled[2]:.8e}")


if __name__ == "__main__":
    main()
