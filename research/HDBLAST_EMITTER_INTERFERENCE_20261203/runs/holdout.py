"""Continue selected interior source angles past the first scalar ascent."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import runpy
import tempfile

HERE = Path(__file__).resolve().parent


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--angles", type=Path, required=True)
    p.add_argument("--research", type=Path, default=HERE.parent.parent)
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--traces", type=Path)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    if args.jobs < 1:
        p.error("Positive worker count required")
    angles = json.loads(args.angles.read_bytes())["selected_angles"]
    if set(angles) not in (
        {"half_negative", "half_positive"},
        {"half_negative", "half_positive", "center"},
    ):
        raise ValueError("Invalid first-ascent selection")
    if (
        not all(math.isfinite(a) for a in angles.values())
        or not angles["half_negative"] < 0 < angles["half_positive"]
    ):
        raise ValueError("Invalid selected angles")
    cases = [
        (grid, name, angles[name])
        for grid in ("quad_mesh", "oct_mesh")
        for name in ("half_negative", "half_positive", "center")
        if name in angles
    ]
    if args.traces:
        args.traces.mkdir(parents=True, exist_ok=True)
    runs = runpy.run_path(str(HERE / "run.py"))
    with tempfile.TemporaryDirectory(prefix="hdblast-source-interior-") as tmp:
        work = Path(tmp)
        context = runs["build"](args.research.resolve(), work)

        def launch(case):
            grid, name, angle = case
            return runs["simulate"](
                context, grid, name, work, args.traces, {}, angle=angle
            )

        with ThreadPoolExecutor(args.jobs) as pool:
            rows = list(pool.map(launch, cases))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(
            {"selected_angles": angles, "rows": rows},
            indent=2,
            sort_keys=True,
            allow_nan=False,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
