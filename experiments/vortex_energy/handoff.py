"""Re-use the incoming gate and compare with the widest #447 hull."""
import argparse
import json
from tempfile import TemporaryDirectory

from experiments.vortex_launch import replay
from .run import Galerkin, run, setup


def previous(p, phase):
    late = replay.late
    n = (96, 128)[phase]
    group = [r for r in json.loads(late.SOURCE.read_text())["runs"] if r["n"] in late.GRIDS[phase]]
    group += json.loads((replay.HERE/"replay.json").read_text())[phase]["fits"]
    for prefix in (["p"] if phase else ["s", "p"]):
        record = json.loads((replay.HERE/f"{prefix}{n}.json").read_text())
        group += [dict(n=n, **replay.transfer(p, record, d)) for d in (4, 6)]
    return group


def check(p, a, seed, phase, *, reference=None):
    record = replay.closed.transfer(a, seed)
    ref = previous(p if reference is None else reference, phase)
    fits = [dict(n=a.n, **replay.transfer(p, record, d)) for d in (4, 6)]
    for item in fits:
        item["misses"] = replay.misses(ref, item["data"])
    return dict(clock=record["clock"], patch=record["patch"], fits=fits)


def verify(rows):
    p, _ = setup()
    with TemporaryDirectory() as tmp:
        binary = replay.late.build(tmp)
        out = []
        for phase in (0, 1):
            fresh = [fit for row in rows if row["phase"] == phase for fit in row["fits"]]
            if not fresh:
                raise ValueError("missing phase")
            group = previous(p, phase)+fresh
            out.append([replay.late.verify(binary, group, phase, power) for power in (5, 6)])
        return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--phase", type=int, choices=(0, 1))
    parser.add_argument("--step", type=float, default=.012)
    parser.add_argument("--damping", type=float, default=5.)
    parser.add_argument("--verify", type=argparse.FileType("r"))
    args = parser.parse_args()
    if args.verify:
        result = verify(json.load(args.verify))
    elif args.phase is not None:
        p, modes = setup()
        a = Galerkin(p, 128, damping=args.damping, sine=True)
        result, seed = run(a, modes, args.phase, args.step, original=True)
        result.update(check(p, a, seed, args.phase))
    else:
        parser.error("supply a phase or a replay archive")
    print(json.dumps(result, indent=2, allow_nan=False))
