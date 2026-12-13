"""Build in a temporary directory, test and replay all checked-in results."""
import argparse
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
from time import perf_counter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import calibration
import grid
import profile_fit
import windows


def run(*args):
    subprocess.run(args, cwd=HERE, check=True)


BUILDS = {
    "optimized": ["-O3"],
    "sanitized": ["-O1", "-g", "-fsanitize=address,undefined",
                  "-fno-omit-frame-pointer", "-no-pie"],
}


def verify(write, build):
    start = perf_counter()
    os.environ.update(CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE="1",
                      ASAN_OPTIONS="detect_leaks=1:halt_on_error=1",
                      UBSAN_OPTIONS="halt_on_error=1:print_stacktrace=1")
    modes = [[], ["-O"], ["-W", "error"]]
    reference = None
    plates, epochs = calibration.observations()
    with tempfile.TemporaryDirectory() as tmp:
        for name in ([build] if build else BUILDS):
            flags = BUILDS[name]
            print("C11", *flags, flush=True)
            for program in ("scan", "screen"):
                exe = str(Path(tmp) / program)
                run(os.environ.get("CC", "cc"), "-std=c11", "-Wall", "-Wextra",
                    "-Werror", "-pedantic", *flags, program+".c", "-o", exe)
                os.environ[program.upper()] = exe
            for mode in modes:
                run(sys.executable, "-I", "-B", *mode, "-m", "unittest", "discover",
                    "-s", ".", "-p", "*_tests.py")
            probes = grid.report(os.environ["SCREEN"])
            stats, trials = calibration.report(os.environ["SCAN"], plates, epochs)
            if reference is None:
                reference = probes, stats, trials
            elif (probes, stats, trials) != reference:
                raise ValueError("builds disagree")
    summary = {"ASASSN-21co_windows": windows.report(plates, epochs),
               "profile": profile_fit.report(), "synthetic_grid_misses": probes,
               "calibration": stats}
    outputs = {"findings.json": json.dumps(summary, indent=2)+"\n",
               "synthetic_trials.csv": trials}
    for name, data in outputs.items():
        path = HERE / name
        if write:
            path.write_text(data)
        elif data.encode() != path.read_bytes():
            raise ValueError(f"replay differs from {name}")
    peak = max(resource.getrusage(kind).ru_maxrss
               for kind in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN))
    print(f"Verified in {perf_counter()-start:.1f} s, max process RSS {peak} KiB (Linux)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true", help="regenerate both result files")
    mode.add_argument("--build", choices=BUILDS, help="check one build against saved results")
    verify(**vars(parser.parse_args()))
