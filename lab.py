
"""Build, run, and verify the C++ graph lab using only Python's standard library."""
import argparse
import os
from pathlib import Path
import re
import subprocess
import sys
from uuid import uuid4

ROOT = Path(__file__).resolve().parent
BUILD = ROOT / "build"
SUFFIX = ".exe" if os.name == "nt" else ""

TARGETS = {
    "P1003": 1003, "P1005": 1005, "P1006": 1006, "P1007": 1007,
    "P1008": 1008, "P1010": 1010, "P1013": 1013, "P1015": 1015,
    "P3366": 3366, "P3376": 3376, "P3386": 3386, "P3388": 3388,
    "P4779": 4779, "P5905": 5905, "P8435": 8435, "P8436": 8436,
    "general_matching": 2001, "eulerian_trail_undirected": 2002,
    "eulerian_trail_directed": 2003, "scc": 2004,
    "bipartite_edge_coloring": 2005, "biconnected_components": 2006,
    "two_edge_connected_components": 2007, "minimum_spanning_tree": 2008,
    "general_weighted_matching": 2009, "UVA10296": 10296,
}


OJ_MODULES = {
    "directed.hpp": {1010, 3376, 2004},
    "planar.hpp": {1015},
    "sets_color.hpp": {1006, 1013, 3386, 2005},
    "matching.hpp": {2001},
    "weighted_matching.hpp": {2009},
    "weighted.hpp": {1007, 1008, 3366, 4779, 5905, 2008, 10296},
}


def compiler():
    return os.environ.get("CXX", "g++")


def compile_cpp(source, output, dependencies=(), flags=()):
    output.parent.mkdir(parents=True, exist_ok=True)
    stamp = output.with_suffix(output.suffix + ".compiler")
    recipe = [compiler(), "-std=c++17", "-O2", "-Wall", "-Wextra", "-Wpedantic", *flags]
    signature = "\n".join(recipe)
    if (output.exists() and stamp.exists() and stamp.read_text() == signature
            and all(p.stat().st_mtime_ns <= output.stat().st_mtime_ns
                    for p in (source, *dependencies))):
        return output
    staging = output.with_name(output.stem + "." + uuid4().hex + output.suffix)
    # Relative names keep MinGW independent of path encoding on Windows.
    try:
        subprocess.run(recipe + [str(source.relative_to(ROOT)), "-o",
                                 str(staging.relative_to(ROOT))], cwd=ROOT, check=True)
        staging.replace(output)
    finally:
        staging.unlink(missing_ok=True)
    stamp.write_text(signature)
    return output


def expand_submission(problem=None):
    included = set()
    submission = ROOT / "oj" / "submit.cpp"

    def expand(file):
        file = file.resolve()
        if file in included:
            return []
        included.add(file)
        output = [f"// {file.relative_to(ROOT).as_posix()}"]
        for line in file.read_text(encoding="utf-8").splitlines():
            match = re.fullmatch(r'\s*#include\s+"([^"]+)"', line)
            if match:
                header = Path(match[1]).name
                if (problem is not None and file == submission
                        and problem not in OJ_MODULES.get(header, {problem})):
                    continue
                output.extend(expand(file.parent / match[1]))
            elif line.strip() != "#pragma once":
                output.append(line)
        return output

    return expand(submission)


def write_submission(path, source):
    path.parent.mkdir(parents=True, exist_ok=True)
    content = "\n".join(source) + "\n"
    if not path.exists() or path.read_text(encoding="utf-8") != content:
        staging = path.with_suffix("." + uuid4().hex + ".tmp")
        try:
            staging.write_text(content, encoding="utf-8")
            staging.replace(path)
        finally:
            staging.unlink(missing_ok=True)
    return path


def pack(target):
    problem = TARGETS[target]
    return write_submission(BUILD / "oj" / f"{target}.cpp",
                            [f"#define GTA_OJ {problem}", *expand_submission(problem)])


def selector(target):
    if target.startswith("P"):
        return ("HYDRO" if TARGETS[target] < 2000 else "LUOGU"), target
    if target.startswith("UVA"):
        return "UVA", target[len("UVA"):]
    return "LIBRARY_CHECKER", target


def pack_universal():
    path = ROOT / "oj_all.cpp"
    defaults = {"OJ": "HYDRO", "PROBLEM": "P1003"}
    if path.exists():
        settings = path.read_text(encoding="utf-8").partition("// Supported OJ / PROBLEM pairs:")[0]
        for name, value in re.findall(r"^#define (OJ|PROBLEM) ([A-Za-z0-9_]+)$", settings, re.M):
            defaults[name] = value

    choices = {}
    defines = []
    for target, value in TARGETS.items():
        platform, problem = selector(target)
        choices.setdefault(platform, []).append(problem)
        defines.append(f"#define GTA_ID_{platform}_{problem} {value}")
    settings = [
        "// Edit these two defaults before submitting the entire file.",
        "#ifndef OJ",
        f"#define OJ {defaults['OJ']}",
        "#endif",
        "#ifndef PROBLEM",
        f"#define PROBLEM {defaults['PROBLEM']}",
        "#endif",
        "",
        "// Supported OJ / PROBLEM pairs:",
        *(f"// {platform}: {', '.join(problems)}" for platform, problems in choices.items()),
        "",
        *defines,
        "#define GTA_SELECT_IMPL(oj, problem) GTA_ID_##oj##_##problem",
        "#define GTA_SELECT(oj, problem) GTA_SELECT_IMPL(oj, problem)",
        "#define GTA_OJ GTA_SELECT(OJ, PROBLEM)",
        "#if GTA_OJ == 0",
        '#error "Unknown OJ and PROBLEM combination. See the supported pairs above."',
        "#endif",
        "",
    ]
    return write_submission(path, [*settings, *expand_submission()])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    sub.add_parser("build")
    run = sub.add_parser("run")
    run.add_argument("arguments", nargs=argparse.REMAINDER)
    test = sub.add_parser("test")
    test.add_argument("--networkx", action="store_true")
    targets = ["all", *TARGETS]
    oj = sub.add_parser("oj")
    oj.add_argument("target", choices=targets)
    sub.add_parser("oj-list")
    sub.add_parser("oj-universal")
    verify = sub.add_parser("oj-test")
    verify.add_argument("target", choices=targets)
    verify.add_argument("--universal", action="store_true")
    args = parser.parse_args()

    if args.action == "oj-list":
        print("\n".join(TARGETS))
        return 0
    if args.action == "oj-universal":
        print(pack_universal())
        return 0
    if args.action == "oj":
        for target in TARGETS if args.target == "all" else [args.target]:
            print(pack(target))
        return 0

    headers = sorted((ROOT / "src").glob("*.hpp"))
    if args.action == "oj-test":
        from tests.cli_checks import check_oj
        universal = pack_universal() if args.universal else None
        for target in TARGETS if args.target == "all" else [args.target]:
            source = universal or pack(target)
            flags = []
            output_name = target
            if universal:
                platform, problem = selector(target)
                flags.extend([f"-DOJ={platform}", f"-DPROBLEM={problem}"])
                output_name += ".universal"
            output = BUILD / "oj" / (output_name + SUFFIX)
            if target == "P1003":
                if universal:
                    flags.append("-DGTA_UNIVERSAL_TEST")
                app = compile_cpp(ROOT / "tests" / "p1003.cpp", output, [source], flags)
            else:
                app = compile_cpp(source, output, flags=flags)
            check_oj(target, app)
            print(f"{target}: local adapter check passed", flush=True)
        return 0

    executable = compile_cpp(ROOT / "src" / "main.cpp", BUILD / ("graph_lab" + SUFFIX), headers)
    if args.action == "build":
        print(executable)
        return 0
    if args.action == "run":
        return subprocess.run([str(executable), *args.arguments]).returncode

    verifier = compile_cpp(ROOT / "tests" / "check.cpp", BUILD / ("check" + SUFFIX), headers)
    subprocess.run([str(verifier)], check=True)
    from tests.cli_checks import check_cli
    check_cli(executable)
    if args.networkx:
        from tests.networkx_checks import check_planarity
        adapter = compile_cpp(pack("P1015"), BUILD / "oj" / ("P1015" + SUFFIX))
        check_planarity(adapter)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, subprocess.CalledProcessError, ValueError, AssertionError) as error:
        sys.exit(f"graph lab: {error}")
