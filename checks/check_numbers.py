"""Compare the numbers of a run with the expected numbers in figures/expected_numbers/."""
import argparse
import fnmatch
import json
import math
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]


class Note(str):
    """A description in place of a value, printed without quotes."""

    def __repr__(self):
        return str(self)


def compare(expected, found, key, rtol, out):
    """Append (key, expected, found) for every value that differs; return the number of values compared."""
    if isinstance(expected, dict):
        if not isinstance(found, dict):
            out.append((key, Note("a group of values"), found))
            return count(expected)
        n = 0
        for k, v in expected.items():
            sub = f"{key}.{k}" if key else str(k)
            if k not in found:
                what = Note(f"{count(v)} values") if isinstance(v, (dict, list)) else v
                out.append((sub, what, Note("missing")))
                n += count(v)
            else:
                n += compare(v, found[k], sub, rtol, out)
        return n
    if isinstance(expected, list):
        if not isinstance(found, list) or len(found) != len(expected):
            out.append((key, Note(f"a list of {len(expected)}"),
                        Note(f"a list of {len(found)}") if isinstance(found, list) else found))
            return count(expected)
        return sum(compare(e, f, f"{key}[{i}]", rtol, out) for i, (e, f) in enumerate(zip(expected, found)))
    if not equal(expected, found, rtol):
        out.append((key, expected, found))
    return 1


def count(value):
    if isinstance(value, dict):
        return sum(count(v) for v in value.values())
    if isinstance(value, list):
        return sum(count(v) for v in value)
    return 1


def equal(expected, found, rtol):
    # bools first: True == 1
    if isinstance(expected, bool) or isinstance(found, bool) or expected is None or isinstance(expected, str):
        return type(expected) is type(found) and expected == found
    if not isinstance(found, (int, float)):
        return False
    if isinstance(expected, int) and isinstance(found, int):
        return expected == found
    if math.isnan(expected) or math.isnan(found):
        return math.isnan(expected) and math.isnan(found)
    return math.isclose(expected, found, rel_tol=rtol, abs_tol=0.0)      # relative tolerance only


def run_panels(name, expected, results):
    """{letter: (numbers of the run, or None and why they are missing)}."""
    out = {}
    if name.startswith("S"):
        for letter, values in expected.items():
            path = results / "figures/supplement/panels" / f"{values['panel_id']}.json"
            out[letter] = ((json.loads(path.read_text())["panel"].get("numbers", {}), None) if path.exists()
                           else (None, f"no {path.relative_to(results)}"))
        return out
    path = results / f"figures/figure_{name}/numbers.json"
    panels = json.loads(path.read_text())["panels"] if path.exists() else {}
    why = f"{'not in' if path.exists() else 'no'} {path.relative_to(results)}"
    for letter in expected:
        out[letter] = (panels[letter].get("numbers", {}), None) if letter in panels else (None, why)
    return out


def known(entries, figure, panel, key):
    return next((e["reason"] for e in entries if str(e["figure"]) == figure and str(e["panel"]) == panel
                 and fnmatch.fnmatchcase(key, str(e["key"]))), None)


def order(path):
    name = path.stem.removeprefix("figure_")
    return (name.startswith("S"), int(name.lstrip("S")))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("figures", nargs="*", help="figures to check, e.g. 2 S15 (default: all)")
    ap.add_argument("--rtol", type=float, default=1e-6, help="relative tolerance for numbers that are not integers")
    ap.add_argument("--results", type=Path, help="results folder of the run (default: as the notebooks use it)")
    ap.add_argument("--expected", type=Path, default=ROOT / "figures/expected_numbers",
                    help="folder of the expected numbers (default: figures/expected_numbers)")
    args = ap.parse_args()

    results = args.results
    if results is None:
        import innwop

        results = innwop.io.results_dir()
    allowed = yaml.safe_load((ROOT / "checks/known_differences.yml").read_text()) or {}
    allowed = allowed.get("known_differences") or []
    wanted = {f.upper().removeprefix("FIGURE_") for f in args.figures}
    files = [p for p in sorted(args.expected.glob("figure_*.json"), key=order)
             if not wanted or p.stem.removeprefix("figure_") in wanted]
    if not files:
        sys.exit(f"no expected numbers found for {args.figures or 'any figure'} in {args.expected}")

    failed, listed = False, []
    for path in files:
        name = path.stem.removeprefix("figure_")
        expected = json.loads(path.read_text())
        found = run_panels(name, expected, results)
        n_panels = n_values = n_diff = n_known = 0
        missing = []
        for letter, values in expected.items():
            values = {k: v for k, v in values.items() if k != "panel_id"}
            numbers, why = found[letter]
            if numbers is None:
                missing.append(letter)
                listed.append(f"Figure {name} {letter}: panel missing in the run ({why})")
                continue
            diffs = []
            n_panels += 1
            n_values += compare(values, numbers, "", args.rtol, diffs)
            for key, e, f in diffs:
                reason = known(allowed, name, letter, key)
                if reason:
                    n_known += 1
                    listed.append(f"Figure {name} {letter} {key}: expected {e!r}, found {f!r} (known: {reason})")
                else:
                    n_diff += 1
                    listed.append(f"Figure {name} {letter} {key}: expected {e!r}, found {f!r}")
        line = (f"Figure {name:4s} {n_panels:3d} panel{'s' if n_panels != 1 else ' '} {n_values:6d} values "
                f"{n_diff:5d} difference{'s' if n_diff != 1 else ''}")
        if n_known:
            line += f", {n_known} known"
        if missing:
            line += f", {len(missing)} panel{'s' if len(missing) > 1 else ''} missing"
        print(line)
        failed = failed or n_diff > 0 or bool(missing)

    if listed:
        print()
        print("\n".join(listed))
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
