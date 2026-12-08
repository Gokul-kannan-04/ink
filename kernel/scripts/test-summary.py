#!/usr/bin/env python3
"""Summarize nextest JUnit results into the GitHub Actions job summary.

Reads target/nextest/ci/junit.xml (produced by the ci nextest profile in
.config/nextest.toml) and appends a short markdown report to
$GITHUB_STEP_SUMMARY: totals, the list of failures with their first
message line, and the exact local command to reproduce one failure.
Exits 0 always so it never masks the real test outcome.
"""

import os
import xml.etree.ElementTree as ET

PATH = "target/nextest/ci/junit.xml"
REPRO = "cargo nextest run --profile ci --cargo-profile test -E 'test(TESTNAME)'"


def main() -> None:
    summary = os.environ.get("GITHUB_STEP_SUMMARY", "")
    lines = ["## Test results (nextest)", ""]
    if not os.path.exists(PATH):
        lines += [
            "No JUnit report was produced (build failed before tests ran). "
            "See the log above for the compile error.",
            "",
        ]
    else:
        root = ET.parse(PATH).getroot()
        suites = root.findall("testsuite") or [root]
        total = sum(int(s.get("tests", 0)) for s in suites)
        failures = sum(int(s.get("failures", 0)) for s in suites)
        errors = sum(int(s.get("errors", 0)) for s in suites)
        skipped = sum(int(s.get("skipped", 0)) for s in suites)
        lines += [
            f"- tests: {total}  failures: {failures}  errors: {errors}  skipped: {skipped}",
            "",
        ]
        bad = []
        for suite in suites:
            for case in suite.findall("testcase"):
                problems = list(case.findall("failure")) + list(case.findall("error"))
                for problem in problems:
                    msg = (problem.get("message") or "").strip().splitlines()
                    first = msg[0] if msg else ""
                    bad.append((case.get("classname", ""), case.get("name", ""), first))
        if bad:
            lines += ["### Failures", ""]
            for classname, name, first in bad:
                suffix = f" -- {first}" if first else ""
                lines += [f"- `{classname}::{name}`{suffix}", ""]
            lines += ["Reproduce one locally with:", "", "```bash", REPRO, "```", ""]
        else:
            lines += ["All tests passed.", ""]
    if summary:
        with open(summary, "a") as fh:
            fh.write("\n".join(lines) + "\n")
    else:
        print("\n".join(lines))


if __name__ == "__main__":
    main()
