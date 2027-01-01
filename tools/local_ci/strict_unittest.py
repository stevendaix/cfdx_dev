"""Run unittest discovery, requiring at least one actual success."""

import sys
import unittest
from pathlib import Path


class Result(unittest.TextTestResult):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.successes = 0

    def addSuccess(self, test):
        super().addSuccess(test)
        self.successes += 1


def main():
    directory, pattern = sys.argv[1:]
    # Preserve the repository-root import path of python -m unittest.
    sys.path[0] = str(Path.cwd())
    suite = unittest.defaultTestLoader.discover(directory, pattern)
    result = unittest.TextTestRunner(verbosity=2, resultclass=Result).run(suite)
    if not result.successes:
        print("No executed unittest passed.", file=sys.stderr)
    return 0 if result.wasSuccessful() and result.successes else 1


if __name__ == "__main__":
    raise SystemExit(main())
