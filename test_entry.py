import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def run_solver(case):
    with TemporaryDirectory() as directory:
        source = Path(directory) / "case.in"
        target = source.with_suffix(".out")
        source.write_text(json.dumps(case), encoding="utf-8")
        solver = Path(__file__).with_name("main.py")
        subprocess.run([sys.executable, solver, source, target], check=True)
        return json.loads(target.read_text(encoding="utf-8"))


def test_two_cells():
    result = run_solver({"cases": [{"grid": [["#3,0", "?", "?"]]}]})
    clue, first, second = result["solutions"][0][0]
    assert clue is None
    assert {first, second} == {1, 2}


if __name__ == "__main__":
    test_two_cells()
    print("OK")
