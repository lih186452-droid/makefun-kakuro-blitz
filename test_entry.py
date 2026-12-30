import json
import subprocess
import sys
import tempfile
from pathlib import Path


def solve_case(payload):
    solver = Path(__file__).with_name("main.py")
    with tempfile.TemporaryDirectory() as folder:
        puzzle = Path(folder) / "puzzle.in"
        answer = puzzle.with_suffix(".out")
        puzzle.write_text(json.dumps(payload), encoding="utf-8")
        subprocess.run([sys.executable, solver, puzzle, answer], check=True)
        return json.loads(answer.read_text(encoding="utf-8"))


def test_across_sum_three():
    output = solve_case({"cases": [{"grid": [["#3,0", "?", "?"]]}]})
    clue, left, right = output["solutions"][0][0]
    assert clue is None
    assert {left, right} == {1, 2}


if __name__ == "__main__":
    test_across_sum_three()
    print("OK")
