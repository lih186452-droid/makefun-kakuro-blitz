import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def solve_case(payload):
    solver = Path(__file__).with_name("main.py")
    with TemporaryDirectory() as tmp:
        input_path = Path(tmp) / "puzzle.in"
        output_path = input_path.with_suffix(".out")
        input_path.write_text(json.dumps(payload), encoding="utf-8")
        subprocess.run([sys.executable, solver, input_path, output_path], check=True)
        with output_path.open(encoding="utf-8") as result:
            return json.load(result)


def test_two_cells_sum_to_three():
    output = solve_case({"cases": [{"grid": [["#3,0", "?", "?"]]}]})
    [[(clue, left, right)]] = output["solutions"]
    assert clue is None
    assert {left, right} == {1, 2}


if __name__ == "__main__":
    test_two_cells_sum_to_three()
    print("OK")
