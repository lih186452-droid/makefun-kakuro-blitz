import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def run_case(data):
    with TemporaryDirectory() as directory:
        source = Path(directory) / "case.in"
        target = Path(directory) / "case.out"
        source.write_text(json.dumps(data), encoding="utf-8")
        subprocess.run(
            [sys.executable, Path(__file__).with_name("main.py"), source, target],
            check=True,
        )
        return json.loads(target.read_text(encoding="utf-8"))


def test_sum_three():
    result = run_case({"cases": [{"grid": [["#3,0", "?", "?"]]}]})
    clue, first, second = result["solutions"][0][0]
    assert clue is None
    assert {first, second} == {1, 2}


if __name__ == "__main__":
    test_sum_three()
    print("OK")
