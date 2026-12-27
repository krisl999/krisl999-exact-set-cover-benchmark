import itertools
import os
import random
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import main as solver


def brute(U, masks):
    full = (1 << U) - 1
    for r in range(len(masks) + 1):
        for c in itertools.combinations(masks, r):
            u = 0
            for m in c:
                u |= m
            if u == full:
                return r
    return -1


def test_sample():
    data = b"2\n5 4\n3 0 1 2\n2 2 3\n2 3 4\n3 0 2 4\n4 3\n2 0 1\n2 1 2\n1 0\n"
    assert solver.solve(data) == "2\n-1\n"


def test_random_brute():
    rng = random.Random(42)
    for _ in range(600):
        U = rng.randint(1, 12)
        M = rng.randint(1, 16)
        masks = [rng.getrandbits(U) for _ in range(M)]
        assert solver.solve_instance(U, masks) == brute(U, masks)


def test_edges():
    assert solver.solve_instance(1, [1]) == 1
    assert solver.solve_instance(1, [0]) == -1
    assert solver.solve_instance(40, [(1 << 40) - 1]) == 1
    assert solver.solve_instance(40, [1 << i for i in range(40)]) == 40
    assert solver.solve(b"") == ""


def test_file_mode():
    with tempfile.TemporaryDirectory() as d:
        inp = os.path.join(d, "in")
        out = os.path.join(d, "out")
        os.makedirs(inp)
        with open(os.path.join(inp, "case1.in"), "w") as f:
            f.write("1\n3 2\n2 0 1\n2 1 2\n")
        env = dict(os.environ, MAKEFUN_INPUT_DIR=inp, MAKEFUN_OUTPUT_DIR=out)
        here = os.path.dirname(os.path.abspath(__file__))
        subprocess.run([sys.executable, os.path.join(here, "main.py")],
                       env=env, check=True)
        with open(os.path.join(out, "case1.out")) as f:
            assert f.read() == "2\n"


if __name__ == "__main__":
    test_sample()
    test_random_brute()
    test_edges()
    test_file_mode()
    print("all tests passed")
