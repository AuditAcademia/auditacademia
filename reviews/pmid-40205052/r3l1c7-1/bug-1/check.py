"""Compare the pinned TRAILS Python function bodies with exact finite-path probabilities."""
import argparse
import ast
import itertools
import json
from pathlib import Path

import numpy as np


def load_posterior(source):
    program = ast.parse(source.read_text(encoding="utf-8"))
    functions = [f for f in program.body if isinstance(f, ast.FunctionDef)
                 and f.name in {"forward", "backward", "post_prob"}]
    assert len(functions) == 3
    for function in functions:
        function.decorator_list = []
    namespace = {"np": np}
    exec(compile(ast.Module(body=functions, type_ignores=[]), str(source), "exec"), namespace)
    return namespace["post_prob"]


def exact_posterior(matrix, emissions, initial, observations):
    joint = np.zeros((len(observations), len(initial)))
    for path in itertools.product(range(len(initial)), repeat=len(observations)):
        weight = initial[path[0]] * emissions[path[0], observations[0]]
        for i in range(1, len(path)):
            weight *= matrix[path[i - 1], path[i]] * emissions[path[i], observations[i]]
        for i, state in enumerate(path):
            joint[i, state] += weight
    return joint / joint.sum(axis=1, keepdims=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["original", "fixed"])
    parser.add_argument("optimizer", type=Path)
    args = parser.parse_args()
    case = json.loads(Path(__file__).with_name("input.json").read_text())
    posterior = load_posterior(args.optimizer)
    obs = np.array(case["observations"])
    emission = np.array(case["emission"])
    order = [np.array([i]) for i in range(emission.shape[1])]
    for name, prior in [("transition", "initial"), ("symmetric_control", "control_initial")]:
        matrix, initial = np.array(case[name]), np.array(case[prior])
        truth = exact_posterior(matrix, emission, initial, obs)
        actual = posterior(matrix, emission, initial, obs, order)
        error = np.max(np.abs(actual - truth))
        print(f"{args.mode} {name} middle P(0): exact={truth[1, 0]:.12f} "
              f"TRAILS={actual[1, 0]:.12f} max_abs_error={error:.12g}")
        if name == "transition" and args.mode == "original":
            assert error > 0.25
        else:
            assert error < 1e-12


if __name__ == "__main__":
    main()
