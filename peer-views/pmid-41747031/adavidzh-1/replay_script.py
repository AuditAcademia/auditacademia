"""Exercise two nested functions in the pinned authors' notebook. Run offline."""
import argparse
import ast
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

NOTEBOOK_SHA256 = "8338676f77f2987e2739a9345f95f80adfaa8062f084288b9ecdd4fa1de509c6"


def load_functions(notebook_path, mode, inputs):
    raw = notebook_path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != NOTEBOOK_SHA256:
        raise ValueError("Unexpected notebook checksum")
    source = "".join(json.loads(raw)["cells"][1]["source"])
    wanted = {"select_parents", "perturbed"}
    nodes = [node for node in ast.walk(ast.parse(source))
             if isinstance(node, ast.FunctionDef) and node.name in wanted]
    if sorted(node.name for node in nodes) != sorted(wanted):
        raise ValueError("Expected one definition of each function")
    if mode == "fixed":
        select = next(node for node in nodes if node.name == "select_parents")
        loop = next(node for node in select.body if isinstance(node, ast.While))
        first, second = loop.body[-2:]
        if not (isinstance(first, ast.If) and isinstance(second, ast.If)
                and not first.orelse and second.orelse):
            raise ValueError("Unexpected parent selection control flow")
        first.orelse = [second]
        loop.body.pop()
    candidates = iter(inputs["candidate_indices"])
    uniforms = iter(inputs["uniform_draws"])
    random = SimpleNamespace(randint=lambda size: next(candidates),
                             random=lambda: next(uniforms))
    scope = {"np": SimpleNamespace(array=list, random=random),
             "rng": SimpleNamespace(lognormal=lambda mean, sigma: inputs["noise_multiplier"])}
    exec(compile(ast.Module(body=nodes, type_ignores=[]), "pinned_cell_1", "exec"), scope)
    return scope["select_parents"], scope["perturbed"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("notebook", type=Path)
    parser.add_argument("mode", choices=("original", "fixed"))
    args = parser.parse_args()
    inputs = json.loads(Path(__file__).with_name("input.json").read_bytes())
    select, perturb = load_functions(args.notebook, args.mode, inputs)
    mother, _ = select(inputs["fathers"], inputs["mothers"], len(inputs["mothers"]),
                       inputs["hybrid_threshold"], inputs["reverse_bias"])
    scale = inputs["ploidy"] if args.mode == "fixed" else 1
    output = scale * perturb(inputs["diploid_expectation"] / scale, inputs["sigma"])
    print(f"Accepted mother: {mother}. Diploid ancestry: {output:g}.")


if __name__ == "__main__":
    main()
