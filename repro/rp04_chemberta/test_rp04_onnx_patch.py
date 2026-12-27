"""Unit test for patch_onnx_for_matlab (RP04 f1a).

Run: python_env\\python.exe -I repro/rp04_chemberta/test_rp04_onnx_patch.py
Builds a tiny graph  x -> Softmax -> IsNaN -> Where -> Identity -> y  with
value_info for every intermediate, patches it, and checks that no value_info
is left pointing at a removed node output (MATLAB's importer fails on those).
"""
import json
import os
import tempfile
import unittest

import onnx
from onnx import TensorProto, helper

HERE = os.path.dirname(os.path.abspath(__file__))
CORE = os.path.join(HERE, "rp04_chemberta_core.py")


def _load_patch_fn():
    ns = {"__name__": "rp04_core"}
    with open(CORE, encoding="utf-8") as f:
        exec(compile(f.read(), CORE, "exec"), ns)
    return ns["patch_onnx_for_matlab"]


def _build_model():
    f32 = TensorProto.FLOAT
    nodes = [
        helper.make_node("Softmax", ["x"], ["sm"], axis=-1),
        helper.make_node("IsNaN", ["sm"], ["isnan"]),
        helper.make_node("Where", ["isnan", "zero", "sm"], ["wh"]),
        helper.make_node("Identity", ["wh"], ["y"]),
    ]
    zero = helper.make_tensor("zero", f32, [], [0.0])
    graph = helper.make_graph(
        nodes, "g",
        [helper.make_tensor_value_info("x", f32, [2, 3])],
        [helper.make_tensor_value_info("y", f32, [2, 3])],
        initializer=[zero],
        value_info=[
            helper.make_tensor_value_info("sm", f32, [2, 3]),
            helper.make_tensor_value_info("isnan", TensorProto.BOOL, [2, 3]),
            helper.make_tensor_value_info("wh", f32, [2, 3]),
        ],
    )
    return helper.make_model(graph, opset_imports=[helper.make_opsetid("", 18)])


class TestPatchOnnxForMatlab(unittest.TestCase):
    def test_no_stale_value_info_after_patch(self):
        patch = _load_patch_fn()
        with tempfile.TemporaryDirectory() as d:
            src = os.path.join(d, "src.onnx")
            dst = os.path.join(d, "dst.onnx")
            onnx.save(_build_model(), src)
            meta = json.loads(patch(src, dst))
            self.assertEqual(meta["isnan_pairs_removed"], 1)
            g = onnx.load(dst).graph
            produced = ({o for n in g.node for o in n.output}
                        | {i.name for i in g.input}
                        | {i.name for i in g.initializer})
            stale = [v.name for v in g.value_info if v.name not in produced]
            self.assertEqual(stale, [])
            self.assertNotIn("IsNaN", [n.op_type for n in g.node])
            self.assertNotIn("Where", [n.op_type for n in g.node])


if __name__ == "__main__":
    unittest.main()
