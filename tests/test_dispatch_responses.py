# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exercise the optional Responses transport with no SDK or outbound requests."""
import json
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

from physics_dispatch.responses import run_responses


def call(ident, name="physics_catalog", arguments="{}"):
    return dict(type="function_call", call_id=ident, name=name, arguments=arguments)


def batch(*items, text="done", status="completed"):
    return SimpleNamespace(output=list(items), output_text=text, status=status)


def run(*replies, **kwargs):
    create = Mock(side_effect=replies)
    client = SimpleNamespace(responses=SimpleNamespace(create=create))
    result = run_responses(client, model="offline", prompt="offline prompt", **kwargs)
    return result, [c.kwargs for c in create.call_args_list]


class ResponsesDispatchTests(unittest.TestCase):
    def test_real_gauge_calculation_returns_to_simulated_model(self):
        plan = call("plan-id","physics_plan",'{"goal":"gauge","inputs":{"example":"sm-gauge"}}')
        run_call = call("run-id","physics_run",'{"task":"gauge","inputs":{"example":"sm-gauge"}}')
        result, requests = run(batch(plan), batch(SimpleNamespace(**run_call)), batch())
        report = json.loads(requests[-1]["input"][-1]["output"])
        self.assertEqual(report["summary"]["coefficients"],
                         {"color":"-7","weak":"-19/6","Y":"41/6"})
        self.assertEqual([x["status"] for x in result["trace"]], ["ready","complete"])
        self.assertEqual(result["trace"][1]["task"], "gauge")

    def test_local_catalog_example_and_plan(self):
        # A real local tool chain with simulated model turns.
        reasoning = SimpleNamespace(type="reasoning", encrypted_content="private_opaque_item")
        message = {"type":"message","role":"assistant","content":[]}
        a = call("remote_1")
        b = call("remote_2", "physics_example", '{"name":"ma-demo"}')
        c = call("remote_3", "physics_plan", '{"goal":"ma-parity","inputs":{}}')
        result, requests = run(batch(reasoning, a, message, b), batch(c), batch(text="final"))
        self.assertEqual((result["turns"], result["text"], result["status"]), (3,"final","complete"))
        self.assertEqual([x["status"] for x in result["trace"]], ["complete","complete","needs_input"])
        self.assertEqual(result["trace"][1]["example"], "ma-demo")
        self.assertEqual(result["trace"][2]["goal"], "ma-parity")
        self.assertTrue(all(not req["store"] for req in requests))
        self.assertEqual(len(requests[0]["input"]), 1)
        self.assertEqual(requests[1]["input"][1:5], [reasoning, a, message, b])
        self.assertEqual(requests[2]["input"][:7], requests[1]["input"])
        outputs = [o for o in requests[2]["input"] if isinstance(o,dict)
                   and o.get("type")=="function_call_output"]
        self.assertEqual([o["call_id"] for o in outputs], ["remote_1","remote_2","remote_3"])
        self.assertTrue(json.loads(outputs[1]["output"])["illustrative"])
        for private in ("remote_", "private_opaque_item", "offline prompt"):
            self.assertNotIn(private, json.dumps(result))

    @patch("physics_dispatch.api.invoke")
    def test_invalid_json_and_not_allowed(self, invoke):
        invalid = ['{"x":0,"x":1}', '{"x":NaN}', '{"x":1e900}', "[]", "{", '{"x":"\\ud800"}']
        items = [call(str(i), arguments=raw) for i,raw in enumerate(invalid)]
        items += [call("X","no_unknown_calls"), call("Y","physics_run")]
        result, reqs = run(batch(*items), batch(), allowed_tools=["physics_catalog"])
        invoke.assert_not_called()
        self.assertEqual(len(reqs[0]["tools"]), 1)
        self.assertTrue(all(t["status"]=="error" for t in result["trace"]))
        self.assertTrue(all(json.loads(o["output"])["status"]=="error"
                            for o in reqs[1]["input"][-len(items):]))

    @patch("physics_dispatch.api.invoke")
    def test_failed_local_calls_do_not_leak_exception_or_partial_output(self, invoke):
        invoke.side_effect = [RuntimeError("secret"), ValueError("secret"),
                              {"status":"complete","data":"secret"*100}, {"x":float("inf")}]
        result, reqs = run(batch(*(call(str(i)) for i in range(4))), batch(), max_tool_bytes=256)
        self.assertEqual([x["reason"] for x in result["trace"]],
                         ["local_calculation_failed","invalid_task_or_inputs",
                          "result_too_large_request_a_smaller_calculation","invalid_result"])
        self.assertNotIn("secret", repr(reqs[1]["input"]) + repr(result))

    @patch("physics_dispatch.api.invoke")
    def test_batch_limits_and_incomplete_responses(self, invoke):
        for reply,kwargs,expected in [
            (batch(call("1"),call("2")),dict(max_calls=1),"tool_call_limit"),
            (batch(call("1"),call("1")),{},"invalid_call_id"),
            (batch(call("1")),dict(max_turns=1),"turn_limit"),
            (batch(call("1"),status="incomplete"),{},"response_not_completed"),
            (batch(text=""),{},"no_final_text"),
            (RuntimeError("secret"),{},"client_request_failed"),
        ]:
            result,_ = run(reply, **kwargs)
            self.assertEqual(result["reason"],expected)
            self.assertNotIn("secret",repr(result))
        invoke.assert_not_called()

    def test_limit_validation_and_repeat(self):
        for kwargs in (dict(max_calls=True),dict(max_turns=0),dict(max_tool_bytes=0),
                       dict(max_output_tokens=0),dict(allowed_tools=["unknown"])):
            with self.assertRaises(ValueError):
                run(batch(),**kwargs)
        result,_ = run(batch(call("x")),batch(call("x")))
        self.assertEqual(result["reason"],"invalid_call_id")
        self.assertEqual(len(result["trace"]),1)
