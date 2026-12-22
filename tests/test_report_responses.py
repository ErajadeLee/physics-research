# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Report sessions use local computations and offline Responses test doubles."""
import json
from types import SimpleNamespace
import unittest
from unittest.mock import Mock

from physics_dispatch.responses import run_responses


def tool(ident, name, **arguments):
    return dict(type="function_call", call_id=ident, name=name, arguments=json.dumps(arguments))


def message(*calls, text="answer"):
    return dict(output=list(calls), output_text=text)


def converse(session, *replies, **options):
    create = Mock(side_effect=replies)
    client = SimpleNamespace(responses=SimpleNamespace(create=create))
    result = run_responses(client, model="offline", prompt="check the model",
                           report_session=session, **options)
    return result, [c.kwargs for c in create.call_args_list]


def new_session(**options):
    from physics_dispatch.reporting import ReportSession
    return ReportSession({"include_sm": True, "fields": []},
                         tasks=["gauge"], objective="local objective", **options)


class ReportResponsesTests(unittest.TestCase):
    def test_standard_mode_keeps_existing_tool_and_response_shape(self):
        answer, requests = converse(None, message())
        self.assertEqual({t["name"] for t in requests[0]["tools"]},
                         {"physics_catalog", "physics_example", "physics_plan", "physics_run"})
        self.assertNotIn("physics_report_", requests[0]["instructions"])
        self.assertNotIn("report", answer)

    def test_defaults_bound_turns_and_calls_separately_in_both_modes(self):
        for session, turns, calls in ((None, 6, 8), (new_session(), 14, 32)):
            with self.subTest(turns=turns, calls=calls):
                def plan(i):
                    return tool(str(i), "physics_plan", goal="gauge", inputs={})

                rounds = [message(plan(i)) for i in range(turns)]
                limited, _ = converse(session, *rounds)
                self.assertEqual(limited["reason"], "turn_limit")
                self.assertEqual(limited["turns"], turns)
                burst = message(*(plan(i) for i in range(calls)))
                complete, _ = converse(session, burst, message())
                self.assertEqual(complete["reason"], "answered")
                self.assertEqual(len(complete["trace"]), calls)
                limited, _ = converse(session, burst, message(plan(calls)))
                self.assertEqual(limited["reason"], "tool_call_limit")

    def test_required_control_and_public_interpretation_fit_default_budget(self):
        comparison = dict(control_of="E1", inputs={"config": {"couplings": {"Y": "gPrime"}}})
        note = dict(kind="interpretation", evidence=["E1", "E2"],
                    zh="超荷耦合改名不改变一圈系数，未检验更高阶。",
                    en="Renaming the coupling preserves the one-loop coefficient. Higher orders remain untested.")
        answer, requests = converse(
            new_session(required_controls=["gauge"]),
            message(tool("a", "physics_report_plan")),
            message(tool("b", "physics_plan", goal="gauge", inputs={})),
            message(tool("c", "physics_run", task="gauge", inputs={})),
            message(tool("d", "physics_report_review")),
            message(tool("e", "physics_plan", goal="gauge", **comparison)),
            message(tool("f", "physics_run", task="gauge", reason="Check naming independence",
                         test="Compare one-loop coefficients", **comparison)),
            message(tool("g", "physics_report_review", note=note)),
            message(tool("h", "physics_report_review")),
            message(tool("i", "physics_report_validate")),
            message(),
        )
        for term in ("required_controls", "control_fields", "interpretation", "limits",
                     "competing explanations", "private"):
            self.assertIn(term, requests[0]["instructions"])
        self.assertEqual(answer["reason"], "answered")
        before = json.loads(requests[4]["input"][-1]["output"])
        gauge = next(q for q in before["questions"] if q["task"] == "gauge")
        self.assertEqual(gauge["status"], "needs_control")
        self.assertIn("config.couplings", gauge["control_fields"])
        self.assertEqual(json.loads(requests[8]["input"][-1]["output"])["open_tasks"], [])
        report = answer["report"]
        self.assertEqual(report["findings"][1]["control_of"], "E1")
        self.assertEqual(report["notes"], [note])
        self.assertTrue(report["review_required"])
        self.assertEqual(report["research_status"], "completed")

    def test_host_contract_and_evidence_survive_independently_of_answer(self):
        note = dict(kind="interpretation", zh="检查超荷约定", en="Check hypercharge",
                    evidence=["E1"])
        answer, requests = converse(
            new_session(),
            message(tool("a", "physics_report_plan")),
            message(tool("b", "physics_plan", goal="gauge", inputs={})),
            message(tool("c", "physics_run", task="gauge", inputs={})),
            message(tool("d", "physics_report_review", note=note)),
            message(tool("e", "physics_report_validate")),
            message(text="arbitrary assistant text"),
        )
        self.assertEqual(answer["status"], "complete")
        self.assertIn("physics_report_review", requests[0]["instructions"])
        self.assertNotIn("local objective", repr(requests[0]))
        self.assertIn("local objective", requests[1]["input"][-1]["output"])
        self.assertEqual(json.loads(requests[3]["input"][-1]["output"])["evidence_id"], "E1")
        report = answer["report"]
        self.assertEqual(report["research_status"], "completed")
        self.assertEqual(report["report_status"], "complete")
        self.assertEqual(report["findings"][0]["task"], "gauge")
        self.assertEqual(report["notes"][0]["evidence"], ["E1"])
        self.assertNotIn("arbitrary assistant text", repr(report))
        self.assertNotIn("Check hypercharge", repr(answer["trace"]))
        self.assertEqual(len(requests), 6)

    def test_allowlist_blocks_tools_and_final_text_is_not_evidence(self):
        answer, requests = converse(
            new_session(),
            message(tool("a", "physics_report_plan"), tool("b", "physics_report_generate"),
                    tool("c", "physics_run", task="gauge", inputs={})),
            message(text="all checks passed"),
            allowed_tools=["physics_catalog"],
        )
        self.assertEqual(answer["status"], "complete")
        self.assertEqual([t["name"] for t in requests[0]["tools"]], ["physics_catalog"])
        self.assertTrue(all(t["reason"] == "unavailable_tool" for t in answer["trace"]))
        self.assertNotIn("local objective", repr(requests))
        self.assertNotEqual(answer["report"]["research_status"], "completed")
        self.assertEqual(answer["report"]["findings"], [])

    def test_allowed_function_still_enforces_strict_task_scope(self):
        answer, requests = converse(
            new_session(),
            message(tool("a", "physics_run", task="inspect", inputs={},
                         reason="Check charge normalization", test="Read field representations")),
            message(),
            allowed_tools=["physics_run"],
        )
        props = requests[0]["tools"][0]["parameters"]["properties"]
        self.assertEqual(props["task"]["enum"], ["gauge"])
        self.assertEqual(answer["trace"][0]["status"], "error")
        self.assertEqual(answer["report"]["findings"], [])

    def test_followup_requires_both_reason_and_test_and_cannot_replace_baseline(self):
        reason = "Check charge normalization"
        answer, requests = converse(
            new_session(scope_mode="exploratory"),
            message(tool("a", "physics_plan", goal="inspect", inputs={})),
            message(tool("b", "physics_run", task="inspect", inputs={}, reason=reason)),
            message(tool("c", "physics_run", task="inspect", inputs={}, reason=reason,
                         test="Read the field representations")),
            message(),
        )
        self.assertIn("provide both reason", requests[0]["instructions"])
        self.assertEqual(answer["trace"][1]["status"], "error")
        self.assertNotIn(reason, repr(answer["trace"]))
        report = answer["report"]
        self.assertEqual(len(report["findings"]), 1)
        self.assertEqual(report["findings"][0]["reason"], reason)
        self.assertEqual(report["research_status"], "partial")

    def test_withheld_tool_output_is_retained_only_locally(self):
        answer, requests = converse(
            new_session(),
            message(tool("a", "physics_plan", goal="gauge", inputs={})),
            message(tool("b", "physics_run", task="gauge", inputs={})),
            message(),
            max_tool_bytes=256,
        )
        self.assertEqual(answer["trace"][-1]["reason"],
                         "result_too_large_request_a_smaller_calculation")
        self.assertNotIn("41/6", repr(requests))
        self.assertIn("41/6", repr(answer["report"]["findings"]))

    def test_transport_limits_and_failure_still_return_the_local_report(self):
        pending = message(tool("a", "physics_report_plan"))
        cases = [
            (pending, dict(max_turns=1), "turn_limit"),
            (message(tool("a", "physics_catalog"), tool("b", "physics_report_review")),
             dict(max_calls=1), "tool_call_limit"),
            (RuntimeError("secret"), {}, "client_request_failed"),
        ]
        for reply, options, reason in cases:
            with self.subTest(reason=reason):
                answer, requests = converse(new_session(), reply, **options)
                self.assertEqual(answer["reason"], reason)
                self.assertEqual(answer["report"]["stop_reason"], reason)
                self.assertEqual(len(requests), 1)
                self.assertNotIn("secret", repr(answer))
                if reason.endswith("_limit"):
                    self.assertEqual(answer["report"]["research_status"], "budget_exhausted")

    def test_unplanned_session_rejected_before_contacting_client(self):
        client = Mock()
        with self.assertRaises(ValueError):
            run_responses(client, model="offline", prompt="question",
                          report_session=SimpleNamespace(planned=False))
        client.responses.create.assert_not_called()

    def test_report_generation_failure_is_separate_and_private(self):
        session = Mock(planned=True)
        session.tools_catalog.return_value = []
        session.generate.side_effect = ValueError("secret")
        answer, requests = converse(session, message())
        self.assertEqual(len(requests), 1)
        self.assertEqual(answer["status"], "complete")
        self.assertEqual(answer["report"]["report_status"], "invalid")
        self.assertNotIn("secret", repr(answer))
        session.generate.assert_called_once_with(stop_reason="answered")
