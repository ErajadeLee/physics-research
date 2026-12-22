# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exercise the local MCP wire format and the actual dispatch catalog."""
from io import BytesIO
import json
from pathlib import Path
import subprocess
import sys
from threading import Event
import unittest

from physics_dispatch import mcp_server as mcp


def packet(rid, method, **params):
    data = dict(jsonrpc="2.0",method=method,params=params)
    if rid is not None:
        data["id"] = rid
    return json.dumps(data,ensure_ascii=False).encode("utf-8")+b"\n"


def handshake(version="2025-06-18"):
    return packet(0,"initialize",protocolVersion=version,capabilities={},
                  clientInfo={"name":"test-client","version":"1"})+packet(None,"notifications/initialized")


def call(rid, **arguments):
    return packet(rid,"tools/call",name="example",arguments=arguments)


def catalog():
    return [{"type":"function", "name":"example", "description":"计算结果",
             "parameters":{"type":"object","properties":{"value":{"type":"string"}}}}]


def exchange(wire, invoke=lambda name,args:dict(status="complete",**args)):
    target = BytesIO()
    mcp.serve(wire if hasattr(wire,"readline") else BytesIO(wire),target,catalog=catalog,invoke=invoke)
    return [json.loads(line) for line in target.getvalue().splitlines()]


class PhysicsMcp(unittest.TestCase):
    def test_handshake_and_schema(self):
        out = exchange(handshake()+packet("l","tools/list")+call("r",value="耦合\n运行"))
        self.assertEqual(out[0]["result"]["protocolVersion"],"2025-06-18")
        self.assertEqual(out[1]["result"]["tools"][0]["inputSchema"],catalog()[0]["parameters"])
        result = out[-1]["result"]
        self.assertEqual(result["structuredContent"],json.loads(result["content"][0]["text"]))
        self.assertFalse(result["isError"])
        self.assertEqual(result["structuredContent"]["value"],"耦合\n运行")

    def test_old_client_text_only(self):
        out = exchange(handshake("2025-03-26")+call(2))
        self.assertNotIn("structuredContent",out[1]["result"])
        self.assertEqual(exchange(handshake("noversion"))[0]["result"]["protocolVersion"],"2025-11-25")

    def test_modern_direct_call(self):
        meta = {mcp.PREFIX+"protocolVersion":mcp.MODERN,mcp.PREFIX+"clientCapabilities":{}}
        wire = (packet(0,"server/discover",_meta=meta)+packet(1,"tools/list",_meta=meta)
                +packet(2,"tools/call",name="example",_meta=meta))
        results = {r["id"]:r["result"] for r in exchange(wire)}
        self.assertIn(mcp.MODERN,results[0]["supportedVersions"])
        self.assertEqual(results[2]["resultType"],"complete")
        self.assertTrue(results[1]["tools"])
        meta[mcp.PREFIX+"protocolVersion"]="future"
        errors = exchange(packet(0,"tools/list",_meta=meta)+packet(1,"server/discover"))
        self.assertEqual([e["error"]["code"] for e in errors],[-32022,-32602])

    def test_protocol_errors(self):
        wire=(packet(4,"tools/list")+handshake()+packet(1,"tools/call",name="exec")
              +packet(2,"tools/call",name="example",arguments=[])
              +packet(3,"tools/list",cursor="bad")+packet(5,"other")
              +packet(None,"notifications/ignored")+packet(6,"ping"))
        out=exchange(wire)
        self.assertEqual([x["error"]["code"] for x in out if "error" in x],
                         [-32002,-32602,-32602,-32602,-32601])
        self.assertEqual(out[-1]["result"],{})

    def test_input_limits_and_recovery(self):
        wire = (b'x'*(mcp.MAX_INPUT*2)+b'\n'+b'{\xff}\n'+b'{"a":1,"a":2}\n'
                +b'{"id":1e900}\n'+b'{"id":NaN}\n'+b'{"id":"\\ud800"}\n'
                +handshake()+packet("ok","ping"))
        out = exchange(wire)
        self.assertEqual([x["error"]["code"] for x in out[:-2]],[-32600]+[-32700]*5)
        self.assertEqual(out[-1]["id"],"ok")

    def test_faults_and_limits(self):
        def invalid(name,args):
            raise ValueError("Parameter missing")
        r=exchange(handshake()+call(1),invalid)[1]["result"]
        self.assertTrue(r["isError"])
        self.assertEqual(r["structuredContent"]["message"],"Parameter missing")
        for bad in (float("inf"),"x"*mcp.MAX_OUTPUT):
            r=exchange(handshake()+call(2),lambda n,a:{"value":bad})[1]
            self.assertEqual(r["error"]["code"],-32603)

    def test_cancel_while_busy(self):
        arrived, resume = Event(), Event()
        class Stream(BytesIO):
            def readline(self,*args):
                line=super().readline(*args)
                if b'notifications/cancelled' in line:
                    if not arrived.wait(5):
                        raise RuntimeError("No worker")
                if not line:
                    resume.set()
                return line
        def compute(name,args):
            arrived.set()
            resume.wait(5)
            return {"status":"complete"}
        wire=handshake()+call(1)+packet(None,"notifications/cancelled",requestId=1)+packet(2,"ping")
        self.assertEqual([r["id"] for r in exchange(Stream(wire), compute)],[0,2])

    def test_queue_limit(self):
        release = Event()
        class Stream(BytesIO):
            def readline(self,*args):
                line = super().readline(*args)
                if not line:
                    release.set()
                return line
        def compute(name,args):
            release.wait(5)
            return {"status":"complete"}
        wire = handshake()+b"".join(call(i) for i in range(1,mcp.MAX_PENDING+2))
        messages = exchange(Stream(wire),compute)
        self.assertEqual(messages[1]["error"]["code"],-32000)
        self.assertEqual(messages[1]["id"],mcp.MAX_PENDING+1)
        self.assertEqual([r["id"] for r in messages[2:]],list(range(1,mcp.MAX_PENDING+1)))

    def test_numeric_request_with_open_stdin(self):
        # communicate(input=...) closes the pipe, masking a Windows import stall.
        from concurrent.futures import ThreadPoolExecutor
        args = [sys.executable,"-B","-m","physics_dispatch.mcp_server"]
        with subprocess.Popen(args,cwd=Path(__file__).resolve().parents[1],
                              stdin=subprocess.PIPE,stdout=subprocess.PIPE,
                              stderr=subprocess.PIPE) as proc, ThreadPoolExecutor(1) as reader:
            def ask(message):
                proc.stdin.write(message)
                proc.stdin.flush()
                line = reader.submit(proc.stdout.readline).result(timeout=45)
                return json.loads(line)
            try:
                self.assertEqual(ask(handshake())["id"],0)
                req = dict(task="quadratic-box",inputs={"example":"box-flat"})
                reply = ask(packet(1,"tools/call",name="physics_run",arguments=req))
                answer = reply["result"]["structuredContent"]
                self.assertEqual(answer["status"],"complete")
                self.assertTrue(answer["summary"]["certificate"]["global"])
                self.assertEqual(ask(packet(2,"ping"))["id"],2)
            finally:
                proc.stdin.close()
                try:
                    proc.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    proc.kill()
                    proc.wait()

    def test_real_catalog_subprocess(self):
        wire=handshake()+packet(1,"tools/list")+packet(2,"tools/call",name="physics_catalog",arguments={})
        wire+=packet(3,"tools/call",name="physics_plan",arguments={"goal":"gauge"})
        wire+=packet(4,"tools/call",name="physics_example",arguments={"name":"trace"})
        wire+=packet(5,"tools/call",name="physics_run",arguments={"task":"gauge","inputs":{"example":"sm-gauge"}})
        proc=subprocess.run([sys.executable,"-B","-m","physics_dispatch.mcp_server"],
                            cwd=Path(__file__).resolve().parents[1],input=wire,
                            stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=45)
        self.assertEqual(proc.returncode,0,proc.stderr.decode("utf-8","replace"))
        hello, listing, response, plan, example, gauge = [json.loads(line) for line in proc.stdout.splitlines()]
        self.assertIn("tools",hello["result"]["capabilities"])
        self.assertIn("physics_catalog",[x["name"] for x in listing["result"]["tools"]])
        self.assertFalse(response["result"]["isError"])
        self.assertIn("gauge",response["result"]["structuredContent"]["tasks"])
        self.assertEqual(plan["result"]["structuredContent"]["missing"],["model"])
        self.assertTrue(example["result"]["structuredContent"]["illustrative"])
        self.assertEqual(gauge["result"]["structuredContent"]["summary"]["coefficients"]["Y"],"41/6")
