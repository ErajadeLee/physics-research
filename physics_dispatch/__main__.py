# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Local, network-free entry for agent-driven physics tasks."""
import argparse
import json
from pathlib import Path
import sys

from physics_core import read_model_document, ResourceLimit
from .api import invoke, tools_catalog


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    commands=parser.add_subparsers(dest="command",required=True)
    commands.add_parser("catalog", help="List local calculation tasks and examples.")
    commands.add_parser("tools", help="Display the tool schemas for AI clients.")
    commands.add_parser("example", help="Show the inputs of a named example.").add_argument("name")
    for name in ("plan","run"):
        help_text = "Check inputs and steps without computing." if name == "plan" else "Execute one task locally."
        s=commands.add_parser(name,allow_abbrev=False,help=help_text)
        s.add_argument("task")
        group=s.add_mutually_exclusive_group()
        group.add_argument("--inputs",type=Path,help="JSON object with named task inputs")
        group.add_argument("--example",help="Explicitly use an illustrative case")
        if name=="run":
            s.add_argument("--full",action="store_true")
            s.add_argument("--out",type=Path,help="Create a new full receipt. Existing files are preserved.")
    req=commands.add_parser("call",help="Read a single {name,arguments} object on stdin")
    report=commands.add_parser("report", help="Plan or run a local research contract, without an API request.")
    spec=report.add_mutually_exclusive_group(required=True)
    spec.add_argument("--inputs",type=Path,help="Research contract or replay.json")
    spec.add_argument("--model",type=Path,help="Field table for a baseline study")
    output=report.add_mutually_exclusive_group()
    output.add_argument("--plan-only",action="store_true",help="Inspect applicability and missing inputs.")
    output.add_argument("--out",type=Path,help="Write a report and its evidence to a new directory.")
    report.add_argument("--language", choices=("en", "zh", "both"), default="en",
                        help="Language of the exported HTML and Markdown views (default: en).")
    commands.add_parser("report-verify",help="Validate a local research directory.").add_argument("directory",type=Path)
    args=parser.parse_args(argv)
    try:
        if args.command=="report":
            from .reporting.bundle import run_local
            settings=read_model_document(args.inputs) if args.inputs else {"model":read_model_document(args.model)}
            out=run_local(settings,plan_only=args.plan_only,directory=args.out,language=args.language)
        elif args.command=="report-verify":
            from .reporting.bundle import verify_directory
            out=verify_directory(args.directory)
        elif args.command=="tools":
            out=tools_catalog()
        elif args.command=="catalog":
            out=invoke("physics_catalog",{})
        elif args.command=="example":
            out=invoke("physics_example",{"name":args.name})
        elif args.command=="call":
            def unique(pairs):
                if len(dict(pairs))!=len(pairs):
                    raise ValueError("Duplicate JSON key.")
                return dict(pairs)
            raw=sys.stdin.buffer.read(2_000_001)
            if len(raw)>2_000_000:
                raise ValueError("Request too large.")
            obj=json.loads(raw.decode("utf-8-sig"),object_pairs_hook=unique)
            if not isinstance(obj,dict) or set(obj)!={"name","arguments"}:
                raise ValueError("Use a single {name, arguments} object.")
            out=invoke(obj["name"],obj["arguments"])
        else:
            d=read_model_document(args.inputs) if args.inputs else ({"example":args.example} if args.example else {})
            if args.command=="plan":
                out=invoke("physics_plan",dict(goal=args.task,inputs=d))
            else:
                out=invoke("physics_run",dict(task=args.task,inputs=d,detail="full" if args.full or args.out else "summary"))
                if args.out:
                    payload=json.dumps(out,indent=2,ensure_ascii=False,allow_nan=False)+"\n"
                    with args.out.open("x",encoding="utf8") as stream:
                        stream.write(payload)
                    out["receipt_file"]=str(args.out.resolve())
                    if not args.full:
                        out.pop("reports",None)
                        out.pop("inputs",None)
        print(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False))
        return 2 if isinstance(out,dict) and out.get("status")=="error" else 0
    except (OSError,ValueError,TypeError,UnicodeError,KeyError,ImportError,ResourceLimit,ArithmeticError,RecursionError) as exc:
        print(json.dumps(dict(status="error",message=str(exc)),ensure_ascii=False),file=sys.stderr)
        return 2


if __name__=="__main__":
    raise SystemExit(main())
