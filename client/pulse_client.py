#!/usr/bin/env python3
"""Thin Python client for the pulse table-compilation service.

Can be used as a library (PulseClient) or as a CLI:

    python3 -I client/pulse_client.py compile --delay 1 --period 8 \
        --target 700,0,1100,0,300,0,-100,0 --range 1000
    python3 -I client/pulse_client.py query --delay 2
    python3 -I client/pulse_client.py active
    python3 -I client/pulse_client.py health

The service itself is implemented in C++ (service/server.cpp) and links the
C++ solving library; this client only speaks the JSON HTTP API.
"""
import argparse
import json
import sys
import urllib.request


class PulseClient:
    def __init__(self, base_url="http://127.0.0.1:8080", timeout=60):
        self.base = base_url.rstrip("/")
        self.timeout = timeout

    def _call(self, method, path, payload=None):
        data = json.dumps(payload).encode() if payload is not None else None
        headers = {"Content-Type": "application/json"} if data is not None else {}
        req = urllib.request.Request(self.base + path, data=data, headers=headers,
                                     method=method)
        with urllib.request.urlopen(req, timeout=self.timeout) as r:
            return json.loads(r.read().decode())

    def health(self):
        return self._call("GET", "/healthz")

    def active(self):
        return self._call("GET", "/api/v1/active")

    def compile(self, delay, target, range_mv, period=None):
        payload = {"delay": delay, "target": list(target), "range_mv": range_mv}
        if period is not None:
            payload["period"] = period
        else:
            payload["period"] = len(target)
        return self._call("POST", "/api/v1/compile", payload)

    def query(self, delay):
        return self._call("POST", "/api/v1/query", {"delay": delay})

    def install(self, delay, table, target):
        return self._call("POST", "/api/v1/install",
                          {"delay": delay, "table": list(table),
                           "target": list(target)})

    def swap(self, delay, table, target, leakage=0.0, cells_per_beat=16,
             mode="cold", cycles=40, peak_limit_mv=0.0, error_limit_mv=0.0):
        payload = {
            "delay": delay,
            "leakage": leakage,
            "cells_per_beat": cells_per_beat,
            "mode": mode,
            "cycles": cycles,
            "table": list(table),
            "target": list(target),
            "peak_limit_mv": peak_limit_mv,
            "error_limit_mv": error_limit_mv,
        }
        return self._call("POST", "/api/v1/swap", payload)


def _parse_ints(s):
    return [int(x) for x in s.split(",") if x.strip() != ""]


def main(argv=None):
    ap = argparse.ArgumentParser(description="Pulse table compiler client")
    ap.add_argument("--base-url", default="http://127.0.0.1:8080")
    sub = ap.add_subparsers(dest="cmd", required=True)

    sub.add_parser("health")
    sub.add_parser("active")

    pc = sub.add_parser("compile")
    pc.add_argument("--delay", type=int, required=True)
    pc.add_argument("--period", type=int, default=None)
    pc.add_argument("--target", required=True, help="comma-separated integer mV")
    pc.add_argument("--range", type=int, required=True, help="symmetric +/- mV")

    q = sub.add_parser("query")
    q.add_argument("--delay", type=int, required=True)

    ins = sub.add_parser("install")
    ins.add_argument("--delay", type=int, required=True)
    ins.add_argument("--table", required=True)
    ins.add_argument("--target", required=True)

    swp = sub.add_parser("swap")
    swp.add_argument("--delay", type=int, required=True)
    swp.add_argument("--table", required=True, help="comma-separated integer mV")
    swp.add_argument("--target", required=True)
    swp.add_argument("--leakage", type=float, default=0.0,
                     help="shunt conductance sigma in [0,2]")
    swp.add_argument("--cells-per-beat", type=int, default=16, choices=[16, 32])
    swp.add_argument("--mode", choices=["direct", "cold"], default="cold")
    swp.add_argument("--cycles", type=int, default=40)
    swp.add_argument("--peak-limit", type=float, required=True)
    swp.add_argument("--error-limit", type=float, required=True)

    args = ap.parse_args(argv)
    cli = PulseClient(args.base_url)
    if args.cmd == "health":
        out = cli.health()
    elif args.cmd == "active":
        out = cli.active()
    elif args.cmd == "compile":
        out = cli.compile(args.delay, _parse_ints(args.target), args.range,
                          args.period)
    elif args.cmd == "query":
        out = cli.query(args.delay)
    elif args.cmd == "install":
        out = cli.install(args.delay, _parse_ints(args.table),
                          _parse_ints(args.target))
    elif args.cmd == "swap":
        out = cli.swap(args.delay, _parse_ints(args.table),
                       _parse_ints(args.target),
                       leakage=args.leakage,
                       cells_per_beat=args.cells_per_beat,
                       mode=args.mode, cycles=args.cycles,
                       peak_limit_mv=args.peak_limit,
                       error_limit_mv=args.error_limit)
    print(json.dumps(out, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
