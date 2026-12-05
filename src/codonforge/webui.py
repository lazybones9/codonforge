"""A dependency-free local web UI for CodonForge.

The module ships a single-page interface and a small JSON API.  It only uses
the Python standard library, so ``codonforge ui`` works in the same
zero-dependency environment as the command-line tool.  The server binds to
loopback by default and never reads user-supplied file paths.
"""

from __future__ import annotations

import json
import sys
import threading
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from importlib import resources
from typing import Any, Dict, List, Mapping, Optional, Tuple
from urllib.parse import urlparse

from . import __version__
from .constraints import (
    COMMON_ENZYMES,
    DEFAULT_ENZYME_NAMES,
    ConstraintConfig,
    gc_windows,
    scan,
)
from .genetic_code import normalize_dna
from .optimize import OptimizeConfig, optimize
from .tables import BUILTIN_TABLES, list_tables, load_table

MAX_BODY_BYTES = 2_000_000
DEFAULT_GC = {"ecoli": 0.50, "human": 0.55, "yeast": 0.38}
MAX_PROFILE_POINTS = 240


class ApiError(ValueError):
    """An error caused by invalid request data (HTTP 400)."""


# --------------------------------------------------------------------------- #
# request parsing
# --------------------------------------------------------------------------- #
def _clean_sequence(raw: object) -> str:
    """Strip FASTA headers and whitespace from a pasted sequence."""
    if not isinstance(raw, str):
        raise ApiError("sequence must be a string")
    lines: List[str] = []
    for line in raw.splitlines():
        text = line.strip()
        if not text or text.startswith(">"):
            continue
        lines.append("".join(text.split()))
    sequence = "".join(lines).upper().replace("U", "T")
    if not sequence:
        raise ApiError("请输入 DNA 或蛋白质序列")
    return sequence


def _number(
    payload: Mapping[str, Any],
    key: str,
    default: float,
    *,
    minimum: Optional[float] = None,
    maximum: Optional[float] = None,
) -> float:
    value = payload.get(key, default)
    if value is None or value == "":
        return default
    try:
        number = float(value)
    except (TypeError, ValueError) as exc:
        raise ApiError(f"{key} 必须是数字") from exc
    if minimum is not None and number < minimum:
        raise ApiError(f"{key} 不能小于 {minimum}")
    if maximum is not None and number > maximum:
        raise ApiError(f"{key} 不能大于 {maximum}")
    return number


def _integer(
    payload: Mapping[str, Any],
    key: str,
    default: int,
    *,
    minimum: int,
    maximum: int,
) -> int:
    value = payload.get(key, default)
    try:
        number = int(value)
    except (TypeError, ValueError) as exc:
        raise ApiError(f"{key} 必须是整数") from exc
    if not minimum <= number <= maximum:
        raise ApiError(f"{key} 必须在 {minimum} 到 {maximum} 之间")
    return number


def _host(payload: Mapping[str, Any]) -> str:
    key = str(payload.get("host", "ecoli")).strip().lower()
    if key not in BUILTIN_TABLES:
        choices = "、".join(sorted(BUILTIN_TABLES))
        raise ApiError(f"未知宿主 '{key}'，可选：{choices}")
    return key


def _gc_target(payload: Mapping[str, Any]) -> Optional[float]:
    value = payload.get("gc", 0.50)
    if value is None or value == "" or str(value).lower() in {"none", "off"}:
        return None
    return _number(payload, "gc", 0.50, minimum=0.0, maximum=1.0)


def _constraint_config(payload: Mapping[str, Any]) -> ConstraintConfig:
    avoid_sites = bool(payload.get("avoid_enzymes", True))
    return ConstraintConfig(
        gc_target=_gc_target(payload),
        gc_tolerance=_number(payload, "gc_tolerance", 0.05, minimum=0.0, maximum=0.5),
        window=_integer(payload, "window", 60, minimum=3, maximum=1000),
        window_tolerance=_number(payload, "window_tolerance", 0.20, minimum=0.0, maximum=0.5),
        max_homopolymer=_integer(payload, "max_run", 6, minimum=2, maximum=100),
        enzymes=DEFAULT_ENZYME_NAMES if avoid_sites else (),
        avoid_shine_dalgarno=bool(payload.get("avoid_sd", True)),
    )


def _optimize_config(payload: Mapping[str, Any], config: ConstraintConfig) -> OptimizeConfig:
    return OptimizeConfig(
        gc_target=config.gc_target,
        gc_tolerance=config.gc_tolerance,
        window=config.window,
        window_tolerance=config.window_tolerance,
        max_homopolymer=config.max_homopolymer,
        enzymes=config.enzymes,
        avoid_shine_dalgarno=config.avoid_shine_dalgarno,
        beam_width=_integer(payload, "beam", 128, minimum=1, maximum=2048),
        add_stop=bool(payload.get("add_stop", True)),
    )


# --------------------------------------------------------------------------- #
# API payloads
# --------------------------------------------------------------------------- #
def _dna_metrics(dna: str, table, config: ConstraintConfig) -> Dict[str, Any]:
    metrics = scan(dna, config)
    metrics.update(
        {
            "cai": round(table.cai(dna), 6),
            "gc3s": round(table.gc3s(dna), 6),
            "enc": table.enc(dna),
        }
    )
    return metrics


def _gc_profile(dna: str, window: int, bounds: Optional[Tuple[float, float]]) -> Dict[str, Any]:
    points = gc_windows(dna, window)
    step = max(1, len(points) // MAX_PROFILE_POINTS)
    sampled = points[::step]
    return {
        "window": window,
        "lo": bounds[0] if bounds else None,
        "hi": bounds[1] if bounds else None,
        "points": [[int(point["start"]), round(float(point["gc"]), 5)] for point in sampled],
    }


def api_meta() -> Dict[str, Any]:
    return {
        "tool": "codonforge",
        "version": __version__,
        "tables": list_tables(),
        "enzymes": [enzyme.name for enzyme in COMMON_ENZYMES],
        "defaults": {
            "host": "ecoli",
            "gc": DEFAULT_GC,
            "gc_tolerance": 0.05,
            "window": 60,
            "window_tolerance": 0.20,
            "max_run": 6,
            "beam": 128,
            "avoid_enzymes": True,
            "avoid_sd": True,
        },
    }


def api_optimize(payload: Mapping[str, Any]) -> Dict[str, Any]:
    sequence = _clean_sequence(payload.get("sequence"))
    host = _host(payload)
    config = _constraint_config(payload)
    optimize_config = _optimize_config(payload, config)
    table = load_table(host)

    input_type = str(payload.get("input_type", "auto")).strip().lower()
    if input_type not in {"auto", "dna", "protein"}:
        raise ApiError("input_type 必须是 auto、dna 或 protein")
    is_protein = {"auto": None, "dna": False, "protein": True}[input_type]

    result = optimize(sequence, table, optimize_config, is_protein=is_protein)
    payload_result = result.to_dict(include_sequence=True)
    payload_result["gc3s"] = result.metrics.get("gc3s")
    payload_result["enc"] = result.metrics.get("enc")

    kind = str(result.metrics.get("input_kind", "protein"))
    input_info: Dict[str, Any] = {
        "kind": kind,
        "length": len(sequence),
        "protein_length": len(result.protein),
    }
    if kind == "dna":
        input_info["metrics"] = _dna_metrics(normalize_dna(sequence), table, config)

    return {
        "host": {"key": host, "label": BUILTIN_TABLES[host]},
        "input": input_info,
        "result": payload_result,
        "gc_profile": _gc_profile(result.dna, config.window, config.window_bounds),
        "protein_ok": bool(result.metrics.get("protein_ok", True)),
    }


def api_check(payload: Mapping[str, Any]) -> Dict[str, Any]:
    sequence = _clean_sequence(payload.get("sequence"))
    if not all(base in "ACGT" for base in sequence):
        raise ApiError("约束扫描需要 DNA 序列（仅含 A/C/G/T）")
    host = _host(payload)
    config = _constraint_config(payload)
    table = load_table(host)
    dna = normalize_dna(sequence)
    metrics = _dna_metrics(dna, table, config)
    return {
        "host": {"key": host, "label": BUILTIN_TABLES[host]},
        "input": {"kind": "dna", "length": len(dna), "metrics": metrics},
        "gc_profile": _gc_profile(dna, config.window, config.window_bounds),
    }


# --------------------------------------------------------------------------- #
# HTTP server
# --------------------------------------------------------------------------- #
def _index_html() -> str:
    return resources.files("codonforge.web").joinpath("index.html").read_text(encoding="utf-8")


class _Handler(BaseHTTPRequestHandler):
    server_version = f"CodonForgeUI/{__version__}"
    protocol_version = "HTTP/1.1"

    def handle(self) -> None:
        # Browsers close idle keep-alive connections without a request line;
        # that is normal and should not print a traceback in the terminal.
        try:
            super().handle()
        except (ConnectionResetError, ConnectionAbortedError, BrokenPipeError):
            return

    def do_GET(self) -> None:  # noqa: N802 - http.server API
        path = urlparse(self.path).path
        if path in ("/", "/index.html"):
            self._send(200, "text/html; charset=utf-8", _index_html().encode("utf-8"))
        elif path == "/api/meta":
            self._send_json(200, api_meta())
        elif path == "/favicon.ico":
            self._send(204, "image/x-icon", b"")
        else:
            self._send_json(404, {"error": "not found"})

    def do_POST(self) -> None:  # noqa: N802 - http.server API
        path = urlparse(self.path).path
        routes = {
            "/api/optimize": api_optimize,
            "/api/check": api_check,
        }
        handler = routes.get(path)
        if handler is None:
            self._send_json(404, {"error": "not found"})
            return
        try:
            payload = self._read_json()
            self._send_json(200, handler(payload))
        except ApiError as exc:
            self._send_json(400, {"error": str(exc)})
        except (ValueError, RuntimeError) as exc:
            self._send_json(400, {"error": str(exc)})
        except OSError as exc:
            self._send_json(500, {"error": f"服务器错误: {exc}"})
        except Exception as exc:  # pragma: no cover - last-resort guard
            self._send_json(500, {"error": f"未预期的错误: {exc}"})

    def _read_json(self) -> Dict[str, Any]:
        try:
            length = int(self.headers.get("Content-Length") or 0)
        except ValueError as exc:
            raise ApiError("无效的 Content-Length") from exc
        if length <= 0:
            raise ApiError("请求体为空")
        if length > MAX_BODY_BYTES:
            raise ApiError("请求体过大")
        raw = self.rfile.read(length)
        try:
            payload = json.loads(raw.decode("utf-8"))
        except (UnicodeDecodeError, json.JSONDecodeError) as exc:
            raise ApiError("请求体不是合法的 JSON") from exc
        if not isinstance(payload, dict):
            raise ApiError("请求体必须是 JSON 对象")
        return payload

    def _send_json(self, status: int, payload: Mapping[str, Any]) -> None:
        body = json.dumps(payload, ensure_ascii=False).encode("utf-8")
        self._send(status, "application/json; charset=utf-8", body)

    def _send(self, status: int, content_type: str, body: bytes) -> None:
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        if body:
            self.wfile.write(body)

    def log_message(self, format: str, *args: Any) -> None:
        # Keep the terminal quiet; errors are returned to the browser as JSON.
        return


def serve(host: str = "127.0.0.1", port: int = 8000, open_browser: bool = True) -> int:
    """Start the local UI and block until interrupted."""
    if not 0 <= port <= 65535:
        print("error: port must be between 0 and 65535", file=sys.stderr)
        return 2
    try:
        httpd = ThreadingHTTPServer((host, port), _Handler)
    except OSError as exc:
        print(f"error: cannot start server on {host}:{port} ({exc})", file=sys.stderr)
        print("hint: choose another port with --port", file=sys.stderr)
        return 1

    httpd.daemon_threads = True
    bound_port = httpd.server_address[1]
    url = f"http://{host}:{bound_port}/"
    print(f"CodonForge UI {__version__}")
    print(f"  本地地址: {url}")
    print("  按 Ctrl+C 停止")
    sys.stdout.flush()

    if open_browser:
        threading.Timer(0.4, lambda: webbrowser.open(url)).start()

    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print("\n已停止")
    finally:
        httpd.server_close()
    return 0
