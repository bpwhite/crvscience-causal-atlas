#!/usr/bin/env python3
"""Optional local HTTP sidecar bridging Google DeepMind CellGemma (google/cellgemma-e4b) to Causal Atlas.

This script is completely optional: Causal Atlas compiles and runs 100% standalone in pure Rust
without Python. Run this helper only when you want live local GPU/CPU inference via Hugging Face
Transformers (`pip install torch transformers`).

Model license: Apache-2.0 (google/cellgemma-e4b)
Sidecar license: GPL-3.0-or-later (CRV Science Network)
"""

from __future__ import annotations

import argparse
import json
import sys
from http.server import BaseHTTPRequestHandler, HTTPServer
from typing import Any


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Optional CellGemma (google/cellgemma-e4b) local HTTP inference sidecar for Causal Atlas"
    )
    parser.add_argument("--host", default="127.0.0.1", help="Bind address (default: 127.0.0.1)")
    parser.add_argument("--port", type=int, default=8765, help="Bind port (default: 8765)")
    parser.add_argument(
        "--model-id",
        default="google/cellgemma-e4b",
        help="Hugging Face model repository or local checkpoint directory",
    )
    parser.add_argument(
        "--dtype",
        default="bfloat16",
        choices=["bfloat16", "float16", "float32"],
        help="Model weights precision (default: bfloat16)",
    )
    return parser.parse_args()


def load_cellgemma(model_id: str, dtype_name: str) -> tuple[Any, Any, Any]:
    import torch
    from transformers import AutoModelForCausalLM, AutoTokenizer

    dtype_map = {
        "bfloat16": torch.bfloat16,
        "float16": torch.float16,
        "float32": torch.float32,
    }
    dtype = dtype_map[dtype_name]
    tokenizer = AutoTokenizer.from_pretrained(model_id)
    model = AutoModelForCausalLM.from_pretrained(
        model_id,
        torch_dtype=dtype,
        device_map="auto",
    )
    model.eval()
    return torch, tokenizer, model


def make_handler(model_id: str, torch_mod: Any, tokenizer: Any, model: Any):
    class CellGemmaHandler(BaseHTTPRequestHandler):
        def _send_json(self, code: int, payload: dict[str, Any]) -> None:
            raw = json.dumps(payload).encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Content-Length", str(len(raw)))
            self.end_headers()
            self.wfile.write(raw)

        def do_GET(self) -> None:
            if self.path.rstrip("/") == "/health":
                self._send_json(200, {"status": "ok", "model_id": model_id})
            else:
                self._send_json(404, {"error": "Not found; use GET /health or POST /predict"})

        def do_POST(self) -> None:
            if self.path.rstrip("/") != "/predict":
                self._send_json(404, {"error": "Not found; use POST /predict"})
                return
            try:
                length = int(self.headers.get("Content-Length", "0"))
                body = self.rfile.read(length).decode("utf-8")
                req = json.loads(body)
                prompt = str(req.get("prompt", "")).strip()
                if not prompt:
                    self._send_json(400, {"error": "Missing non-empty 'prompt' field"})
                    return
                max_new_tokens = max(16, min(2048, int(req.get("max_new_tokens", 256))))

                inputs = tokenizer(prompt, return_tensors="pt", add_special_tokens=False)
                inputs = {k: v.to(model.device) for k, v in inputs.items()}
                with torch_mod.no_grad():
                    out = model.generate(
                        **inputs,
                        max_new_tokens=max_new_tokens,
                        do_sample=False,
                    )
                input_len = int(inputs["input_ids"].shape[-1])
                generated = out[0][input_len:]
                generated_text = tokenizer.decode(generated, skip_special_tokens=True).strip()
                self._send_json(
                    200,
                    {
                        "model_id": model_id,
                        "perturbagen": req.get("perturbagen"),
                        "kind": req.get("kind"),
                        "cell_context": req.get("cell_context"),
                        "dose_or_condition": req.get("dose_or_condition"),
                        "smiles": req.get("smiles"),
                        "decoder_dataset": req.get("decoder_dataset"),
                        "generated_text": generated_text,
                    },
                )
            except Exception as exc:  # noqa: BLE001
                self._send_json(500, {"error": str(exc)})

        def log_message(self, format: str, *args: Any) -> None:  # noqa: A002
            sys.stderr.write(f"[cellgemma-sidecar] {format % args}\n")

    return CellGemmaHandler


def main() -> None:
    args = parse_args()
    print(f"Loading {args.model_id} ({args.dtype})...", file=sys.stderr)
    torch_mod, tokenizer, model = load_cellgemma(args.model_id, args.dtype)
    server = HTTPServer(
        (args.host, args.port),
        make_handler(args.model_id, torch_mod, tokenizer, model),
    )
    print(
        f"CellGemma HTTP sidecar listening at http://{args.host}:{args.port}/predict",
        file=sys.stderr,
    )
    server.serve_forever()


if __name__ == "__main__":
    main()
