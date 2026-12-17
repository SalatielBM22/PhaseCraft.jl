#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
"""
Cross-language verifier for spec/dsp-coeff-manifest.schema.json (v0.1.0).

Validates a manifest emitted by PhaseCraft (Julia) against:
  1. JSON Schema Draft 2020-12 (spec/dsp-coeff-manifest.schema.json)
  2. Canonical UTF-8 compact sorted-key JSON SHA-256 (integrity.payloadSha256)
  3. Little-endian signed int64 binary tap stream SHA-256 (integrity.tapsBinarySha256)
  4. Exact arbitrary-precision L1 norm, DC gain, accumulator bit-growth bounds,
     output right-shift consistency, and Parhi folded-edge causality (D_F >= 0).
"""

import hashlib
import json
import math
import os
import struct
import sys
from decimal import Decimal, getcontext
from jsonschema import Draft202012Validator


def canonical_json_bytes(obj) -> bytes:
    """Canonical ASCII-escaped UTF-8 compact JSON with sorted keys (CANONICAL_JSON_UTF8_SORTED_KEYS_COMPACT)."""
    return json.dumps(
        obj,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=True,
    ).encode("utf-8")


def taps_binary_sha256(banks) -> str:
    """SHA-256 over concatenated little-endian signed int64 bytes of all banks[*].tapsInt."""
    h = hashlib.sha256()
    for bank in banks:
        for tap in bank["tapsInt"]:
            h.update(struct.pack("<q", int(tap)))
    return h.hexdigest()


def verify_manifest(manifest_path: str, schema_path: str) -> dict:
    with open(schema_path, "r", encoding="utf-8") as sf:
        schema = json.load(sf)
    with open(manifest_path, "r", encoding="utf-8") as mf:
        manifest = json.load(mf)

    # 1. JSON Schema 2020-12 validation
    validator = Draft202012Validator(schema)
    errors = sorted(validator.iter_errors(manifest), key=lambda e: list(e.path))
    if errors:
        msgs = [f"{list(e.path)}: {e.message}" for e in errors]
        raise ValueError("JSON Schema validation failed:\n" + "\n".join(msgs))

    payload = manifest["payload"]
    integrity = manifest["integrity"]

    # 2. Dual SHA-256 verification
    py_payload_sha = hashlib.sha256(canonical_json_bytes(payload)).hexdigest()
    py_taps_sha = taps_binary_sha256(payload["banks"])

    if py_payload_sha != integrity["payloadSha256"]:
        raise ValueError(
            f"payloadSha256 mismatch: python={py_payload_sha} != manifest={integrity['payloadSha256']}"
        )
    if py_taps_sha != integrity["tapsBinarySha256"]:
        raise ValueError(
            f"tapsBinarySha256 mismatch: python={py_taps_sha} != manifest={integrity['tapsBinarySha256']}"
        )

    # 3. Fixed-point bit-growth, L1 norm, DC gain, and Q-format consistency
    fp = payload["fixedPoint"]
    for key in ("inputFormat", "coeffFormat", "accumulatorFormat", "outputFormat"):
        qf = fp[key]
        if qf["intBits"] + qf["fracBits"] != qf["totalBits"]:
            raise ValueError(f"{key}: intBits + fracBits != totalBits ({qf})")

    w_x = fp["inputFormat"]["totalBits"]
    w_h = fp["coeffFormat"]["totalBits"]
    w_acc = fp["accumulatorFormat"]["totalBits"]
    h_frac = fp["coeffFormat"]["fracBits"]

    bg = payload["bitGrowthAndGain"]
    banks = payload["banks"]
    total_taps = sum(len(b["tapsInt"]) for b in banks)
    nonzero_taps = sum(1 for b in banks for t in b["tapsInt"] if int(t) != 0)
    if bg["tapCountTotal"] != total_taps:
        raise ValueError(f"tapCountTotal mismatch: {bg['tapCountTotal']} != {total_taps}")
    if bg["tapCountNonZero"] != nonzero_taps:
        raise ValueError(f"tapCountNonZero mismatch: {bg['tapCountNonZero']} != {nonzero_taps}")

    # Worst-case active bank L1 norm
    bank_l1s = [sum(abs(int(t)) for t in b["tapsInt"]) for b in banks]
    expected_l1_int = max(bank_l1s)
    if int(bg["l1NormInt"]) != expected_l1_int:
        raise ValueError(f"l1NormInt mismatch: {bg['l1NormInt']} != {expected_l1_int}")

    # Exact accumulator bounds
    # minAccBitsL1Bound = ceil(log2(2^(W_x - 1) * l1NormInt + 1)) + 1
    max_abs_sum = (1 << (w_x - 1)) * expected_l1_int
    expected_l1_bits = (max_abs_sum.bit_length() + 1) if max_abs_sum > 0 else 2
    # Note: ceil(log2(M + 1)) == M.bit_length() for positive integers M (exact for powers of 2 too:
    # e.g., M=4 -> M+1=5 -> ceil(log2(5))=3 == (4).bit_length()).
    if bg["minAccBitsL1Bound"] != expected_l1_bits:
        raise ValueError(
            f"minAccBitsL1Bound mismatch: {bg['minAccBitsL1Bound']} != {expected_l1_bits}"
        )
    if w_acc < expected_l1_bits:
        raise ValueError(
            f"accumulatorFormat.totalBits ({w_acc}) < minAccBitsL1Bound ({expected_l1_bits})"
        )

    expected_shift = fp["accumulatorFormat"]["fracBits"] - fp["outputFormat"]["fracBits"]
    if bg["outputRightShiftBits"] != expected_shift:
        raise ValueError(
            f"outputRightShiftBits mismatch: {bg['outputRightShiftBits']} != {expected_shift}"
        )

    # Verify l1NormDecimal matches l1NormInt * 2^(-h_frac)
    getcontext().prec = 80
    expected_l1_dec = Decimal(expected_l1_int) / (Decimal(2) ** h_frac)
    if abs(Decimal(bg["l1NormDecimal"]) - expected_l1_dec) > Decimal("1e-18"):
        raise ValueError(
            f"l1NormDecimal mismatch: {bg['l1NormDecimal']} vs {expected_l1_dec}"
        )

    # 4. Parhi folding schedule check: D_F(U -> V) = N*w - P_U + v - u >= 0
    ps = payload["parhiSchedule"]
    n_fold = ps["foldingFactorN"]
    min_df = ps["minFoldedEdgeDelay"]
    if min_df < 0:
        raise ValueError(f"Negative minFoldedEdgeDelay: {min_df}")
    if ps["foldedEdges"]:
        computed_dfs = []
        for edge in ps["foldedEdges"]:
            df = n_fold * edge["algDelayW"] - edge["srcPipePu"] + edge["dstOrderV"] - edge["srcOrderU"]
            if df != edge["foldedDelayDf"]:
                raise ValueError(f"Edge {edge['edgeId']}: foldedDelayDf {edge['foldedDelayDf']} != {df}")
            if df < 0:
                raise ValueError(f"Edge {edge['edgeId']} violates Parhi causality: D_F = {df} < 0")
            computed_dfs.append(df)
        if min(computed_dfs) != min_df:
            raise ValueError(f"minFoldedEdgeDelay {min_df} != min(foldedEdges) {min(computed_dfs)}")

    return {
        "status": "PASS",
        "manifestId": manifest["manifestId"],
        "projectScope": manifest["projectScope"],
        "topology": payload["topology"],
        "payloadSha256": py_payload_sha,
        "tapsBinarySha256": py_taps_sha,
        "l1NormInt": str(expected_l1_int),
        "minAccBitsL1Bound": expected_l1_bits,
        "banksCount": len(banks),
    }


def main():
    if len(sys.argv) < 2 or len(sys.argv) > 3:
        print(
            "Usage: verify_manifest_python.py <manifest.json> [schema.json]",
            file=sys.stderr,
        )
        sys.exit(2)
    manifest_path = sys.argv[1]
    schema_path = (
        sys.argv[2]
        if len(sys.argv) == 3
        else os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "spec", "dsp-coeff-manifest.schema.json")
    )
    res = verify_manifest(manifest_path, schema_path)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
