#!/usr/bin/env python3
"""Generate lattices/index.json from the entries (standard library only); with --check, compare instead of writing.
各項目から lattices/index.json を生成する（標準ライブラリのみ）。--check では書かずに比較する。"""
import json
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def row(d):
    e = tomllib.load(open(d / "entry.toml", "rb"))
    c, col = e["catalogue"], e["collection"]
    order_key = "GROUP_ORDER" if "GROUP_ORDER" in c else "SUBGROUP_ORDER"
    return {
        "id": col["id"], "name": c["NAME"], "dimension": c["DIMENSION"], "det": c["DET"],
        "minimal_norm": c["MINIMAL_NORM"] if isinstance(c["MINIMAL_NORM"], int) else "open",
        "kissing_number": c["KISSING_NUMBER"] if isinstance(c["KISSING_NUMBER"], int) else None,
        "extremal": c.get("PROPERTIES", {}).get("extremal", "open"),
        "group": {"which": "Aut" if order_key == "GROUP_ORDER" else "subgroup",
                  "order": int(str(c[order_key]).split("=")[0]),
                  "name": c.get("GROUP_NAME", c.get("SUBGROUP_NAME"))},
        "status_minimal_norm": col.get("status", {}).get("minimal_norm"),
        "aliases": col.get("aliases", []),
        "gram_sha256": col["sha256"]["gram.txt"],
    }


def main():
    data = [row(d) for d in sorted((ROOT / "lattices").glob("L112.*"))]
    text = json.dumps(data, indent=1, ensure_ascii=False) + "\n"
    out = ROOT / "lattices/index.json"
    if "--check" in sys.argv:
        same = out.exists() and out.read_text(encoding="utf-8") == text
        print("lattices/index.json agrees with the entries" if same else "lattices/index.json is STALE: run check/index.py")
        return 0 if same else 1
    out.write_text(text, encoding="utf-8")
    print(f"wrote {out.relative_to(ROOT)} ({len(data)} entries)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
