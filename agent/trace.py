"""谱系：参数 + 种子 + 版本 + 输入哈希 + 裁决。"""
import hashlib, json, os, time
def write(path, *, params, verdicts_counts, inputs, versions):
    h = hashlib.sha256()
    for f in inputs:
        h.update(os.path.basename(f).encode())
        h.update(str(os.path.getsize(f)).encode() if os.path.exists(f) else b"missing")
    rec = {"ts": time.strftime("%Y-%m-%dT%H:%M:%S"), "params": params,
           "versions": versions, "inputs_sha256": h.hexdigest()[:16],
           "counts": verdicts_counts}
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(rec, fh, ensure_ascii=False, indent=2)
    return rec
