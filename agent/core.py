"""确定性工具注册表：JSON in → JSON out。"""
import json
from . import roles
def dispatch(role, payload, handlers):
    ok, missing = roles.check(role, payload)
    if not ok:
        return {"status": "error", "code": "contract_violation", "missing": missing}
    fn = handlers.get(role)
    if fn is None:
        return {"status": "error", "code": "not_implemented", "role": role}
    return fn(payload)
