"""LLM 适配器：可插拔。无 key 时退化为确定性规划器。"""
import os, json
def available():
    return any(os.environ.get(k) for k in ("OPENAI_API_KEY","ANTHROPIC_API_KEY","DEEPSEEK_API_KEY"))
def plan(request, stages):
    """返回四段 PLAN；无 LLM 时按固定模板。"""
    if not available():
        return {"planner":"deterministic","stages":stages,"request":request}
    # 有 key 时在此接入真实调用；接口保持一致
    return {"planner":"llm","stages":stages,"request":request}
