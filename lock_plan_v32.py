"""Lock pilot plan v3.2: record its SHA-256 and the time. Run once, after reading and approving the plan.

    python lock_plan_v32.py
"""
import datetime as dt
import hashlib
import os
import sys

PLAN = os.path.join("data", "pilot_v32", "PILOT_PLAN_v3.2_2026-11-22.md")
LOCK = os.path.join("data", "pilot_v32", "plan_v32_lock.txt")

if not os.path.exists(PLAN):
    sys.exit(f"Plan not found: {PLAN}")
if os.path.exists(LOCK):
    sys.exit(f"Already locked:\n{open(LOCK, encoding='utf-8').read()}")
h = hashlib.sha256(open(PLAN, "rb").read()).hexdigest()
stamp = dt.datetime.now().isoformat(timespec="seconds")
with open(LOCK, "w", encoding="utf-8") as f:
    f.write(f"plan: {PLAN}\nsha256: {h}\nlocked_at: {stamp}\n")
print(f"Locked {PLAN}\nsha256 {h}\nat {stamp}\nWrite the first 12 characters of the sha256 and the time in your notebook.")
